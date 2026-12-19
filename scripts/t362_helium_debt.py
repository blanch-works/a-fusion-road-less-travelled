"""T-362: the helium debt on the plain tandem (Council 19 kill round section 0: H5, H4, H1; checks L1-L3).

Spec: notes/council19_kill_round.md lines 7-51.
L1  Thermal He2+ behind twice the fuel barrier (2x in T_i units) on both T-350 masks, T-313's helium tensor (D/T
    bath, helium test mass) in the T-277 operator, no rotor potential.  Principal lifetime 1/lambda_min and the
    mean first exit from isotropic injection at 45 keV (integrated survival: K g = g0, tau = v.g), meshes 1 and 2
    of T-278 extrapolated as T-350 does.  Ash cap a P_H tau_He <= 0.05 -> largest x per host; T-350 re-optimised
    over T_e, x, kappa per product price inside that cap (fuel knots extended below x = 2); per row the largest
    P_H for 5% ash, the fast-exit fraction an exhaust must deliver and the selective He loss rate a sink needs.
    Gates: T-350 D/T knots within 1% on matching meshes (0, 1); mesh 1 -> 2 on the same side within 10%.
L2  t350_plant_ledger.surplus_as_fuel_loss on the P, S, F rows, against the desk's table.
L3  GPU, mode l3 (separate section).

Readings that are mine (stated in the finding): the ash decision uses the source-weighted mean first exit (the
principal lifetime is reported beside it); P_H(x) is T-350's own P_H0 ceil(x)/RET0; the re-optimised box runs
from x = 1 (new fuel knots at 1 and 1.5) to the host's cap.

L3 reuses t297_alpha_te.run_paths (T-276 kernel, imported unchanged) with one mask per row: rt 20, rp 20 (P) or 3.07
(S, F), chi = 2x from the T-350 row, electrons at the row's T_e (bath weights as T-297: e 1, D 0.5, T 0.5).
Births mono 3520 keV isotropic, handoff at 45 keV.  Runs in 2 tau* segments: the inventory a<t above 45 keV>,
first exits, P_H, heat and the energy ledger come from the kernel's exact stop steps and FP64 sums; the
segment ends sample the live population for the pressure split and the pitch histogram (time-weighted).
Paired step doubling: rates 256 and 512 on the same Philox stream.

Modes (Rule W launcher): l1 (CPU: L1 and L2); refine (mesh 3 where the mesh rule asks); pilot (one mesh-2 helium
solve, timing); l3 (GPU slot) [--pilot].
"""
import argparse
import json
import math
import shutil
import sys
from contextlib import contextmanager
from time import monotonic, process_time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh, splu

from c17_batches import ROOT, MIRROR, digest, encode
import t271_mirror as tm
import t277_split as ts
import t278_map as t8
import t350_plant_ledger as PL

HERE = ROOT/"scripts/t362_helium_debt.py"
OUT = ROOT/"findings/t362_helium_debt.json"
BACKUP = MIRROR/"t362"
T350_FULL = MIRROR/"t350"/"t350_plant_ledger_full.json"
M_HE = 4.001506                                            # t313_centrifugal_veto.MHE
CLOCK_HE = PL.TAU0["D"]*math.sqrt(M_HE/tm.MASS["D"])/4     # s at T_i 30 keV, n 5e19: sqrt(m) / Z^2
ASH = .05
U45 = math.sqrt(45./PL.T_I)                                # 45 keV in helium thermal units
MASKS = {"R20_coincident": (20., 20.), "R20_separated": (20., 3.07)}
ROWS = {"P": ("R20_coincident", "0"), "S": ("R20_separated", "0.5"), "F": ("R20_separated", "1")}
XG = (1., 1.25, 1.5, 1.75, 2., 2.25, 2.5)
LOW_X = (1., 1.5)
CPU_CAP = 7.5*60.
MESH3 = (896, 1280, 5, 64)                                 # one T-278 refinement beyond mesh 2
DESK_L2 = {"P": dict(extra_A=675, y_new=5.78, frozen=198, solved=171, per_MW=2.29, absorbed_50=617),
           "S": dict(extra_A=2027, y_new=4.76, frozen=1208, solved=957, per_MW=2.83, absorbed_50=1769),
           "F": dict(extra_A=2098, y_new=4.61, frozen=1301, solved=1030, per_MW=2.98, absorbed_50=1976)}


# ---------------------------------------------------------------- L1: helium operator
def he_diffusion(u, _species=None):
    """T-313 tau_fv: T-271 diffusion with the helium test mass on the D/T bath."""
    par, perp = np.zeros_like(u, dtype=float), np.zeros_like(u, dtype=float)
    for mass in (tm.MASS["D"], tm.MASS["T"]):
        q2 = mass/M_HE
        c = tm.gammainc(1.5, q2*u**2)/(q2*u**3)
        par += c/2
        perp += (tm.erf(np.sqrt(q2)*u)/u-c/2)/2
    return par, perp


@contextmanager
def helium():
    keep = tm.diffusion
    tm.diffusion = he_diffusion
    try:
        yield
    finally:
        tm.diffusion = keep


def lifetimes(species, rt, rp, x, mesh):
    """Principal lifetime and mean first exit from isotropic 45 keV injection (clocks of the species).
    He sees the barrier 2x; D and T use T-350's operator unchanged (the gate)."""
    xb = 2*x if species == "He" else x
    if species == "He":
        with helium():
            K, _, lost = ts.operator(("D", rt, xb), mesh, rp)
    else:
        K, _, lost = ts.operator((species, rt, xb), mesh, rp)
    nu, nm, limit, _ = mesh
    du = limit/nu
    u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)/nm
    alive = ~ts.lost_mask(u, mu, rt, rp, xb)
    v = np.sqrt(np.broadcast_to((u*u*np.exp(-u*u))[:, None], alive.shape)[alive])
    src = np.zeros(alive.shape)
    s = U45/du-.5
    i = int(s)
    src[i] += (1-(s-i))/nm
    src[i+1] += (s-i)/nm
    lu = splu(K.tocsc())
    lam = eigsh(K, k=1, sigma=0, which="LM", return_eigenvectors=False,
                OPinv=LinearOperator(K.shape, matvec=lu.solve, dtype=float))[0]
    mean = float(v @ lu.solve(src[alive]/v))
    return dict(principal=1/float(lam), mean_exit=mean, prompt_loss=float(src[~alive].sum()), lost=float(lost),
                cells=int(v.size))


def he_point(host, x, check):
    """He at x on meshes 1 and 2, extrapolated (T-350's first order), seconds."""
    rt, rp = MASKS[host]
    res = []
    for mesh in t8.MESHES[1:3]:
        check()
        res.append(lifetimes("He", rt, rp, x, mesh))
    out = dict(x=x, mesh1=res[0], mesh2=res[1])
    for k in ("principal", "mean_exit"):
        out[k+"_s"] = t8.extrapolate([res[0][k], res[1][k]])*CLOCK_HE
        out[k+"_s_mesh"] = [res[0][k]*CLOCK_HE, res[1][k]*CLOCK_HE]
    return out


def P_H(m, x):
    ceil = math.sqrt(1-(1-2*x*m["T_i"]/3520.)/m["R"])
    return PL.P_H0*ceil/PL.RET0


def ash(m, x, tau):
    return m["a"]*P_H(m, x)*tau


def cap_x(m, pts, key="mean_exit"):
    """Largest x with ash <= 0.05, log-linear in tau between solved points; mesh side check at the bracket."""
    pts = sorted(pts, key=lambda p: p["x"])
    ok = [ash(m, p["x"], p[key+"_s"]) <= ASH for p in pts]
    if all(ok) or not any(ok):
        return dict(x_max=None, all_pass=all(ok), bracket=None)
    i = max(k for k in range(len(pts)-1) if ok[k] and not ok[k+1])
    a, b = pts[i], pts[i+1]

    def f(x):
        t = math.exp(np.interp(x, [a["x"], b["x"]], [math.log(a[key+"_s"]), math.log(b[key+"_s"])]))
        return ash(m, x, t)-ASH
    lo, hi = a["x"], b["x"]
    for _ in range(60):
        mid = .5*(lo+hi)
        lo, hi = (mid, hi) if f(mid) <= 0 else (lo, mid)
    side = []
    for p in (a, b):
        t1, t2 = p[key+"_s_mesh"]
        side.append(dict(x=p["x"], same_side=bool((ash(m, p["x"], t1) <= ASH) == (ash(m, p["x"], t2) <= ASH)
                                                   == (ash(m, p["x"], p[key+"_s"]) <= ASH)),
                         mesh_shift=abs(t2/t1-1)))
    return dict(x_max=lo, bracket=[a["x"], b["x"]], side=side, tau_at_cap_s=ASH/(m["a"]*P_H(m, lo)))


# ---------------------------------------------------------------- L1 (iii): T-350 re-optimised under the cap
def ext_host(host, low, check):
    """T-350 host knots with fuel knots below x = 2 (meshes 1-2 extrapolated, as solve_host)."""
    rt, rp = MASKS[host["name"]]
    h = {"x": list(low)+list(host["x"])}
    knots = {}
    for s in PL.SPECIES:
        taus = []
        for x in low:
            t = []
            for mesh in t8.MESHES[1:3]:
                check()
                t.append(PL.eig_lifetime(s, rt, rp, x, mesh)[0])
            taus.append(t)
        knots[s] = taus
        h[s] = dict(lifetime=[t8.extrapolate(t) for t in taus]+list(host[s]["lifetime"]))
    return h, knots


def reopt(m, h, x_rng, check):
    """Per product price inside x_rng (cap), T_e 30-180, kappa grid; marks as T-350 products()."""
    df = lambda x: PL.d_host(h, x)

    def obj(k, score):
        def fun(T, x):
            r = PL.ledger(m, T, x, k, df(x))
            return score(r), r
        return fun
    curve = []
    for k in PL.KGRID:
        check()
        r = PL.best(obj(k, lambda r: r["P_ext"]), x_rng=x_rng)
        curve.append((float(k), r["P_ext"], r["T_e"], r["x"]))
    pc = [(k, p) for k, p, _, _ in curve]
    out = dict(curve=curve, min_P_ext=min(p for _, p in pc))
    for anchor in PL.ANCHORS:
        H2, B4 = PL.h2_b4_pmax(8.)-anchor, PL.h2_b4_pmax(6.)-anchor
        a5 = []
        for k in PL.KGRID[::2]:
            check()
            r = PL.best(obj(k, lambda r: -PL.a5(r, anchor)[0]), x_rng=x_rng)
            a5.append((float(k), PL.a5(r, anchor)[0], r["T_e"], r["x"]))
        out[f"anchor_{anchor:g}"] = dict(
            H2=dict(P_ext_max=H2, kappa_needed=PL.crossing(pc, lambda p: p < H2)),
            B4=dict(P_ext_max=B4, kappa_needed=PL.crossing(pc, lambda p: p <= B4)),
            A5=dict(curve=a5, best=max(v for _, v, _, _ in a5),
                    kappa_needed=PL.crossing([(k, v) for k, v, _, _ in a5], lambda v: v >= 1.10)))
    out["D3"] = dict(P_ext_max=750., kappa_needed=PL.crossing(pc, lambda p: p <= 750.))
    out["any_mark"] = any(out[f"anchor_{a:g}"][p]["kappa_needed"] is not None for a in PL.ANCHORS
                          for p in ("H2", "B4", "A5")) or out["D3"]["kappa_needed"] is not None
    return out


# ---------------------------------------------------------------- driver
def gate_knots(hosts, check):
    """T-350's D and T eigen-lifetimes on meshes 0 and 1 at x = 2 and 6, both masks, against the archive."""
    rows = []
    for name, (rt, rp) in MASKS.items():
        for s in PL.SPECIES:
            for xi, x in ((0, 2.), (5, 6.)):
                for mi in (0, 1):
                    check()
                    t = lifetimes(s, rt, rp, x, t8.MESHES[mi])["principal"]
                    ref = hosts[name][s]["mesh"][xi][mi]
                    rows.append(dict(host=name, s=s, x=x, mesh=mi, tau=t, ref=ref, rel=abs(t/ref-1)))
    return dict(rows=rows, max_rel=max(r["rel"] for r in rows), ok=all(r["rel"] < .01 for r in rows))


def mode_l1():
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()
    t0, c0 = monotonic(), process_time()

    def check():
        if pause.requested():
            raise InterruptedError("PAUSE")
        if process_time()-c0 > CPU_CAP:
            raise TimeoutError("CPU cap")
    full = json.loads(T350_FULL.read_bytes())
    m = PL.machine()
    doc = dict(test="T-362", identity=digest(HERE.read_bytes()+(ROOT/"scripts/t350_plant_ledger.py").read_bytes())[:16],
               constants=dict(clock_He_s=CLOCK_HE, a=m["a"], u45=U45, ash=ASH, masks=MASKS))
    try:
        doc["gate_knots"] = g = gate_knots(full["hosts"], check)
        print("gate", g["ok"], g["max_rel"], flush=True)
        if not g["ok"]:
            raise RuntimeError("gate")
        rows = {}
        for r, (host, k) in ROWS.items():
            row = full["sweep"][host][k]
            p = he_point(host, row["x"], check)
            for key in ("mean_exit", "principal"):
                tau = p[key+"_s"]
                p[key] = dict(tau_s=tau, ash=ash(m, row["x"], tau), P_H_max=ASH/(m["a"]*tau),
                              fast_exit_needed=1-ASH/(m["a"]*tau),
                              sink_rate=max(0., m["a"]*P_H(m, row["x"])/ASH-1/tau))
            p.update(T_e=row["T_e"], kappa=float(k), d=row["d"], P_H=P_H(m, row["x"]), host=host)
            rows[r] = p
            print(r, json.dumps({k2: p[k2] for k2 in ("mean_exit", "principal")}), flush=True)
        doc["rows"] = rows
        caps, grids = {}, {}
        for host in MASKS:
            pts = [he_point(host, x, check) for x in XG]
            while all(ash(m, p["x"], p["mean_exit_s"]) > ASH for p in pts) and pts[0]["x"] > .26:
                pts.insert(0, he_point(host, pts[0]["x"]-.25, check))
            grids[host] = pts
            caps[host] = {k: cap_x(m, pts, k) for k in ("mean_exit", "principal")}
            print(host, json.dumps(caps[host]), flush=True)
        doc["he_grid"], doc["caps"] = grids, caps
        doc["reopt"], doc["fuel_knots_low"] = {}, {}
        for host in MASKS:
            xm = caps[host]["mean_exit"]["x_max"]
            if xm is None or xm <= LOW_X[0]:
                doc["reopt"][host] = dict(note="cap below x = 1: not evaluated", x_max=xm)
                continue
            h, kn = ext_host(dict(full["hosts"][host], name=host), LOW_X, check)
            doc["fuel_knots_low"][host] = dict(x=LOW_X, meshes=kn, lifetime={s: h[s]["lifetime"][:len(LOW_X)]
                                                                            for s in PL.SPECIES})
            doc["reopt"][host] = reopt(m, h, (LOW_X[0], min(xm, PL.X_RANGE[1])), check)
            doc["reopt"][host]["x_range"] = (LOW_X[0], min(xm, PL.X_RANGE[1]))
            print(host, "reopt min P_ext", doc["reopt"][host]["min_P_ext"], "any mark", doc["reopt"][host]["any_mark"],
                  flush=True)
        doc["l2"] = l2(full, m)
    except (InterruptedError, TimeoutError, RuntimeError) as ex:
        doc["stopped"] = str(ex)
    doc["cpu_seconds"] = process_time()-c0
    doc["seconds"] = monotonic()-t0
    OUT.write_bytes(encode(clean(doc)))
    BACKUP.mkdir(parents=True, exist_ok=True)
    shutil.copy2(OUT, BACKUP/OUT.name)
    print("cpu", doc["cpu_seconds"], doc.get("stopped"), flush=True)
    return 0


def l2(full, m):
    """Surplus as extra axial fuel loss on the archived rows; T-350 regression on the same rows."""
    out = {}
    for r, (host, k) in ROWS.items():
        row = full["sweep"][host][k]
        base = PL.ledger(m, row["T_e"], row["x"], float(k), row["d"])
        reg = max(abs(base[c]-row[c]) for c in ("P_ext", "F_i", "F_e2", "P_e2"))
        s = PL.surplus_as_fuel_loss(m, row["T_e"], row["x"], float(k), row["d"])
        out[r] = dict(s, regression_MW=reg, desk=DESK_L2[r])
        print("L2", r, json.dumps({c: round(v, 4) if isinstance(v, float) else v for c, v in out[r].items()
                                   if c != "desk"}), flush=True)
    return out


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return float(x) if math.isfinite(x) else None
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def mode_refine():
    """Mesh rule: where mesh 1 -> 2 moved a bracket point by more than 10%, add mesh 3 there and re-extrapolate
    from meshes 2-3 (coincident bracket x = 1.5, 1.75)."""
    from opentrap.runctl import lower_priority
    lower_priority()
    c0 = process_time()
    doc = json.loads(OUT.read_bytes())
    m = PL.machine()
    out = {}
    for host, cap in doc["caps"].items():
        side = cap["mean_exit"].get("side") or []
        if all(sd["mesh_shift"] <= .1 for sd in side):
            continue
        rt, rp = MASKS[host]
        pts = []
        for p in doc["he_grid"][host]:
            if p["x"] not in cap["mean_exit"]["bracket"]:
                continue
            r3 = lifetimes("He", rt, rp, p["x"], MESH3)
            q = dict(x=p["x"], mesh2=p["mesh2"], mesh3=r3)
            for k in ("principal", "mean_exit"):
                q[k+"_s_mesh"] = [p["mesh2"][k]*CLOCK_HE, r3[k]*CLOCK_HE]
                q[k+"_s"] = t8.extrapolate([p["mesh2"][k], r3[k]])*CLOCK_HE
            pts.append(q)
            print(host, p["x"], json.dumps(r3), flush=True)
        out[host] = dict(mesh=MESH3, points=pts, caps={k: cap_x(m, pts, k) for k in ("mean_exit", "principal")})
        print(host, json.dumps(out[host]["caps"]), flush=True)
    doc["refine"] = dict(out, cpu_seconds=process_time()-c0)
    OUT.write_bytes(encode(clean(doc)))
    shutil.copy2(OUT, BACKUP/OUT.name)
    print("cpu", doc["refine"]["cpu_seconds"], flush=True)
    return 0


# ---------------------------------------------------------------- L3: alpha slowing on the plain-tandem masks (GPU)
L3_N, L3_GROUPS, L3_RATES = 262144, 32, (256, 512)
L3_SEG, L3_HORIZON, XI_BINS = 2., 640., 20               # tau*
L3_STREAM = 3_620_000                                     # T-362 Philox family: 3,620,000 + 10 row index
L3_DIR = BACKUP/"l3"


def l3_specs(full):
    out = {}
    for r, (host, k) in ROWS.items():
        row = full["sweep"][host][k]
        out[r] = dict(te=row["T_e"], x=row["x"],
                      masks=[dict(name=f"t362_{r}", chi=2*row["x"], rt=20., rp=MASKS[host][1], parent=-1)])
    return out


def l3_unit(r, spec, rate, n, check):
    import t297_alpha_te as T7
    ta = T7.ta
    stream = L3_STREAM+10*"PSF".index(r)
    U0, y0, _ = ta.SOURCES["mono3520"](stream, n)
    prompt = ta.lost_host(U0, spec["masks"])[:, 0]
    status = prompt.astype(np.int32)[:, None]
    v = np.asarray(U0, np.float32).astype(float)
    seg = int(L3_SEG*rate)
    cum, ystop, step = np.zeros((n, 5)), np.zeros(n), np.zeros(n, int)
    wk, wz, hist = 0., 0., np.zeros(XI_BINS)
    t0 = monotonic()
    for s in range(int(L3_HORIZON/L3_SEG)):
        live0 = status[:, 0] == 0
        if not live0.any():
            break
        out = T7.run_paths(v, status, stream, rate, 0, check, spec["te"], masks=spec["masks"], steps=seg,
                           offset=s*seg)
        cum += out["base64"]
        new = (out["status"][:, 0] != 0) & live0
        ystop[new], step[new] = out["ystop"][new, 0], out["step"][new, 0]
        status, v = out["status"].astype(np.int32), out["v"]
        a = v[status[:, 0] == 0]
        k, z = a[:, 0]**2+a[:, 1]**2, a[:, 2]**2
        wk, wz = wk+k.sum(), wz+z.sum()
        hist += np.histogram(np.sqrt(z/(k+z)), bins=XI_BINS, range=(0., 1.))[0]
    st = status[:, 0]
    TI, tau = ta.T_KEV, ta.tau_star()
    t_s = np.where(st == 0, L3_HORIZON, step/rate)*tau
    E0 = TI*y0
    done = (st != 0) & ~prompt
    L = np.where(done, E0-TI*ystop-TI*cum[:, 1:4].sum(1)+TI*cum[:, 4], 0.)
    grp = np.arange(n)//(n//L3_GROUPS)
    by = lambda w: np.bincount(grp, weights=w, minlength=L3_GROUPS)/(n/L3_GROUPS)
    m = PL.machine()
    inv = m["a"]*by(t_s)
    W = m["a"]*m["n"]*cum[:, 0].mean()*TI*tau*PL.KEV                # J m^-3 in alphas above 45 keV
    fk, fz = wk/(wk+wz), wz/(wk+wz)
    ex = (st == 1)
    Eex = np.where(prompt, E0, TI*ystop)[ex]
    return dict(row=r, rate=rate, n=n, te=spec["te"], mask=spec["masks"][0], stream=stream, gpu_wall_s=monotonic()-t0,
                prompt=float(prompt.mean()), exit=float(ex.mean()), handoff=float((st == 2).mean()),
                unresolved=int((st == 0).sum()), mean_time_s=float(t_s.mean()), inventory=float(inv.mean()),
                inventory_se=float(inv.std(ddof=1)/math.sqrt(L3_GROUPS)), inventory_groups=inv.tolist(),
                handoff_groups=by((st == 2).astype(float)).tolist(), W_MPa=W/1e6, p_perp_MPa=W*fk/1e6,
                p_par_MPa=2*W*fz/1e6, p_scalar_MPa=2*W/3/1e6, energy_split=dict(perp=fk, par=fz),
                closure=float(abs(L.sum())/max((E0-TI*ystop)[done].sum(), 1e-300)),
                heat_share={b: float(TI*cum[:, j+1].sum()/E0.sum()) for j, b in enumerate("eDT")},
                exit_energy_keV=dict(mean=float(Eex.mean()) if ex.any() else None,
                                     ge400=float((Eex >= 400).mean()) if ex.any() else None),
                pitch_hist=(hist/hist.sum()).tolist())


def mode_l3(pilot=False):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    pause = PauseRequest()
    full = json.loads(T350_FULL.read_bytes())
    specs = l3_specs(full)
    n = 8192 if pilot else L3_N
    keys = [f"{r}_{rate}" for r in specs for rate in L3_RATES]
    rep = RunReporter(title="T-362 L3 plain-tandem alpha slowing", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]], run_key=f"T-362:{L3_DIR}",
                      workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    L3_DIR.mkdir(parents=True, exist_ok=True)
    res = {}
    try:
        for key in keys:
            r, rate = key.split("_")
            p = L3_DIR/f"{key}{'_pilot' if pilot else ''}.json"
            if p.exists():
                res[key] = json.loads(p.read_bytes())
                rep.unit_done("Units", key)
                continue
            rep.unit_started("Units", key)
            res[key] = clean(l3_unit(r, specs[r], int(rate), n, check))
            p.write_bytes(encode(res[key]))
            rep.unit_done("Units", key)
            print(key, json.dumps({k: v for k, v in res[key].items() if k not in ("inventory_groups", "handoff_groups",
                                                                                  "pitch_hist")}), flush=True)
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    if not pilot:
        doc = json.loads(OUT.read_bytes())
        g = {}
        for r in specs:
            a, b = res[f"{r}_{L3_RATES[0]}"], res[f"{r}_{L3_RATES[1]}"]
            g[r] = dict(inventory_shift=abs(b["inventory"]/a["inventory"]-1), handoff_shift=abs(b["handoff"]-a["handoff"]),
                        closure=max(a["closure"], b["closure"]),
                        ok=bool(abs(b["inventory"]/a["inventory"]-1) <= .05 and max(a["closure"], b["closure"]) <= .005))
        doc["l3"] = dict(units=res, gates=g, ok=all(v["ok"] for v in g.values()),
                         gpu_wall_s=sum(v["gpu_wall_s"] for v in res.values()))
        OUT.write_bytes(encode(clean(doc)))
        shutil.copy2(OUT, BACKUP/OUT.name)
        print("gates", json.dumps(g), flush=True)
    rep.close("finished", "pilot" if pilot else "")
    return 0


def mode_pilot():
    from opentrap.runctl import lower_priority
    lower_priority()
    for mesh in t8.MESHES[1:3]:
        c0 = process_time()
        r = lifetimes("He", 20., 3.07, 2., mesh)
        print(mesh, json.dumps(r), "cpu", process_time()-c0, flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("l1", "refine", "pilot", "l3"))
    ap.add_argument("--pilot", action="store_true")
    a = ap.parse_args()
    if a.mode == "l3":
        return mode_l3(a.pilot)
    return dict(pilot=mode_pilot, refine=mode_refine, l1=mode_l1)[a.mode]()


if __name__ == "__main__":
    sys.exit(main())
