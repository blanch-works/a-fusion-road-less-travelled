"""T-337 stage 2 (gate 2): pusher controls, LSX flights against an adaptive reference, through-window invariant
rays with the hard-closure check, and the Steinhauer & Nicks 2025 published example (spec 3.1).  GPU, FP64.

Run (Rule W): .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-337 stage 2" --expect-seconds 900
  --self-reporting --log logs/t337/s2.log -- -X utf8 scripts/t337_stage2.py > logs/t337/s2.out 2>&1
Units are saved under logs/t337/s2/ and reused on resume.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import warp as wp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import t337_ion_leakage as L  # noqa: E402
import t337_orbits as O  # noqa: E402

ROOT = _HERE.parent
CACHE = ROOT/"logs/t337/s2"
DEV = "cuda:0"
QM = L.E/L.M_D
GRIDS = (8, 12, 16, 32, 64)
SN_STEPS = (0.025, 0.0125)
SN_H_EV = 400.
SN_TARGET = {1: 3.24e3, 6: 4.42e3}
T_WIN = {k: min(.45*r["tauPsi"], .4*r["tauN"]) for k, r in L.ROWS.items()}
DT_LSX = (1e-9, 0.5e-9)
GPU_CAP_S = 5*60
HALVED = ("H_open",)   # 1 ns rays missed .003 in the first stage 2 run (P error 3.18e-3)


def save(key, obj):
    CACHE.mkdir(parents=True, exist_ok=True)
    tmp = CACHE/(key+".json.tmp")
    tmp.write_text(json.dumps(obj, default=float, allow_nan=True), encoding="utf8")
    tmp.replace(CACHE/(key+".json"))


def load(key):
    p = CACHE/(key+".json")
    return json.loads(p.read_text(encoding="utf8")) if p.exists() else None


# ---------------------------------------------------------------- analytic controls
def controls(check):
    k = O.make_push(O.uniform_field)
    n = 1000
    dt = 1e-9
    big = 1e9
    out = {}
    # uniform B along z: exact Boris rotation by 2 atan(w dt/2) per step
    B = 0.6
    w = QM*B
    tr = O.Tracker(k, [big, big, 0, 0, B, 0, 0, 0], big, big, QM, DEV)
    x0 = np.array([[0.01, 0.0, 0.0]])
    v0 = np.array([[0.0, 2e5, 3e4]])
    res = tr.run(x0, v0, dt, 0, nsteps=n, check=check)
    th = 2*math.atan(w*dt/2)
    vc = (v0[0, 0]+1j*v0[0, 1])*np.exp(-1j*th*np.arange(n+1))
    xc = (x0[0, 0]+1j*x0[0, 1])+np.concatenate([[0], np.cumsum((vc[:-1]+vc[1:])*dt/2)])
    rho = 2e5/w
    ex = abs(res["x"][0, 0]+1j*res["x"][0, 1]-xc[-1])/rho
    ev = abs(res["v"][0, 0]+1j*res["v"][0, 1]-vc[-1])/2e5
    ez = abs(res["x"][0, 2]-(x0[0, 2]+v0[0, 2]*n*dt))/rho
    out["helix"] = dict(pos=ex, vel=ev, axial=ez, phase_per_step=th, cyclotron_phase=w*dt)
    # constant E, zero B: exact parabola
    Ef = np.array([3e4, -1e4, 2e4])
    tr = O.Tracker(k, [big, big, 0, 0, 0, *Ef], big, big, QM, DEV)
    res = tr.run(x0, v0, dt, 0, nsteps=n, check=check)
    T = n*dt
    xp = x0[0]+v0[0]*T+0.5*QM*Ef*T*T
    vp = v0[0]+QM*Ef*T
    scale = np.linalg.norm(xp-x0[0])
    out["parabola"] = dict(pos=float(np.linalg.norm(res["x"][0]-xp)/scale),
                           vel=float(np.linalg.norm(res["v"][0]-vp)/np.linalg.norm(vp)))
    tr = O.Tracker(k, [big, big, 0, 0, 0, 0, 0, 0], big, big, QM, DEV)
    res = tr.run(x0, v0, dt, 0, nsteps=n, check=check)
    xl = x0[0]+v0[0]*T
    out["free"] = dict(pos=float(np.linalg.norm(res["x"][0]-xl)/np.linalg.norm(v0[0]*T)),
                       vel=float(np.linalg.norm(res["v"][0]-v0[0])/np.linalg.norm(v0[0])))
    # reversibility in the full LSX field (hot base), forward n steps then -dt n steps
    eq = L.Equilibrium("H", "base")
    kl = O.make_push(O.lsx_field)
    trl = O.Tracker(kl, O.lsx_params(eq, L.R_WALL), big, big, QM, DEV)
    xs, vs = L.source(eq, 64, 0, control=True)
    f = trl.run(xs, vs, dt, 0, nsteps=n, check=check)
    b = trl.run(f["x"], f["v"], -dt, 0, nsteps=n, check=check)
    vstar = math.sqrt(2*L.E*eq.Ti/L.M_D)
    out["reversal"] = dict(pos=float(np.max(np.linalg.norm(b["x"]-xs, axis=1))/eq.a),
                           vel=float(np.max(np.linalg.norm(b["v"]-vs, axis=1))/vstar))
    out["pass"] = all(max(v for kk, v in d.items() if kk in ("pos", "vel", "axial")) < 1e-8
                      for d in out.values() if isinstance(d, dict))
    return out


# ---------------------------------------------------------------- Warp field against host field
def field_agreement(check):
    out = {}
    rng = np.random.default_rng(7)

    @wp.kernel
    def probe_lsx(x: wp.array(dtype=wp.vec3d), p: wp.array(dtype=wp.float64), o: wp.array(dtype=O.vec8d)):
        i = wp.tid()
        o[i] = O.lsx_field(x[i], p)

    @wp.kernel
    def probe_sn(x: wp.array(dtype=wp.vec3d), p: wp.array(dtype=wp.float64), o: wp.array(dtype=O.vec8d)):
        i = wp.tid()
        o[i] = O.sn_field(x[i], p)

    worst = 0.
    for row in L.ROWS:
        for case in L.CASES:
            eq = L.Equilibrium(row, case)
            n = 2000
            r = np.concatenate([rng.uniform(0, L.R_WALL, n-8), [0, 1e-9, 1e-5, 1e-3, .1, .2, .3, .39]])
            z = rng.uniform(-eq.Z, eq.Z, n)
            ph = rng.uniform(0, 2*math.pi, n)
            X = np.column_stack([r*np.cos(ph), r*np.sin(ph), z])
            o = wp.zeros(n, dtype=O.vec8d, device=DEV)
            wp.launch(probe_lsx, n, inputs=[wp.array(X, dtype=wp.vec3d, device=DEV),
                                           wp.array(O.lsx_params(eq, L.R_WALL), dtype=wp.float64, device=DEV), o],
                      device=DEV)
            g = o.numpy()
            Br, Bz = eq.field(r, z)
            Er, Ez = eq.efield(r, z)
            B = np.column_stack([Br*np.cos(ph), Br*np.sin(ph), Bz])
            Ef = np.column_stack([Er*np.cos(ph), Er*np.sin(ph), Ez])
            dB = np.max(np.linalg.norm(g[:, :3]-B, axis=1))/eq.B_e
            dE = np.max(np.linalg.norm(g[:, 3:6]-Ef, axis=1))*eq.a/eq.Ti
            dpsi = np.max(np.abs(g[:, 6]-eq.psi(r, z)))/(eq.B_e*eq.a**2)
            dphi = np.max(np.abs(g[:, 7]-eq.phi(r, z)))/eq.Ti
            out[f"{row}/{case}"] = [dB, dE, dpsi, dphi]
            worst = max(worst, dB, dE, dpsi, dphi)
    check()
    p = O.sn_params()
    n = 2000
    r = rng.uniform(0, 0.8, n)
    z = rng.uniform(-3, 3, n)
    X = np.column_stack([r, 0*r, z])
    o = wp.zeros(n, dtype=O.vec8d, device=DEV)
    wp.launch(probe_sn, n, inputs=[wp.array(X, dtype=wp.vec3d, device=DEV),
                                  wp.array(p, dtype=wp.float64, device=DEV), o], device=DEV)
    g = o.numpy()
    psi, Br, Bz = O.sn_host(r, z, p)
    dsn = max(np.max(np.abs(g[:, 0]-Br)), np.max(np.abs(g[:, 2]-Bz)))/0.07
    dsp = np.max(np.abs(g[:, 6]-psi))/(0.07*0.64)
    out["SN"] = [dsn, dsp]
    worst = max(worst, dsn, dsp)
    return dict(per_case=out, worst=worst, pass_=worst < 1e-10)


# ---------------------------------------------------------------- LSX flights and rays
def lorentz_ref(eq, x0, v0, T):
    def rhs(_t, Y):
        r = math.hypot(Y[0], Y[1])
        Br, Bz = eq.field(r, Y[2])
        Er, Ez = eq.efield(r, Y[2])
        Br, Bz, Er, Ez = float(Br), float(Bz), float(Er), float(Ez)
        c, s = (Y[0]/r, Y[1]/r) if r > 0 else (0., 0.)
        B = np.array([Br*c, Br*s, Bz])
        Ef = np.array([Er*c, Er*s, Ez])
        return np.concatenate([Y[3:], QM*(Ef+np.cross(Y[3:], B))])
    sol = solve_ivp(rhs, (0, T), np.concatenate([x0, v0]), method="DOP853", rtol=1e-11,
                    atol=np.r_[[1e-13*eq.a]*3, [1e-13*np.linalg.norm(v0)]*3])
    return sol.y[:3, -1], sol.y[3:, -1]


def flights(check):
    out = {}
    ok = True
    for row in L.ROWS:
        eq = L.Equilibrium(row, "base")
        k = O.make_push(O.lsx_field)
        tr = O.Tracker(k, O.lsx_params(eq, L.R_WALL), eq.Z, L.R_WALL, QM, DEV)
        xs, vs = L.source(eq, 256, 1, control=True)
        res = tr.run(xs, vs, 1e-9, 0, nsteps=1000, check=check)
        idx = [i for i in range(len(xs)) if res["status"][i] == 0][:32]
        vstar = math.sqrt(2*L.E*eq.Ti/L.M_D)
        ep, ev = [], []
        for i in idx:
            xr, vr = lorentz_ref(eq, xs[i], vs[i], 1e-6)
            ep.append(np.linalg.norm(res["x"][i]-xr)/eq.a)
            ev.append(np.linalg.norm(res["v"][i]-vr)/vstar)
            check()
        out[row] = dict(n=len(idx), pos_max=max(ep), vel_max=max(ev))
        ok &= len(idx) == 32 and max(ep) < 1e-3 and max(ev) < 5e-3
    out["pass"] = bool(ok)
    return out


def rays(row, case, check, dts=DT_LSX):
    eq = L.Equilibrium(row, case)
    k = O.make_push(O.lsx_field)
    tr = O.Tracker(k, O.lsx_params(eq, L.R_WALL), eq.Z, L.R_WALL, QM, DEV)
    xs, vs = L.source(eq, 256, 2, control=True)
    H0, P0 = L.invariants(eq, xs, vs)
    K0 = 0.5*L.M_D*np.sum(vs*vs, 1)
    vstar = math.sqrt(2*L.E*eq.Ti/L.M_D)
    errs = []
    stat = None
    t0 = time.perf_counter()
    for dt in dts:
        res = tr.run(xs, vs, dt, T_WIN[row], check=check)
        H1, P1 = L.invariants(eq, res["x"], res["v"])
        errs.append([float(np.max(np.abs(H1-H0)/(L.E*eq.Ti+K0))), float(np.max(np.abs(P1-P0))/(L.M_D*eq.a*vstar))])
        if stat is None:
            stat = res["status"]
    gpu_s = time.perf_counter()-t0
    cl = L.Closure(eq)
    closed, _ = cl.closed(H0, P0)
    viol = int(np.sum(closed & (stat != 0)))
    better = all(errs[1][i] < errs[0][i] or errs[1][i] < 1e-9 for i in (0, 1))
    ok = max(errs[0]) < 3e-3 and better and viol == 0
    return dict(errors_dt1=errs[0], errors_dt05=errs[1], hits=int(np.sum(stat != 0)), closed=int(closed.sum()),
                closed_violations=viol, seconds=gpu_s, pass_=bool(ok))


# ---------------------------------------------------------------- Steinhauer & Nicks 2025 example
def sn_launch(ngrid):
    p = O.sn_params()
    ax0 = O.sn_axial(0., p)
    Be0 = float(ax0["Be"])
    Om0 = L.E*Be0/L.M_D
    H = SN_H_EV*L.E
    P = 2*H/Om0
    v = math.sqrt(2*H/L.M_D)
    psi0 = lambda r: float(O.sn_host(r, 0., p)[0])
    rg = np.linspace(1e-4, 1.2*O.SN["Rw"], 24001)
    g = L.E*O.sn_host(rg, 0*rg, p)[0]-P
    sc = np.flatnonzero(np.sign(g[:-1]) != np.sign(g[1:]))
    rc = brentq(lambda r: L.E*psi0(r)-P, rg[sc[-1]], rg[sc[-1]+1], xtol=1e-15)
    al = (np.arange(ngrid)+0.5)*(math.pi/2)/ngrid
    be = -math.pi+(np.arange(ngrid)+0.5)*2*math.pi/ngrid
    X, V, W, A, Bt = [], [], [], [], []
    worst_neg = 0.
    for a in al:
        vp = v*math.sin(a)
        fin = lambda r: P-L.E*psi0(r)-L.M_D*r*vp
        fout = lambda r: L.E*psi0(r)-P-L.M_D*r*vp
        r_in = brentq(fin, 1e-9, rc, xtol=1e-15)
        hi = 1.2*O.SN["Rw"]
        while fout(hi) < 0:
            hi *= 1.5
        r_out = brentq(fout, rc, hi, xtol=1e-15)
        for b in be:
            r0 = (r_out+r_in+(r_out-r_in)*math.sin(b))/2
            vphi = (P-L.E*psi0(r0))/(L.M_D*r0)
            d = vp*vp-vphi*vphi
            worst_neg = min(worst_neg, d/(v*v))
            if d < -1e-10*v*v:
                raise ArithmeticError("imaginary v_r at launch")
            vr = math.copysign(math.sqrt(max(d, 0.)), math.cos(b))
            X.append([r0, 0., 0.])
            V.append([vr, vphi, v*math.cos(a)])
            W.append(math.sin(a))
            A.append(a)
            Bt.append(b)
    W = np.array(W)/np.sum(W)
    return dict(x=np.array(X), v=np.array(V), w=W, alpha=np.array(A), beta=np.array(Bt), Om0=Om0, P=P, H=H,
                Be0=Be0, rc=rc, worst_negative=worst_neg, speed=v)


def sn_rates(res, w, cap):
    st, th, cyc, tret = res["status"], res["th"], res["cyc"], res["tret"]
    inf = np.inf
    t_exit = np.where((st == 1) | (st == 2), th, inf)
    t_wall = np.where(st == 3, th, inf)
    out = {}
    for n in (1, 6):
        t_ret = np.where(cyc >= n, tret[:, 0] if n == 1 else tret[:, 1], inf)
        ex = (t_exit < t_ret) & (t_exit <= cap)
        wl = (t_wall < t_ret) & (t_wall <= cap)
        cens = np.minimum(np.minimum(t_exit, t_wall), t_ret) > cap
        nu = float(np.sum(w[ex]/t_exit[ex]))
        out[str(n)] = dict(nu=nu, F=float(np.sum(w[ex])), wall_nu=float(np.sum(w[wl]/t_wall[wl])),
                      wall_F=float(np.sum(w[wl])), censored_F=float(np.sum(w[cens])),
                      censor_bound=float(np.sum(w[cens])/cap))
    return out


def sn_run(ngrid, step, check, rk4=False):
    L0 = sn_launch(ngrid)
    p = O.sn_params()
    dt = step/L0["Om0"]
    t0 = time.perf_counter()
    if rk4:
        res = O.sn_rk4(L0["x"], L0["v"], p, QM, dt, 4e-3, O.SN["Zm"], O.SN["Rw"], 6, check=check)
    else:
        tr = O.Tracker(O.make_push(O.sn_field), p, O.SN["Zm"], O.SN["Rw"], QM, DEV)
        res = tr.run(L0["x"], L0["v"], dt, 4e-3, nstop=6, check=check)
    secs = time.perf_counter()-t0
    # invariants on completed steps (no E): H and P drift
    psi_f = O.sn_host(np.hypot(res["x"][:, 0], res["x"][:, 1]), res["x"][:, 2], p)[0]
    Pf = L.M_D*(res["x"][:, 0]*res["v"][:, 1]-res["x"][:, 1]*res["v"][:, 0])+L.E*psi_f
    Hf = 0.5*L.M_D*np.sum(res["v"]**2, 1)
    drift = dict(H=float(np.max(np.abs(Hf/L0["H"]-1))), P=float(np.max(np.abs(Pf/L0["P"]-1))))
    out = dict(grid=ngrid, step=step, rk4=rk4, seconds=secs, drift=drift,
               cap2=sn_rates(res, L0["w"], 2e-3), cap4=sn_rates(res, L0["w"], 4e-3),
               status_counts={int(s): int(np.sum(res["status"] == s)) for s in range(5)},
               Om0=L0["Om0"], Be0=L0["Be0"], rc=L0["rc"], worst_negative=L0["worst_negative"])
    if ngrid == 64 and not rk4:
        # Fig. 4 pattern: a pitch node with a second-end (-Z) escape before the first return and a six-cycle
        # survivor at another phase
        st, cyc = res["status"], res["cyc"]
        nodes = []
        for a in np.unique(L0["alpha"]):
            m = L0["alpha"] == a
            esc2 = np.any(m & (st == 2) & (cyc == 0))
            surv = np.any(m & (st == 4))
            if esc2 and surv:
                nodes.append(float(a))
        out["fig4_nodes_2alpha_over_pi"] = [2*a/math.pi for a in nodes]
    return out


def sn_geometry():
    p = O.sn_params()
    P = dict(zip(O.SN_KEYS, p))
    z = np.linspace(-3, 3, 6001)
    A = O.sn_axial(z, p)
    a4 = A["Be"]*(1-A["D"])/A["RR2"]
    rg = np.linspace(1e-4, 0.8, 80001)
    psi, _, bz = O.sn_host(rg, 0*rg, p)
    Rs = float(rg[np.flatnonzero(np.sign(psi[:-1]) != np.sign(psi[1:]))[0]])
    Zs = float(brentq(lambda zz: float(O.sn_axial(zz, p)["D"]), 0.2, 2.9))
    _, _, bzw = O.sn_host(0.8, 0., p)
    Bv = A["Bv"]
    return dict(dBM=P["dBM"], Bv0=P["Bv0"], Be0=float(O.sn_axial(0., p)["Be"]), Bz_wall_mid=float(bzw),
                vacuum_ratio=float(O.sn_axial(3., p)["Bv"]/P["Bv0"]), D_mid=float(A["D"][3000]),
                D_end=float(A["D"][-1]), A4_spread=float(np.ptp(a4)/np.mean(a4)), disc_min=float(A["disc"].min()),
                Bv_max_z=float(abs(z[np.argmax(Bv)])), Rs=Rs, Zs=Zs,
                pass_=bool(abs(Rs/0.4-1) < .05 and abs(Zs-1) < .05 and np.ptp(a4)/np.mean(a4) < 1e-10
                           and A["disc"].min() > 0 and abs(abs(z[np.argmax(Bv)])-3) < 0.01))


# ---------------------------------------------------------------- driver
def main():
    pause = PauseRequest()
    if pause.requested():
        return 3
    lower_priority("idle")
    wp.init()
    if not wp.is_cuda_available() or "4060 Ti" not in wp.get_device(DEV).name:
        raise ValueError("local 4060 Ti required")
    keys = ["controls", "fields", "flights"]+[f"rays_{r}_{c}" for r in L.ROWS for c in L.CASES]+["sn_geometry", "sn_rk4_8"]
    keys += [f"sn_boris_{s}_{g}" for s in SN_STEPS for g in GRIDS]
    keys += [f"rays_{k}_halved" for k in HALVED]
    rep = RunReporter(title="T-337 stage 2: pusher and published example", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve())],
                      run_key=f"t337s2:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
    started = time.monotonic()
    cpu0 = time.process_time()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        if time.monotonic()-started > 3*GPU_CAP_S:
            raise TimeoutError("stage 2 wall cap")

    results = {}
    try:
        for key in keys:
            got = load(key)
            if got is not None:
                results[key] = got
                rep.unit_done("Units", key, already=True)
                continue
            rep.unit_started("Units", key)
            rep.set_activity(key)
            t0 = time.perf_counter()
            if key == "controls":
                r = controls(check)
            elif key == "fields":
                r = field_agreement(check)
            elif key == "flights":
                r = flights(check)
            elif key.endswith("_halved"):
                _, row, case = key[:-len("_halved")].split("_", 2)
                r = rays(row, case, check, dts=(0.5e-9, 0.25e-9))
            elif key.startswith("rays_"):
                _, row, case = key.split("_", 2)
                r = rays(row, case, check)
            elif key == "sn_geometry":
                r = sn_geometry()
            elif key == "sn_rk4_8":
                r = sn_run(8, 0.2, check, rk4=True)
            else:
                _, _, s, g = key.split("_")
                r = sn_run(int(g), float(s), check)
            r["unit_seconds"] = time.perf_counter()-t0
            save(key, r)
            results[key] = r
            rep.unit_done("Units", key)
            print(key, json.dumps(r, default=float)[:400], flush=True)
    except InterruptedError:
        rep.close(state="paused", message="resume from logs/t337/s2")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc)[:200])
        raise
    summary = gate(results)
    summary["cpu_s_this_session"] = time.process_time()-cpu0
    summary["wall_s_this_session"] = time.monotonic()-started
    out = L.load_out()
    out["stage2"] = dict(units=results, gate=summary)
    L.save_out(out)
    print(json.dumps(summary, default=float), flush=True)
    rep.close(state="finished", message="stage 2 " + ("PASS" if summary["pass_"] else "FAIL"))
    return 0


def gate(R):
    g = {}
    g["controls"] = R["controls"]["pass"]
    g["fields"] = R["fields"]["pass_"]
    g["flights"] = R["flights"]["pass"]
    # spec 4.1 step 4: a case whose 1 ns step misses is halved; it then passes on its halved unit
    g["rays"] = all(R[k]["pass_"] or R.get(k+"_halved", {}).get("pass_", False)
                    for k in R if k.startswith("rays_") and not k.endswith("_halved"))
    g["rays_halved_cases"] = [k for k in R if k.endswith("_halved")]
    g["sn_geometry"] = R["sn_geometry"]["pass_"]
    fine = R[f"sn_boris_{SN_STEPS[-1]}_64"]
    nu1, nu6 = fine["cap2"]["1"]["nu"], fine["cap2"]["6"]["nu"]
    nu1_32, nu6_32 = (R[f"sn_boris_{SN_STEPS[-1]}_32"]["cap2"][k]["nu"] for k in ("1", "6"))
    unc = max((fine["cap2"][k]["censor_bound"]+fine["cap2"][k]["wall_nu"])/SN_TARGET[int(k)] for k in ("1", "6"))
    sn = dict(nu1=nu1, nu6=nu6, ratio=nu6/nu1 if nu1 else None, err1=nu1/SN_TARGET[1]-1, err6=nu6/SN_TARGET[6]-1,
              ratio_err=(nu6/nu1)/(SN_TARGET[6]/SN_TARGET[1])-1 if nu1 else None,
              shift_32_64=max(abs(nu1/nu1_32-1), abs(nu6/nu6_32-1)), censor_wall_over_target=unc,
              fig4_nodes=fine.get("fig4_nodes_2alpha_over_pi", []),
              table={k: dict(nu1=v["cap2"]["1"]["nu"], nu6=v["cap2"]["6"]["nu"]) for k, v in R.items()
                     if k.startswith("sn_")and "cap2" in v})
    sn["pass_"] = bool(abs(sn["err1"]) <= .25 and abs(sn["err6"]) <= .25 and sn["ratio_err"] is not None
                       and abs(sn["ratio_err"]) <= .20 and sn["shift_32_64"] <= .10 and unc <= .03
                       and len(sn["fig4_nodes"]) > 0)
    g["published_example"] = sn
    g["numerics_clean"] = all(g[k] for k in ("controls", "fields", "flights", "rays", "sn_geometry"))
    g["pass_"] = g["numerics_clean"] and sn["pass_"]
    g["label"] = "PASS" if g["pass_"] else ("publication unresolved" if g["numerics_clean"] else "numerics fail")
    return g


if __name__ == "__main__":
    raise SystemExit(main())
