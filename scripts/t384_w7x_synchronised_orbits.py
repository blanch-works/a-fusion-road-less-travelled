"""T-384. Synchronised full orbits for the T-370 scaled vacuum W7-X screen.

Run via the Rule W GPU launcher with --self-reporting. The archived T-370
inputs and results are read-only. Each launch phase and step has its own
restart file. Both sampling intervals use the same trajectory.
"""
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np
import warp as wp

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t370_w7x_orbits as wo  # noqa: E402
import t370_w7x_field as field  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode, sources  # noqa: E402

LOGD, BACKUP = ROOT/"logs/t384", MIRROR/"t384"
OUT = ROOT/"findings/t384_w7x_synchronised_orbits.json"
PHASE_ARCHIVE = wo.LOGD/"ens_phase.npz"
PHASES = ("psi", "psi_pi")
STEPS_MM, CHECKS_MM = (4, 2), (32, 16)
GC_MM = (300, 150)
HORIZON = wo.T1*wo.V0
N = 256


def require(ok, message):
    if not ok:
        raise ValueError(message)


@wp.kernel
def synchronised(st: wp.array2d(dtype=wp.float64), c: wp.array2d(dtype=wp.float64),
                 gp: wp.array(dtype=wp.float64), ev: wp.array3d(dtype=wp.float64),
                 status: wp.array(dtype=int), speed_err: wp.array(dtype=wp.float64),
                 h: wp.float64, rho: wp.float64, k0: int, n: int, kmax: int, fine: int,
                 lo: wp.float64, nom: wp.float64, hi: wp.float64):
    """FP64, unit speed, independent first hits [32/16 mm, low/nominal/high].

    0 active, 1 both lists stopped at the outer threshold, 2 horizon,
    3 invalid interpolation. A fine-only exit cannot censor the coarse list.
    """
    i = wp.tid()
    if status[i] != 0:
        return
    zero = wp.float64(0.0)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    half_h = h/two
    x = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    v = wp.vec3d(st[i, 3], st[i, 4], st[i, 5])
    err = speed_err[i]
    for j in range(n):
        k = k0+j+1
        mid = x+v*half_h
        f = wo.fld(c, gp, mid[0], mid[1], mid[2], 0)
        if not (f[3] > zero):
            status[i] = 3
            break
        t = wp.vec3d(f[0], f[1], f[2])*(half_h/rho)
        s = t*(two/(one+wp.dot(t, t)))
        v = v+wp.cross(v+wp.cross(v, t), s)
        x = mid+v*half_h
        err = wp.max(err, wp.abs(wp.length(v)-one))
        if k % fine == 0:
            fx = wo.fld(c, gp, x[0], x[1], x[2], 0)
            B = wp.vec3d(fx[0], fx[1], fx[2])
            if not (fx[3] > zero and wp.dot(B, B) > zero):
                status[i] = 3
                break
            centre = x-rho*wp.cross(B, v)/wp.dot(B, B)
            fc = wo.fld(c, gp, centre[0], centre[1], centre[2], 0)
            if not (fc[3] > zero and wp.isfinite(fc[7])):
                status[i] = 3
                break
            distance = wp.float64(k)*h
            for ix in range(2):
                if (ix == 1 or k % (fine*2) == 0) and ev[i, ix, 2] == zero:
                    if fc[7] >= lo and ev[i, ix, 0] == zero:
                        ev[i, ix, 0] = distance
                    if fc[7] >= nom and ev[i, ix, 1] == zero:
                        ev[i, ix, 1] = distance
                    if fc[7] >= hi:
                        ev[i, ix, 2] = distance
            if ev[i, 0, 2] > zero and ev[i, 1, 2] > zero:
                status[i] = 1
                break
        if k == kmax:
            status[i] = 2
    st[i, 0] = x[0]
    st[i, 1] = x[1]
    st[i, 2] = x[2]
    st[i, 3] = v[0]
    st[i, 4] = v[1]
    st[i, 5] = v[2]
    speed_err[i] = err


def labels(distance):
    d = np.asarray(distance)
    require(np.all(np.isfinite(d) & (d >= 0)), "invalid first-hit distances")
    return (d > 0) & (d <= HORIZON)


def compare(a, b, ids):
    """First method minus second. Keep T-370's exact conditional paired interval."""
    left, right = a & ~b, b & ~a
    l, r = int(left.sum()), int(right.sum())
    ci = list(map(float, wo.paired_diff_ci(l, r, len(ids))))
    j = wo.jaccard(a, b)
    return dict(n=len(ids), lost_a=int(a.sum()), lost_b=int(b.sum()), both=int((a & b).sum()),
                union=int((a | b).sum()), only_a=l, only_b=r, moved=l+r,
                only_a_ids=ids[left].tolist(), only_b_ids=ids[right].tolist(),
                diff=(l-r)/len(ids), diff_ci95=ci, jaccard=j,
                passed=bool(ci[0] <= 0 <= ci[1] and (j is None or j >= .85)))


def positions(order, sel):
    """Look up original birth IDs in a possibly reordered partial GC deck."""
    index = {int(v): i for i, v in enumerate(order)}
    require(len(index) == len(order) and all(k in index for k in sel), "GC roster mismatch")
    return np.asarray([index[k] for k in sel])


def load_archive():
    st = wo.stage_a()
    L, kB, _ = wo.scaling(st)
    sb = json.loads(wo.STATE.read_bytes())
    require(digest(wo.GRID5.read_bytes()) == sb["smap"]["file_sha256"], "changed s-map")
    ids, X, xi, shell, _, psi = wo.ens_select(st, L, N)
    with np.load(wo.ENS_NPZ) as d, np.load(PHASE_ARCHIVE) as p:
        require(np.array_equal(ids, d["sel"]) and np.array_equal(psi, d["psi"]) and
                np.array_equal(psi+np.pi, p["psi"]), "T-370 deck or phases changed")
        # T-370 leaves non-exiting FO rows active (0) on the very last step.
        require(all(np.isin(q, [0, 1, 2]).all() for q in (d["status_fo"], p["status"])) and
                np.isin(d["status_gc"], [1, 2]).all(), "failed ensemble row")
        old = dict(psi=labels(d["ev"][:, 1]), psi_pi=labels(p["ev"][:, 1]))
        orig_gc = labels(d["out_gc"][:, 7])
        rows = {"psi": d["rows"]}
    gc = {}
    for mm, file, order in ((300, wo.CKPT, np.arange(len(X))), (150, wo.CKPT2, sb["halving_subset"])):
        with np.load(file) as z:
            ident = str(z["ident"]).split(":")
            require(len(z["out"]) == len(order) and float(ident[-3]) == mm/1000 and
                    float(ident[-1]) >= wo.T1 and np.isin(z["status"], [1, 2]).all(),
                    f"incomplete GC {mm} mm")
            gc[mm] = labels(z["out"][positions(order, ids), 7])
    require(np.array_equal(orig_gc, gc[300]), "ensemble/production labels disagree")
    a = compare(old["psi"], orig_gc, ids)
    require((a["lost_a"], a["lost_b"], a["only_a"], a["only_b"]) == (54, 56, 5, 7) and
            old["psi_pi"].sum() == 53 and (old["psi_pi"] & old["psi"]).sum() == 46,
            "T-370 discordances changed")
    xs, ss = wo.scaled_coils(st["quadrature"]["n_grid"], L, kB)
    replay = wo.fo_init(X[ids], xi[ids], xs, ss, 1, psi=psi)
    require(np.allclose(replay, rows["psi"], atol=1e-12, rtol=0), "launch inverse changed")
    rows["psi_pi"] = wo.fo_init(X[ids], xi[ids], xs, ss, 1, psi=psi+np.pi)
    return dict(ids=ids, shell=shell[ids], rows=rows, old=old, gc=gc, L=L, kB=kB)


def launch_chunk(D, state, mm, k0, n, kmax):
    st, ev, q, err = state
    require(0 < n <= kmax-k0 and mm in STEPS_MM, "invalid step range")
    wp.launch(synchronised, dim=st.shape[0], device=D.dev, block_dim=wo.FO_BLOCK,
              inputs=[st, D.c, D.gp, ev, q, err, mm/1000, wo.RHO0, k0, n, kmax,
                      CHECKS_MM[1]//mm, wo.S_LO, wo.S_NOM, wo.S_HI])
    wp.synchronize_device(D.dev)


def to_device(D, rows, ev, status, err):
    return D.A(rows), D.A(ev), D.A(status, dtype=int), D.A(err)


def initial(rows):
    return rows.copy(), np.zeros((len(rows), 2, 3)), np.zeros(len(rows), np.int32), np.zeros(len(rows))


def check_state(arrays, k, kmax, mm):
    rows, ev, status, err = arrays
    require(rows.shape == (N, 6) and ev.shape == (N, 2, 3) and status.shape == err.shape == (N,)
            and 0 <= k <= kmax, "checkpoint shape or step")
    require(np.isfinite(rows).all() and np.isfinite(err).all() and np.isin(status, [0, 1, 2]).all(),
            "failed or off-grid orbit")
    require(np.all((ev >= 0) & (ev <= k*(mm/1000))), "invalid event distances")
    for j, spacing in enumerate(CHECKS_MM):
        index = ev[:, j]*1000/spacing
        require(np.all(abs(index-np.rint(index)) < 1e-8), "check spacing")
    require(np.all((ev[:, 0] == 0) | ((ev[:, 1] > 0) & (ev[:, 1] <= ev[:, 0]))),
            "fine list missed a coarse crossing")
    for i in (0, 1):
        require(np.all((ev[:, :, i+1] == 0) | ((ev[:, :, i] > 0) & (ev[:, :, i] <= ev[:, :, i+1]))),
                "unordered crossings")
    require(np.array_equal(status == 1, (ev[:, :, 2] > 0).all(1)) and
            not (status == (0 if k == kmax else 2)).any(), "inconsistent stop flags")


def run_stage(D, rows, key, mm, ident, check, rep):
    path = LOGD/(key+".npz")
    mirror = BACKUP/path.name
    kmax = int(np.ceil(HORIZON/(mm/1000)))
    k, elapsed = 0, 0.
    arrays = initial(rows)
    if path.exists():
        with np.load(path) as z:
            require(str(z["identity"]) == ident and str(z["key"]) == key, "stale checkpoint")
            k, elapsed = int(z["step"]), float(z["seconds"])
            arrays = tuple(z[t] for t in ("rows", "ev", "status", "err"))
        check_state(arrays, k, kmax, mm)
    state = to_device(D, *arrays)
    start = last = monotonic()

    def save():
        data = tuple(a.numpy() for a in state)
        field.save_npz(path, mirror, identity=ident, key=key, step=k, seconds=elapsed+monotonic()-start,
                       rows=data[0], ev=data[1], status=data[2], err=data[3])
        check_state(data, k, kmax, mm)
        return data

    chunk = 2000
    try:
        while k < kmax:
            check()
            n = min(chunk, kmax-k)
            t = monotonic()
            launch_chunk(D, state, mm, k, n, kmax)
            k += n
            chunk = int(np.clip(n/max(monotonic()-t, .001), 100, 150000))
            rep.set_activity(f"{key} step {k} of {kmax}")
            if monotonic()-last >= 15:
                save()
                last = monotonic()
    except InterruptedError:
        save()
        raise
    _, ev, status, err = save()
    return ev, dict(steps=k, seconds=elapsed+monotonic()-start, max_speed_error=float(err.max()),
                    failed=int((status == 3).sum()), stopped_outer_both=int((status == 1).sum()),
                    reached_horizon=int((status == 2).sum()), sha256=digest(path.read_bytes()))


def score(deck, fo):
    """Compare lists on the same ordered IDs. Only psi determines the ruling."""
    ids, gc, old = deck["ids"], deck["gc"], deck["old"]
    def diff(a, b):
        return compare(a, b, ids)

    gc_change = diff(gc[300], gc[150])
    results = {}
    for phase in PHASES:
        comparisons, changes = {}, {}
        for h in STEPS_MM:
            changes[f"check_32_to_16_step_{h}"] = diff(fo[phase, h, 32], fo[phase, h, 16])
            for ch in CHECKS_MM:
                a = fo[phase, h, ch]
                by_gc = {}
                for g in GC_MM:
                    row = diff(a, gc[g])
                    row["shells"] = {}
                    for q, name in enumerate(("s025", "s050")):
                        m = deck["shell"] == q
                        row["shells"][name] = compare(a[m], gc[g][m], ids[m])
                    by_gc[str(g)] = row
                comparisons[f"step_{h}_check_{ch}"] = dict(against_gc=by_gc,
                    archived_to_sync=diff(old[phase], a), lost_ids=ids[a].tolist())
        for ch in CHECKS_MM:
            changes[f"step_4_to_2_check_{ch}"] = diff(fo[phase, 4, ch], fo[phase, 2, ch])
        gates = [r["passed"] for case in comparisons.values() for r in case["against_gc"].values()]
        churn = max([gc_change["moved"]]+[v["moved"] for v in changes.values()])
        stable = len(set(gates)) == 1 and churn <= 1
        results[phase] = dict(cases=comparisons, refinements=changes, max_label_changes=churn,
                              gates_agree=len(set(gates)) == 1, stable=stable,
                              ruling=("unresolved" if not stable else "stable pass" if all(gates)
                                      else "stable miss"), diagnostic=phase != "psi")
    return dict(verdict=results["psi"]["ruling"], phases=results,
                gate="psi only, Jaccard >= 0.85 and paired 95% interval includes zero, both GC lists. "
                     "Require identical decisions and at most one changed ID per refinement.",
                archived={p: {str(g): diff(old[p], gc[g]) for g in GC_MM} for p in PHASES},
                gc_300_to_150=gc_change, archived_phase_change=diff(old["psi"], old["psi_pi"]),
                phase_change={f"step_{h}_check_{ch}": diff(fo["psi", h, ch], fo["psi_pi", h, ch])
                              for h in STEPS_MM for ch in CHECKS_MM})


def manifest():
    files = [HERE, wo.HERE, Path(field.__file__), field.STATE, field.SHELLS, wo.STATE, wo.GRID5,
             wo.ENS_NPZ, PHASE_ARCHIVE, wo.CKPT, wo.CKPT2]
    return dict(sources=sources(files), coil_file=digest(field.read_source("coil_file")),
                n=N, horizon_s=wo.T1, steps_mm=STEPS_MM, checks_mm=CHECKS_MM,
                gc_steps_mm=GC_MM, thresholds=[wo.S_LO, wo.S_NOM, wo.S_HI], warp=wp.__version__)


def main():
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if OUT.exists() or not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("already scored or D unavailable")
    tasks = {f"{p}_{h}mm": (p, h) for p in PHASES for h in STEPS_MM}
    rep = RunReporter(title="T-384 W7-X synchronised orbits", uses_gpu=True, artifacts={"score": OUT},
                      run_key="t384-"+digest(HERE.read_bytes())[:12], workers=1, workers_max=1,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE)])
    rep.plan([Phase("Orbits", keys=list(tasks), weights=[4/h for _, h in tasks.values()],
                    weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    try:
        check()
        spec = manifest()
        ident = digest(encode(spec))
        deck = load_archive()
        check()
        wp.init()
        D = wo.load_device(deck["L"], deck["kB"])
        stages, fo = {}, {}
        for key, (phase, mm) in tasks.items():
            check()
            rep.unit_started("Orbits", key)
            ev, info = run_stage(D, deck["rows"][phase], key, mm, ident, check, rep)
            for j, spacing in enumerate(CHECKS_MM):
                fo[phase, mm, spacing] = labels(ev[:, j, 1])
            info["first_hits_low_nom_high"] = {str(ch): labels(ev[:, j]).sum(0).tolist()
                                                for j, ch in enumerate(CHECKS_MM)}
            stages[key] = info
            print(key, info, flush=True)
            rep.unit_done("Orbits", key)
        check()
        require(spec == manifest(), "changed sources or archive")
        report = dict(test="T-384", model="T-370 scaled vacuum W7-X, collisionless 3.5 MeV alpha",
                      units="steps and checks in mm, event paths in m, first s >= 1 by 1 ms",
                      identity=ident, inputs=spec, birth_ids=deck["ids"].tolist(), stages=stages,
                      **score(deck, fo))
        field.write_json(OUT, report, BACKUP/OUT.name)
        print(report["verdict"], flush=True)
    except InterruptedError:
        rep.close("paused", "Resume from saved orbit steps")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", "Scored both phases and verified D copy")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
