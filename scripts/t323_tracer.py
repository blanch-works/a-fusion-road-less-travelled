"""T-323. Per-particle collision rate and time step for the T-293 guiding-centre kernel (speed work, no physics change).

The sealed T-293 kernel fixes the time step, collision rate, Philox stream and noise sub-steps per Tracer, so a
Maxwellian launch (T-309, T-314: 18 speed-quantile bins) needs one tracer and one CUDA stream per bin. T-309 measured
3.8 M steps/s for that layout against 17.5 M for twelve large tracers.

per_particle(src) rewrites the push kernel of any T-293-derived source text (the sealed file, T-309's patched
potentials, T-314's return-table source) so that each particle reads these from extra columns of `lim`:
    4 dt (s), 5 nu at peak density (s^-1), 6 Philox stream, 7 Philox particle index, 8 last step (exclusive), 9 fac.
Columns 0-3 are unchanged (E0, s_lo, s_hi, class). The kernel's scalar arguments of the same names stay in the
signature and are ignored. Everything else (field, potential hook, wall, monitors, events) is the caller's source.
merge_parts() turns the binned parts that t309_resonance.build_unit / t314_return_transport.build_unit return into one
tracer whose particle i keeps its bin's dt, nu, stream, Philox index and step count, so every path is bit-identical
to the binned run. run_merged() drives merged units side by side (one tracer per unit, one stream each).

Modes (Rule W launcher): gates (GPU): T-306 E60_0.1_T bit for bit through the merged path; three T-309 a_E60_T bins
against the archived production arrays; T-312 table at ds 0.10 m, 18 bins x 1,024 sign pairs x 2 species, binned
(T-314's own module and runner) against merged, results compared bit for bit and path steps per second timed.
No new random streams: every path reuses its archived T-306 / T-309 stream or T-314's (case 50) assignment.
"""
import argparse
import json
import linecache
import math
import re
import sys
import types
from pathlib import Path
from time import monotonic

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t323"
BACKUP = MIRROR/"t323"
OUT = ROOT/"findings/t323_tracer.json"
DEVICE = "cuda:0"
LIM_COLS = 10
COL = dict(dt=4, nu=5, stream=6, pidx=7, jmax=8, fac=9)

_PUSH_HEAD = "def push("
_BODY_START = "    i = wp.tid()\n"
_BODY_END = "# ---------------------------------------------------------------- host driver\n"
_E0 = "    E0 = lim[i, 0]\n"
_LOADS = ("    pdt = lim[i, 4]\n    pnu = lim[i, 5]\n    pstream = int(lim[i, 6])\n    pidx = int(lim[i, 7])\n"
          "    pjmax = int(lim[i, 8])\n    pfac = int(lim[i, 9])\n")
_J = "        j = j0+jj\n"
_STOP = "        if j >= pjmax:\n            break\n"
_PHILOX = "philox(i, j*fac+qq, stream, 0)"
_RENAME = (("dt", "pdt"), ("nu_pk", "pnu"), ("fac", "pfac"))


def per_particle(src):
    """The push kernel of a T-293-derived source with dt, nu, Philox stream and index, step limit and fac per particle."""
    h = src.index(_PUSH_HEAD)
    b = src.index(_BODY_START, h)+len(_BODY_START)
    e = src.index(_BODY_END, b)
    body = src[b:e]
    for anchor in (_E0, _J, _PHILOX):
        if body.count(anchor) != 1:
            raise ValueError(f"per-particle anchor not unique in push: {anchor!r}")
    for tok in ("pdt", "pnu", "pstream", "pidx", "pjmax", "pfac"):
        if re.search(rf"\b{tok}\b", body):
            raise ValueError(f"name {tok} already used in push")
    body = body.replace(_PHILOX, "philox(pidx, j*pfac+qq, pstream, 0)")
    for old, new in _RENAME:
        body = re.sub(rf"\b{old}\b", new, body)
    if re.search(r"\bstream\b", body):
        raise ValueError("push uses the stream argument outside the Philox call")
    body = body.replace(_E0, _E0+_LOADS).replace(_J, _J+_STOP)
    return src[:b]+body+src[e:]


_MODULES = {}


def build_module(src, name, phi_shape="linear"):
    """Compile a source text as its own module (as T-309 and T-314 do); PHI_HOST is T-309's for non-linear shapes."""
    if name in _MODULES:
        if _MODULES[name][1] != digest(src.encode()):
            raise ValueError(f"module {name} already built from another source")
        return _MODULES[name][0]
    CACHE.mkdir(parents=True, exist_ok=True)
    fname = CACHE/f"{name}.py"
    fname.write_text(src, encoding="utf-8")
    linecache.cache[str(fname)] = (len(src), None, src.splitlines(True), str(fname))
    mod = types.ModuleType(name)
    mod.__file__ = str(fname)
    if phi_shape != "linear":
        import t309_resonance as t9
        mod.PHI_HOST = lambda r, E, a, _s=phi_shape: t9.phi_host(_s, r, E, a)
    sys.modules[name] = mod
    exec(compile(src, str(fname), "exec"), mod.__dict__)
    _MODULES[name] = (mod, digest(src.encode()))
    return mod


def kernel_module(shape="linear"):
    """Per-particle kernel on the T-292 figure-eight table, with T-309's potential shapes ('linear', 'log', 'r4')."""
    if shape == "linear":
        src = (SCRIPTS/"t293_orbits.py").read_text(encoding="utf-8")
    else:
        import t309_resonance as t9
        src = t9.patched_source(shape)
    return build_module(per_particle(src), f"t323_kernel_{shape}", shape)


def lim_columns(lims, dts, nus, streams, nsts, facs):
    """Stack per-bin lim blocks (n_b x 4) with the per-particle columns; Philox index restarts at 0 in every bin."""
    out = []
    for L, dt, nu, st, nst, fac in zip(lims, dts, nus, streams, nsts, facs):
        L = np.asarray(L, float)
        X = np.zeros((len(L), LIM_COLS))
        X[:, :4] = L[:, :4]
        X[:, COL["dt"]] = dt
        X[:, COL["nu"]] = nu
        X[:, COL["stream"]] = st
        X[:, COL["pidx"]] = np.arange(len(L))
        X[:, COL["jmax"]] = nst
        X[:, COL["fac"]] = fac
        out.append(X)
    X = np.concatenate(out)
    for c in ("stream", "pidx", "jmax", "fac"):
        if not np.array_equal(X[:, COL[c]], np.rint(X[:, COL[c]])) or X[:, COL[c]].max() >= 2**31:
            raise ValueError(f"column {c} must hold int32 integers")
    return X


_SAME = ("Ea", "a", "nu_mode", "xi_exit", "hs", "hX", "dev")


def merge_parts(parts, mod):
    """One per-particle tracer (built with mod, a per_particle module) from binned parts {tr, idx, nst, ...}."""
    import warp as wp
    trs = [p["tr"] for p in parts]
    t0 = trs[0]
    for t in trs[1:]:
        if any(getattr(t, k) != getattr(t0, k) for k in _SAME) or t.sp["qm"] != t0.sp["qm"] \
                or t.table is not t0.table or not np.array_equal(t.snap_t, t0.snap_t):
            raise ValueError("bins of one merged tracer must share species, field, table and snapshots")
    lim = lim_columns([t.lim.numpy() for t in trs], [t.dt for t in trs], [t.nu_pk for t in trs],
                      [t.stream for t in trs], [p["nst"] for p in parts], [t.fac for t in trs])
    start = np.concatenate([t.start for t in trs])
    tr = mod.Tracer(t0.table, dict(t0.sp, v=1.), start, t0.a, Ea=t0.Ea, dt_m=1., fine_m=1., nu_on=False,
                    nu_mode=t0.nu_mode, stream=0, snap_t=t0.snap_t, xi_exit=t0.xi_exit, hs=t0.hs, hX=t0.hX,
                    device=t0.dev)
    if not np.array_equal(tr.lim.numpy(), lim[:, :4]):
        raise ValueError("merged launch state differs from the bins'")
    tr.lim = wp.array(lim, dtype=wp.float64, device=t0.dev)
    tr.cls0 = np.concatenate([t.cls0 for t in trs])
    tr.mod = mod
    nst = max(p["nst"] for p in parts)
    return dict(tr=tr, mod=mod, idx=np.concatenate([p["idx"] for p in parts]), nst=nst, stream=None,
                path_steps=int(sum(p["nst"]*p["tr"].n for p in parts)), bins=len(parts))


def launch_chunk(tr, k, block_dim=256):
    """The T-293 launch_chunk argument list on tr.mod's push, with an explicit block size."""
    import warp as wp
    mod = tr.mod
    wp.launch(mod.push, dim=tr.n, inputs=[
        tr.st, tr.tt, tr.status, tr.ev, tr.cnt, tr.kick, tr.conn, tr.snap, tr.snapk,
        tr.lim, tr.tv, tr.td, tr.reg, tr.kind, tr.conn_len, tr.table["n"],
        wp.float64(tr.table["ds"]), wp.float64(tr.table["total"]), tr.snap_dev, len(tr.snap_t),
        wp.float64(mod.g2.BL), wp.float64(tr.sp["qm"]), wp.float64(tr.Ea), wp.float64(tr.a),
        wp.float64(tr.hs), wp.float64(tr.hX), wp.float64(tr.dt), wp.float64(tr.nu_pk),
        tr.nu_mode, wp.float64(tr.xi_exit), wp.float64(mod.LAM_LO), wp.float64(mod.LAM_HI), wp.float64(mod.WALL),
        tr.stream, tr.fac, tr.steps, k], device=tr.dev, block_dim=block_dim)
    tr.steps += k


def assemble(part, n):
    """As t309_resonance.assemble for one merged part; steps_total counts path steps actually taken."""
    r = part["tr"].read()
    res = {k: np.zeros((n,)+np.shape(r[k])[1:], np.asarray(r[k]).dtype)
           for k in ("state", "start", "ev", "cnt", "kick", "snap", "status")}
    for k in res:
        res[k][part["idx"]] = r[k]
    res["steps_total"] = part["path_steps"]
    return res


def run_merged(units, build, mod, check, on_done, clock, chunk=1024, block_dim=256):
    """Merged units side by side, one CUDA stream each. build(u) returns u's binned parts; on_done(u, res)."""
    import warp as wp
    parts = []
    for u in units:
        p = merge_parts(build(u), mod)
        p["n"] = 2*len(u["S"]) if "S" in u else None
        parts.append(p)
    wp.synchronize_device(DEVICE)
    streams = [wp.Stream(DEVICE) for _ in parts]
    left = [p["nst"] for p in parts]
    done = [False]*len(units)
    t_prev = monotonic()
    while not all(done):
        for i, p in enumerate(parts):
            if left[i]:
                k = min(chunk, left[i])
                with wp.ScopedStream(streams[i], sync_enter=False):
                    launch_chunk(p["tr"], k, block_dim)
                left[i] -= k
        wp.synchronize_device(DEVICE)
        now = monotonic()
        clock.add(now-t_prev)
        for i, u in enumerate(units):
            if not done[i] and left[i] == 0:
                done[i] = True
                on_done(u, assemble(parts[i], parts[i]["n"] or len(parts[i]["idx"])))
        check()
        t_prev = monotonic()


# ---------------------------------------------------------------- gates and throughput (GPU)

def _same(a, b):
    return {k: bool(np.array_equal(a[k], b[k], equal_nan=True)) for k in b}


def gate_t306(check, clock):
    """T-306 unit E60_0.1_T (mono, one bin, dt 0.10 m on the 0.05 m noise grid) through the merged path."""
    import t293_orbits as m
    import t306_efield as t6
    import t309_resonance as t9
    ref = dict(np.load(t6.CACHE/"units"/"E60_0.1_T.npz"))
    fig = m.fig8_table()
    a = float(json.loads((ROOT/"findings/t292_geometry.json").read_text())["plasma"]["a_m"])
    P = m.pool("T", a, m.POOL_N, t6.SEED0+1)
    _, S, _ = m.stratify(P, dict(m.ALLOC), t6.SEED0+11)
    sp = m.species("T")
    u = dict(key="regression", sp="T", shape="linear", maxwell=False, field=6e4, case=t6.CASE0+1, spi0=1,
             t_end=5e-3, snaps=t6.snaps_for("T", 5e-3), eT=np.ones(len(S)), S=S,
             bins=[dict(bin=0, starts=np.arange(len(S)), u=1., nu=sp["nu_pk"], dt_m=.10, fine_m=.05)])
    got = {}
    run_merged([u], lambda uu: t9.build_unit(uu, fig, a, S, "T"), kernel_module("linear"), check,
               lambda uu, res: got.setdefault("r", res), clock)
    same = _same(t6.arrays(got["r"]), ref)
    return dict(unit="T-306 E60_0.1_T", stream=m.stream_of(t6.CASE0+1, 1, 0), arrays_identical=same,
                passed=all(same.values()), n=int(len(S)*2))


def gate_t309(check, clock, bins=(0, 12, 17)):
    """Bins of T-309 unit a_E60_T (case 32, species index 1) against its archived production arrays, same rows."""
    import t293_orbits as m
    import t306_efield as t6
    import t309_resonance as t9
    ref = dict(np.load(t9.CACHE/"units"/"a_E60_T.npz"))
    fig = m.fig8_table()
    a = float(json.loads((ROOT/"findings/t292_geometry.json").read_text())["plasma"]["a_m"])
    j = t9.SPECIES.index("T")
    P = m.pool("T", a, m.POOL_N, t9.SEED0+j)
    probs, S, labels = m.stratify(P, dict(m.ALLOC), t9.SEED0+10+j)
    q, eT = t9.energies(len(S), t9.SEED0+20+j)
    c = [c for c in t9.cases() if c["name"] == "a_E60"][0]
    u = t9.units_for([c], {s: dict(q=q, eT=eT) for s in t9.SPECIES})
    u = [x for x in u if x["sp"] == "T"][0]
    allb = u["bins"]
    # the binned stream of bin bi is stream_of(case, spi0 + bi//10, bi % 10) with bi its position among all bins
    sel = [dict(b, stream=m.stream_of(u["case"], u["spi0"]+bi//10, bi % 10)) for bi, b in enumerate(allb)
           if b["bin"] in bins]
    u = dict(u, bins=sel, S=S)
    got = {}
    run_merged([u], lambda uu: t9.build_unit(uu, fig, a, S, "T"), kernel_module("linear"), check,
               lambda uu, res: got.setdefault("r", res), clock)
    res = got["r"]
    ref = {k: v for k, v in ref.items() if k != "eT"}   # per-start energies, not per path
    rows = np.concatenate([np.r_[2*b["starts"], 2*b["starts"]+1] for b in sel])
    rows.sort()
    new = t6.arrays(res)
    sub = {k: np.asarray(ref[k])[rows] for k in ref}
    same = {k: bool(np.array_equal(np.asarray(new[k])[rows], sub[k], equal_nan=True)) for k in ref}
    E = np.asarray(new["ev"])[rows]
    return dict(unit="T-309 a_E60_T", bins=list(bins), rows=int(len(rows)),
                streams=[int(b["stream"]) for b in sel], arrays_identical=same, passed=all(same.values()),
                max_energy_drift=float(E[:, 6].max()), max_bpar_dev=float(E[:, 7].max()),
                path_steps=int(res["steps_total"]))


def t312_setup(t_end):
    """T-314's new-mode module, pools and bins (case 50, Delta s 0.10 m, 0.05 m noise grid) at +20 kV/m."""
    import t306_efield as t6
    import t312_return_geometry as g12
    import t314_return_transport as t14
    pl = json.loads(t14.PLAN.read_bytes())
    band = (pl["band"]["lam_lo"], pl["band"]["lam_hi"])
    t14.shim()
    binned = t14.kernel_module("new", "linear", band)
    merged = build_module(per_particle(t14.patched_source("new", "linear", band)), "t323_kernel_t312_linear")
    fig = g12.table()
    pools = t14.pools(binned)
    units = []
    for j, sp in enumerate(t14.SPECIES):
        P = pools[sp]
        units.append(dict(key=f"thr_{sp}", sp=sp, field=2e4, case=t14.CASE0, spi0=4*j, t_end=t_end, a=t14.A,
                          maxwell=True, snaps=t6.snaps_for(sp, t_end), eT=P["eT"], fig=fig, mod=binned, S=P["S"],
                          bins=t14.bins_for(sp, P["q"], P["eT"], t14.L_PROD)))
    return t14, binned, merged, units


def throughput(t_end, layouts, check, report):
    """Binned (T-314's runner, BLOCK_DIM 32, one stream per bin) against merged (one tracer per species)."""
    import t306_efield as t6
    t14, binned, merged, units = t312_setup(t_end)
    out, ref = dict(bins=[len(u["bins"]) for u in units], paths=[2*len(u["S"]) for u in units],
                    t_end_s=t_end, runs=[]), None
    for lay in layouts:
        clock = t6.Clock()
        got = {}
        t0 = monotonic()
        if lay[0] == "binned":
            t14.run_units(units, check, lambda u, res: got.setdefault(u["key"], res), clock)
        else:
            run_merged(units, lambda u: t14.build_unit(u, u["fig"], binned, u["S"]), merged, check,
                       lambda u, res: got.setdefault(u["key"], res), clock, block_dim=lay[1])
        wall = monotonic()-t0
        steps = sum(got[u["key"]]["steps_total"] for u in units)
        arr = {u["key"]: t6.arrays(got[u["key"]]) for u in units}
        if ref is None:
            ref = arr
            same = None
        else:
            same = all(all(_same(arr[k], ref[k]).values()) for k in ref)
        row = dict(layout=lay[0], block_dim=lay[1], path_steps=int(steps), active_s=clock.active, wall_s=wall,
                   steps_per_second=steps/clock.active, identical_to_first=same)
        out["runs"].append(row)
        report(row)
    by = {}
    for r in out["runs"]:
        by.setdefault((r["layout"], r["block_dim"]), []).append(r["steps_per_second"])
    out["median_steps_per_second"] = {f"{k[0]}_{k[1]}": float(np.median(v)) for k, v in by.items()}
    best = max((v for k, v in out["median_steps_per_second"].items() if k.startswith("merged")))
    out["ratio_best_merged_to_binned"] = best/out["median_steps_per_second"]["binned_32"]
    out["identical"] = all(r["identical_to_first"] in (None, True) for r in out["runs"])
    return out


def run(mode):
    import warp as wp
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    wp.init()
    import t293_orbits as m
    import t306_efield as t6
    m.verify_rng(DEVICE)
    ident = digest(b"".join((SCRIPTS/f).read_bytes() for f in
                            ("t323_tracer.py", "t314_return_transport.py", "t309_resonance.py", "t306_efield.py",
                             "t293_orbits.py", "t292_geometry.py", "t312_return_geometry.py")))
    keys = ["compile", "gate_t306", "gate_t309", "throughput"]
    rep = RunReporter(title=f"t323_tracer {mode}", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t323_tracer_{mode}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
    udir = CACHE/"units"
    udir.mkdir(parents=True, exist_ok=True)

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    doc = dict(identity=ident, gpu_seconds_active=0.)
    try:
        for k in keys:
            check()
            p = udir/f"{k}.json"
            if p.exists() and json.loads(p.read_text()).get("identity") == ident:
                doc[k] = json.loads(p.read_text())["value"]
                doc["gpu_seconds_active"] += json.loads(p.read_text()).get("active", 0.)
                rep.unit_done("Units", k, already=True)
                continue
            rep.unit_started("Units", k)
            rep.set_activity(k)
            clock = t6.Clock()
            t0 = monotonic()
            if k == "compile":
                kernel_module("linear")
                wp.load_module(sys.modules["t323_kernel_linear"], device=DEVICE)
                _, binned, merged, _ = t312_setup(1e-4)
                wp.load_module(binned, device=DEVICE)
                wp.load_module(merged, device=DEVICE)
                val = dict(seconds=monotonic()-t0, sources={n: v[1] for n, v in _MODULES.items()})
                active = 0.
            elif k == "gate_t306":
                val = gate_t306(check, clock)
                active = clock.active
            elif k == "gate_t309":
                val = gate_t309(check, clock)
                active = clock.active
            else:
                lays = [("binned", 32), ("merged", 32), ("merged", 64), ("merged", 256), ("binned", 32),
                        ("merged", 32), ("merged", 64), ("merged", 256)]
                val = throughput(2e-3, lays, check, lambda row: print(json.dumps(row), flush=True))
                active = sum(r["active_s"] for r in val["runs"])
            print(json.dumps({k: val}, default=float), flush=True)
            data = encode(json.loads(json.dumps(dict(identity=ident, active=active, wall=monotonic()-t0, value=val),
                                                default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
            for d in (udir, BACKUP/"units"):
                d.mkdir(parents=True, exist_ok=True)
                (d/f"{k}.json").write_bytes(data)
            doc[k] = val
            doc["gpu_seconds_active"] += active
            rep.unit_done("Units", k)
            if k.startswith("gate") and not val["passed"]:
                doc["stopped"] = f"{k} failed"
                break
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
    for p in (OUT, BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    if digest((BACKUP/OUT.name).read_bytes()) != digest(data):
        raise ValueError("mirror readback")
    rep.close(state="finished", message=doc.get("stopped") or "gates and throughput done")
    return 0 if not doc.get("stopped") else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("gates",))
    return run(ap.parse_args().mode)


if __name__ == "__main__":
    sys.exit(main())
