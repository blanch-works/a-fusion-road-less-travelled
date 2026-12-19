"""T-392. Refine only the T-382 charge constraints. Rule W CPU, self-reporting."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import replace
import json
import math
from pathlib import Path
import sys
from time import process_time

import numpy as np

from c17_batches import ROOT, MIRROR, checked, encode, sources
import t382_pocket_fill_recheck as P

HERE = Path(__file__).resolve()
OUT = ROOT / "findings/t392_pocket_grid.json"
PROGRESS = ROOT / "logs/t392/progress.json"
BACKUP = MIRROR / "t392"
GRIDS = (32, 64, 128, 256)
FITS = ("paid_conservative", "free_conservative", "paid_optimistic", "free_optimistic")
CAP = 240*60 - 180  # reserve three minutes for tests and launcher overhead


def extrapolate(a, b, c):
    """T-381 consecutive doublings. Only a decaying error has a finite limit."""
    d1, d2 = b-a, c-b
    p = math.log2(d1/d2) if d1*d2 > 0 else None
    observed = c+d2/(2**p-1) if p is not None and p > 0 else None
    return dict(order=p, observed_MW=observed, first_order_MW=c+d2)


def score(values):
    shifts = [100*(b-a)/a for a, b in zip(values, values[1:])]
    limits = [extrapolate(*values[i:i+3]) for i in range(len(values)-2)]
    result = dict(MW=values, shifts_pct=shifts, limits=limits, verdict="unresolved")
    if len(values) == 4:
        ends = [*values[-2:], limits[-1]["observed_MW"], limits[-1]["first_order_MW"]]
        result["shift_pass"] = abs(shifts[-1]) < 5
        if result["shift_pass"] and None not in ends:
            if min(ends) > 120:
                result["verdict"] = "robust overrun"
            elif max(ends) <= 120:
                result["verdict"] = "objection removed"
    return result


@contextmanager
def charge_rows(M, finest):
    """Append nested regions. T-354 rows_of otherwise maps *every* non-32 to 64.

    T-382 reads the module's row list again inside the pocket subdivision.
    Scope both lookups together, preserving the original 98 column positions.
    """
    _, _, T, S = P.old.p1_modules()
    original, selector = S.ROWS_ALL, S.rows_of
    positions = {n: selector(n) for n in (32, 64)}
    rows = original.copy()
    z = M.g.z
    if len(z) != 257 or not np.array_equal(M.g.bin_of, np.repeat(np.arange(32), 8)):
        raise ValueError("unexpected T-382 field mesh")
    for n in GRIDS[2:]:
        if n > finest:
            break
        edges = z[::256//n]
        start = len(M.names)
        positions[n] = list(range(len(rows), len(rows)+n))+[96, 97]
        rows.extend(range(start, start+n))
        M = replace(M, names=M.names+[f"grid{n}_{j}" for j in range(n)],
                    zlo=np.r_[M.zlo, edges[:-1]], zhi=np.r_[M.zhi, edges[1:]])
    try:
        S.ROWS_ALL, S.rows_of = rows, positions.__getitem__
        for n, pos in positions.items():
            ids = [rows[j] for j in pos]
            edges = z[::256//n]
            if (ids[-2:] != [T.IB05, T.IP05] or not np.array_equal(M.zlo[ids[:-2]], edges[:-1])
                    or not np.array_equal(M.zhi[ids[:-2]], edges[1:])):
                raise ArithmeticError(f"bad charge regions at {n}")
        yield M, positions
    finally:
        S.ROWS_ALL, S.rows_of = original, selector


def closure(fd, pk, positions):
    _, C, _, S = P.old.p1_modules()
    M = fd["Mf"]
    Q, _ = C.contents(M, fd["pop"], ftr_scale=0.)
    errors = {}
    arrays = dict(volume=M.V[S.ROWS_ALL], charge=Q[S.ROWS_ALL], family=fd["I1"]["A"],
                  rest=fd["I2"]["A"], ring=fd["E"]["ring"]["A"], pocket=pk["A"])
    for n, pos in positions.items():
        if n == 32:
            continue
        a, b = positions[n//2][0], pos[0]
        # Use slices to avoid making a second copy of every dense column.
        errors[str(n)] = {
            k: float(np.max(np.abs(v[b:b+n:2]+v[b+1:b+n:2]-v[a:a+n//2])))
            for k, v in arrays.items()}
    if max(max(row.values()) for row in errors.values()) >= 1e-9:
        raise ArithmeticError(f"split conservation failed {errors}")
    return errors


def replay(archive, cells, n, fit, row):
    mode, bracket = fit.split("_")
    prefix = "corrected" if cells == 256 else "cells_x4"
    key = f"{prefix}/{mode}/{n}/{bracket}"
    expected = archive["rows"].get(key)
    if expected is None and cells == 1024 and (n > 64 or bracket == "optimistic" or
                                             (mode == "free" and n == 32)):
        return None
    if expected is None or row["MW"] != expected["MW"]:
        raise ArithmeticError(f"T-382 mismatch {key}: {row} vs {expected}")
    return key


def main():
    from opentrap.runctl import lower_priority, PauseRequest, RunReporter, Phase
    lower_priority()
    parser = argparse.ArgumentParser()
    parser.add_argument("--through", type=int, choices=GRIDS[1:], required=True)
    end = parser.parse_args().through
    pause = PauseRequest()
    if pause.requested():
        return 3
    archive = checked(json.loads(P.OUT.read_bytes()))
    files = [HERE, P.OUT, *(ROOT/k for k in archive["sources"])]
    manifest = sources(files)
    doc = (json.loads(PROGRESS.read_bytes()) if PROGRESS.exists() else
           dict(test="T-392", sources=manifest, grids={}, replay_256={}, matches=[],
                cpu_seconds=0., case=dict(archive["case"], bins=GRIDS, turning_cells=1024),
                gate=dict(mark_MW=120, strict_shift_pct=5, fit=FITS[0])))
    if doc["sources"] != manifest:
        raise ValueError("checkpoint input mismatch")
    spent = doc["cpu_seconds"]
    grids = doc["grids"]
    if end > 64 and not grids.get(str(end//2), {}).get("complete"):
        raise ValueError("replay through 64, then time 128 before requesting 256")
    _, C, T, S = P.old.p1_modules()
    rep = RunReporter(title=f"T-392 pocket through {end}", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-392:{PROGRESS}", workers=1, workers_max=1, artifacts={"score": OUT})
    stages = [(256, 32), (256, 64)]+[(1024, n) for n in GRIDS if n <= end]
    rep.plan([Phase("Prices", keys=[f"{m}/{n}/{k}" for m, n in stages for k in FITS])])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        if spent+process_time() >= CAP:
            raise TimeoutError("CPU cap")

    def save(publish=False):
        doc["cpu_seconds"] = spent+process_time()
        data = encode(doc)
        P.atomic(PROGRESS, data)
        P.atomic(BACKUP/PROGRESS.name, data)
        if publish:
            if sources(files) != manifest:
                raise RuntimeError("input changed")
            P.atomic(BACKUP/OUT.name, data)
            P.atomic(OUT, data)

    def run(M, positions):
        phi = T.drawn_phi(M)
        pcs = T.pieces(M, S.ROWS_ALL)
        fd = None
        last = None
        for cells, n in stages:
            group = grids if cells == 1024 else doc["replay_256"]
            entry = group.setdefault(str(n), dict(fits={}))
            fits = entry["fits"]
            if entry.get("complete"):
                for fit in FITS:
                    rep.unit_done("Prices", f"{cells}/{n}/{fit}", already=True)
                continue
            check()
            if fd is None:
                rep.set_activity("Doubled ridge basis")
                fd = S.build_field(M, "ridge", phi, pcs, check, x2=True)
            if cells != last:
                rep.set_activity(f"{cells} turning cells")
                pk = P.columns(fd["Mf"], phi, pcs, S.X2["egrid"], fd["pop"], check,
                               subdivisions=cells//256)
                costs, diag = P.old.p2_costs(pk), {}
                f = P.steady(pk, diagnostics=diag)
                limits = pk["ub"]*f
                occ = P.occupancy(pk, f, fd["Mf"].V[20], costs)
                if max(diag["relative_balance"], diag["residual_L1_over_inflow"]) >= 1e-8:
                    raise ArithmeticError("steady balance")
                prefix = "corrected" if cells == 256 else "cells_x4"
                ref = archive["rows"][prefix+"/fill"]
                if any(occ[k] != ref[k] for k in ("overall_pct", "bin20_pct")):
                    raise ArithmeticError(f"fill replay failed {occ}")
                cap = P.capacity(pk, fd["Mf"].V[20])
                if max(cap["max_bin_closure"], cap["max_half_closure"]) >= 1e-9:
                    raise ArithmeticError("residence closure")
                doc[prefix] = dict(fill=occ, capacity=cap, balance=diag,
                                   max_split_errors=closure(fd, pk, positions))
                last = cells
                save()
            entry["fill_pct"] = occ["overall_pct"]
            start = process_time()
            price = P.Price(fd, phi, n)
            if len(price.Q) != n+2 or len(price.pos) != n+2:
                raise ArithmeticError("wrong number of constraints")
            for fit in FITS:
                key = f"{cells}/{n}/{fit}"
                if fit in fits:
                    rep.unit_done("Prices", key, already=True)
                    continue
                check()
                rep.unit_started("Prices", key)
                rep.set_activity(key)
                t = process_time()
                row = price.solve(pk, limits, costs if fit.startswith("paid") else None,
                                  fit.endswith("optimistic"), CAP-spent-t)
                if max(row["violation"], row["bound_violation"]) > 1e-6:
                    raise ArithmeticError(f"LP violation {key}: {row}")
                match = replay(archive, cells, n, fit, row)
                if match:
                    doc["matches"].append(match)
                fits[fit] = dict(row, uses_pocket=row["used_n0m3"] > 0, cpu_s=process_time()-t)
                save()
                rep.unit_done("Prices", key)
                print(key, row["MW"], "MW", row["pocket_A"], "A", doc["cpu_seconds"], "CPU s", flush=True)
            del price
            entry.update(complete=True, price_cpu_s=sum(r["cpu_s"] for r in fits.values()))
            if cells == 1024:
                doc["scores"] = {}
                for k in FITS:
                    series = score([grids[str(i)]["fits"][k]["MW"] for i in GRIDS if i <= n])
                    if k != FITS[0]:
                        series.pop("verdict")
                    doc["scores"][k] = series
                doc["budget_objection"] = doc["scores"][FITS[0]]["verdict"]
                doc["state"] = "finished" if n == 256 else f"through {n}"
            save(publish=cells == 1024)
            print("complete", cells, n, process_time()-start, "s for pricing this invocation", flush=True)

    try:
        check()
        with charge_rows(C.mesh(1), end) as (M, positions):
            run(M, positions)
    except InterruptedError:
        save()
        rep.close(state="paused", message="Completed fits saved")
        return 3
    except Exception as exc:
        save()
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"T-392 through {end} on both disks")
    return 0


def electron_terms(d, x, optimistic, *, entry=False):
    """Resolve T-354 electron_cost and T-364 p2_costs, in MW for both ends."""
    _, _, _, S = P.old.p1_modules()
    mirror = np.maximum(d["Rmax" if optimistic else "Rmin"], 1.05)
    norm = S.N0/1e6
    return dict(drag=float(norm*(d["drag"]@x)),
                synch=float(norm*(d["sync"]@x)*(S.F_SYNC_CREDIT if optimistic else 1.)),
                pitch=float(norm*S.KEV*((d["K"]*d["nud"]/np.log10(mirror))@x)),
                entry=float(norm*S.KEV*((d["K"]*d["nu_s"])@x)) if entry else 0.)


def ranged_fit(A, q, tol, cost, upper, seconds):
    """Same HiGHS LP as P.Price.solve, passing each two-sided row once."""
    from scipy.optimize._highspy._highs_wrapper import _highs_wrapper
    res = _highs_wrapper(cost, A.indptr, A.indices, A.data, q-tol, q+tol,
                         np.zeros_like(cost), upper, np.empty(0, np.uint8),
                         dict(threads=1, output_flag=False, presolve=False,
                              time_limit=float(seconds), solver="simplex",
                              dual_feasibility_tolerance=1e-8, primal_feasibility_tolerance=1e-9))
    if res["x"] is None:
        raise RuntimeError(res["message"])
    x, y = res["x"], res["lambda"]
    rc = cost-A.T@y
    bounded = np.isfinite(upper)
    dual = q@y-tol@abs(y)+upper[bounded]@np.minimum(rc[bounded], 0.)
    checks = dict(gap_MW=float(cost@x-dual),
                  negative_reduced_cost=float(max(0., -rc[~bounded].min())),
                  charge_excess=float(np.maximum(abs(A@x-q)-tol, 0.).max()),
                  bound_excess=float(max(0., -x.min(), (x-upper).max())))
    if max(abs(v) for v in checks.values()) > 1e-6:
        raise ArithmeticError(checks)
    return x, y, checks


def diagnose_fit(fd, pk, price, A, cost, upper, fit, keep, ref, seconds):
    _, _, _, S = P.old.p1_modules()
    opt, paid = fit.endswith("optimistic"), fit.startswith("paid")
    x, y, checks = ranged_fit(A, price.Q, price.tol, cost, upper, seconds)
    groups = (fd["I1"], fd["I2"], fd["E"]["ring"], pk)
    full = np.zeros(sum(len(d["K"]) for d in groups))
    full[np.r_[price.finite, keep]] = x
    weights = np.split(full, np.cumsum([len(d["K"]) for d in groups[:-1]]))
    ring, pocket = weights[-2:]
    # Infinite-energy columns have been excluded by Price.finite.
    ion = [float(S.N0*S.KEV/S.TAU_R/1e6*(d["K"][w > 0]@w[w > 0]))
           for d, w in zip(groups[:2], weights[:2])]
    rt = electron_terms(groups[2], ring, opt)
    pt = electron_terms(pk, pocket, opt, entry=not opt) if paid else dict.fromkeys(rt, 0.)
    terms = dict(ion_b=ion[0], ion_rest=ion[1], **{"ring_"+k: rt[k] for k in ("drag", "synch", "pitch")},
                 **{"pocket_"+k: v for k, v in pt.items()})
    total = sum(terms.values())
    current = float(P.old.F.E*S.N0*(pk["nu_s"]@pocket))
    errors = dict(total_MW=total-ref["MW"], pocket_MW=sum(pt.values())-ref["pocket_MW"],
                  pocket_A=current-ref["pocket_A"], pocket_n0m3=float(pocket.sum()-ref["used_n0m3"]))
    if abs(total-cost@x) > 1e-7 or abs(errors["total_MW"]) > 1e-6:
        raise ArithmeticError((total, cost@x, errors))
    meta, profile = {}, {}
    for k, d, w in zip(("ion_b", "ion_rest", "ring", "pocket"), groups, weights):
        ix = np.flatnonzero(w > 0)
        profile[k] = d["A"][:, ix]@w[ix]
        meta[k] = dict(inventory=float(w.sum()), selected=len(ix))
        if len(ix):
            if k.startswith("ion"):
                c = S.N0*S.KEV/S.TAU_R/1e6*d["K"][ix]
            else:
                c = (S.electron_cost(d, opt) if k == "ring" else P.old.p2_costs(pk)[opt])[ix]
            j = ix[np.argmax(c*w[ix])]
            meta[k].update(mean_keV=float(d["K"][ix]@w[ix]/w.sum()),
                           largest_orbit=dict(index=int(j), K_keV=float(d["K"][j]),
                                              first=int(d["s"][j]), last=int(d["e"][j]),
                                              MW=float(max(c*w[ix])) if paid or k != "pocket" else 0.))
    net = profile["ion_b"]+profile["ion_rest"]-profile["ring"]-profile["pocket"]
    if np.max(abs(net[price.pos]-A@x)) > 1e-9:
        raise ArithmeticError("orbit inventory projection")
    return (dict(terms_MW=terms, total_MW=total, ion_MW=sum(ion), ring_MW=sum(rt.values()),
                 pocket_MW=sum(pt.values()), pocket_A=current, groups=meta,
                 replay_errors=errors, checks=checks), net, y, profile)


def transfer(q, tol, coarse, fine, y, delta, lo, hi):
    """Decompose c·Δx = y·AΔx + (c-Aᵀy)·Δx with fine shadow prices y."""
    residual = (coarse-q)/tol
    work = y*(fine-coarse)
    order = np.argsort(-work[:-2])[:6]
    return dict(violating_bins=int(np.sum(abs(residual[:-2]) > 1+1e-7)),
                max_ratio=float(max(abs(residual[:-2]))), worst=int(np.argmax(abs(residual[:-2]))),
                delta_MW=delta, row_MW=float(work[:-2].sum()), stations_MW=float(work[-2:].sum()),
                reduced_cost_MW=float(delta-work.sum()),
                leading=[dict(bin=int(i), lo_m=float(lo[i]), hi_m=float(hi[i]),
                              old_signed_ratio=float(residual[i]), MW=float(work[i])) for i in order])


def diagnose():
    """Recover discarded orbit weights once for all archived objectives."""
    from opentrap.runctl import lower_priority, PauseRequest, RunReporter, Phase
    from scipy import sparse
    from c17_batches import digest
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    base = json.loads(OUT.read_bytes())
    base.pop("diagnosis", None)
    inputs = {k: v for k, v in base["sources"].items() if k != "scripts/"+HERE.name}
    checked(dict(sources=inputs))
    stamp = dict(archive=digest(encode(base)), driver=digest(HERE.read_bytes()))
    progress = PROGRESS.with_name("diagnosis.json")
    doc = (json.loads(progress.read_bytes()) if progress.exists() else
           dict(identity=stamp, cpu_seconds=0., rows={}, grids={}))
    if doc["identity"] != stamp:
        raise ValueError("diagnostic checkpoint mismatch")
    spent = doc["cpu_seconds"]
    keys = [f"{n}/{k}" for n in GRIDS for k in FITS]
    rep = RunReporter(title="T-392 price diagnosis", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "--diagnose"],
                      run_key=f"T-392:{progress}", workers=1, workers_max=1, artifacts={"score": OUT})
    rep.plan([Phase("Prices", keys=keys)])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        left = 570-spent-process_time()
        if left < 3:
            raise TimeoutError("T-392 diagnosis CPU cap")
        return left

    def save():
        doc["cpu_seconds"] = spent+process_time()
        data = encode(doc)
        P.atomic(progress, data)
        P.atomic(BACKUP/progress.name, data)

    def run(M):
        _, _, T, S = P.old.p1_modules()
        rep.set_activity("Rebuild the common orbit basis")
        phi = T.drawn_phi(M)
        pcs = T.pieces(M, S.ROWS_ALL)
        fd = S.build_field(M, "ridge", phi, pcs, check, x2=True)
        pk = P.columns(fd["Mf"], phi, pcs, S.X2["egrid"], fd["pop"], check, subdivisions=4)
        limits = pk["ub"]*P.steady(pk)
        keep = limits > 0
        costs = P.old.p2_costs(pk)
        g = fd["Mf"].g
        faces = dict(z=g.z.tolist(), B=(5*g.r).tolist(), phi=phi.tolist(),
                     **{k: fd["pop"][k].tolist() for k in ("fp", "ne", "nw", "nh")})
        P.atomic(progress.with_name("faces.json"), encode(faces))
        common = {}
        for n in GRIDS:
            check()
            price = P.Price(fd, phi, n)
            pos = price.pos
            ids = [S.ROWS_ALL[j] for j in pos]
            mf = fd["Mf"]
            A = sparse.hstack([price.A, -sparse.csc_matrix(pk["A"][pos][:, keep])], format="csc")
            upper = np.r_[np.full(price.A.shape[1], np.inf), limits[keep]]
            doc["grids"][str(n)] = dict(rows=len(pos), columns=A.shape[1])
            for fit in FITS:
                key = f"{n}/{fit}"
                if key in doc["rows"]:
                    rep.unit_done("Prices", key, already=True)
                    continue
                check()
                rep.unit_started("Prices", key)
                rep.set_activity(key)
                t = process_time()
                opt = fit.endswith("optimistic")
                c = np.r_[price.cost[opt][price.finite],
                          costs[opt][keep] if fit.startswith("paid") else np.zeros(keep.sum())]
                fingerprint = digest(c.tobytes()+upper.tobytes())
                if common.setdefault(fit, fingerprint) != fingerprint:
                    raise ArithmeticError("objective or caps changed")
                ref = base["grids"][str(n)]["fits"][fit]
                row, net, y, profile = diagnose_fit(fd, pk, price, A, c, upper, fit, keep, ref, check())
                row["cost_and_bounds_sha256"] = fingerprint
                if n > 32:
                    prev = json.loads(progress.with_name(f"{n//2}_{fit}.json").read_bytes())
                    row["coarse_on_fine"] = transfer(price.Q, price.tol, np.array(prev["net"])[pos],
                                                    net[pos], y, row["total_MW"]-prev["total_MW"],
                                                    mf.zlo[ids], mf.zhi[ids])
                detail = dict(net=net.tolist(), total_MW=row["total_MW"], dual=y.tolist(),
                              Q=price.Q.tolist(), tol=price.tol.tolist(), volume=mf.V[ids].tolist(),
                              **{k: v.tolist() for k, v in profile.items()})
                path = progress.with_name(f"{n}_{fit}.json")
                data = encode(detail)
                P.atomic(path, data)
                P.atomic(BACKUP/path.name, data)
                row.update(cpu_s=process_time()-t, profile_sha256=digest(data))
                doc["rows"][key] = row
                save()
                rep.unit_done("Prices", key)
                print(key, row["total_MW"], row["replay_errors"], doc["cpu_seconds"], flush=True)
            del A, price
        for fit in FITS:
            rows = [doc["rows"][f"{n}/{fit}"] for n in GRIDS]
            if len({r["cost_and_bounds_sha256"] for r in rows}) != 1:
                raise ArithmeticError("objective or caps changed")
            series = [dict(r["terms_MW"], **{k: r[k] for k in ("total_MW", "ion_MW", "ring_MW",
                                                                "pocket_MW", "pocket_A")}) for r in rows]
            doc.setdefault("doubling_exponents", {})[fit] = {
                k: [math.log2(b[k]/a[k]) if min(a[k], b[k]) > 0 else None
                    for a, b in zip(series, series[1:])] for k in series[0]}
        save()
        checked(dict(sources=inputs))
        data = encode(dict(base, diagnosis=doc))
        P.atomic(BACKUP/OUT.name, data)
        P.atomic(OUT, data)

    try:
        with charge_rows(P.old.p1_modules()[1].mesh(1), 256) as (M, _):
            run(M)
    except InterruptedError:
        save()
        rep.close(state="paused", message="Completed fits saved")
        return 3
    except Exception as exc:
        save()
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="T-392 price diagnosis verified on both disks")
    return 0


def mixed_rows(positions, coarse, fine, first=160, stop=184, outside=False):
    """Replace whole parents. Indices are the original field cells, end excluded."""
    if not 0 <= first < stop <= 256 or any(i % (256//coarse) for i in (first, stop)):
        raise ValueError("profile must split at parent boundaries")
    inner, outer = (coarse, fine) if outside else (fine, coarse)
    a, b = positions[inner][:-2], positions[outer][:-2]
    return (b[:first*outer//256]+a[first*inner//256:stop*inner//256]+b[stop*outer//256:]
            +positions[coarse][-2:])


def localise():
    """Cross the coarse and fine charge grids inside and outside the ridge."""
    from opentrap.runctl import lower_priority, PauseRequest, RunReporter, Phase
    from scipy import sparse
    from c17_batches import digest
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    base = json.loads(OUT.read_bytes())
    diagnosis = base["diagnosis"]
    checked(dict(sources={k: v for k, v in base["sources"].items() if k != "scripts/"+HERE.name}))
    path = PROGRESS.with_name("localise.json")
    stamp = dict(driver=digest(HERE.read_bytes()), archive=digest(encode(diagnosis)))
    doc = (json.loads(path.read_bytes()) if path.exists() else dict(identity=stamp, cpu_seconds=0., rows={}))
    if doc["identity"] != stamp:
        raise ValueError("localisation checkpoint mismatch")
    spent = doc["cpu_seconds"]
    _, C, T, S = P.old.p1_modules()
    fit = FITS[0]
    cases = {"32_ridge256": (32, 256), "64_ridge256": (64, 256),
             "64_ridge128": (64, 128), "128_ridge64": (64, 128, 160, 184, True),
             "128_ridge256": (128, 256), "256_ridge128": (128, 256, 160, 184, True),
             "256_ridge64": (64, 256, 160, 184, True),
             "64_left256": (64, 256, 160, 172), "64_right256": (64, 256, 172, 184)}
    rep = RunReporter(title="T-392 ridge localisation", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "--localise"],
                      run_key=f"T-392:{path}", workers=1, workers_max=1, artifacts={"score": OUT})
    rep.plan([Phase("Controls", keys=list(cases))])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        left = 560-diagnosis["cpu_seconds"]-spent-process_time()
        if left < 5:
            raise TimeoutError("T-392 follow-up CPU cap")
        return left

    def save():
        doc["cpu_seconds"] = spent+process_time()
        data = encode(doc)
        P.atomic(path, data)
        P.atomic(BACKUP/path.name, data)

    def run(M, positions):
        rep.set_activity("Rebuild common charge columns")
        phi = T.drawn_phi(M)
        pcs = T.pieces(M, S.ROWS_ALL)
        fd = S.build_field(M, "ridge", phi, pcs, check, x2=True)
        pk = P.columns(fd["Mf"], phi, pcs, S.X2["egrid"], fd["pop"], check, subdivisions=4)
        limits = pk["ub"]*P.steady(pk)
        keep = limits > 0
        pocket = P.old.p2_costs(pk)[False][keep]
        doc["ridge"] = dict(z_m=M.g.z[[160, 165, 172, 179, 184]].tolist(),
                            field_T=(5*fd["Mf"].g.r[[160, 165, 172, 179, 184]]).tolist())
        for key, spec in cases.items():
            if key in doc["rows"]:
                rep.unit_done("Controls", key, already=True)
                continue
            check()
            rep.unit_started("Controls", key)
            rep.set_activity(key)
            positions[key] = mixed_rows(positions, *spec)
            price = P.Price(fd, phi, key)
            pos = price.pos
            A = sparse.hstack([price.A, -sparse.csc_matrix(pk["A"][pos][:, keep])], format="csc")
            upper = np.r_[np.full(price.A.shape[1], np.inf), limits[keep]]
            c = np.r_[price.cost[False][price.finite], pocket]
            if digest(c.tobytes()+upper.tobytes()) != diagnosis["rows"]["64/"+fit]["cost_and_bounds_sha256"]:
                raise ArithmeticError("charges alone must change")
            x, _, checks = ranged_fit(A, price.Q, price.tol, c, upper, check())
            ni = int(price.finite[:len(fd["I1"]["K"])+len(fd["I2"]["K"])].sum())
            nr = price.A.shape[1]
            doc["rows"][key] = dict(spec=spec, bins=len(pos)-2, MW=float(c@x),
                                    ion_MW=float(c[:ni]@x[:ni]), ring_MW=float(c[ni:nr]@x[ni:nr]),
                                    pocket_MW=float(pocket@x[nr:]), checks=checks)
            del A, price
            save()
            rep.unit_done("Controls", key)
            print(key, doc["rows"][key], doc["cpu_seconds"], flush=True)
        data = encode(dict(base, localisation=doc))
        P.atomic(BACKUP/OUT.name, data)
        P.atomic(OUT, data)

    try:
        with charge_rows(C.mesh(1), 256) as (M, positions):
            run(M, positions)
    except InterruptedError:
        save()
        rep.close(state="paused", message="Completed controls saved")
        return 3
    except Exception as exc:
        save()
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="Ridge controls verified on both disks")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--localise"]:
        sys.exit(localise())
    sys.exit(diagnose() if sys.argv[1:] == ["--diagnose"] else main())
