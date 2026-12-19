"""T-180. Exact circular correlations for a rigid electron translation on one CPU snapshot.

Launch with scripts/launch.py --slot cpu --self-reporting --expect-seconds 90 -- scripts/t180_alignment.py
"""
from pathlib import Path
import json
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
import t168_start_fields as fields
import t173_branch_work as replay
import t177_signed_flux as signed
import t178_mesh_translation as mesh

OFFSETS = ((0,0), (1,0), (0,1), (7,-13), (-29,17))


def correlate(fixed, moving):
    """sum_x fixed(x) moving(x-delta), indexed by delta."""
    if fixed.shape != moving.shape or fixed.ndim != 2:
        raise ValueError("expected equal 2D grids")
    return np.fft.ifft2(np.fft.fft2(fixed)*np.fft.fft2(moving).conj()).real


def maps(sources, ion, electron):
    out = {}
    for key in mesh.CHANNELS:
        s = sources[key]
        field = "db" if key.endswith("_B") else "ey"
        i, e = ion[field], electron[field]
        if key in ("gi", "qi"):
            out[key] = np.sum(s*i) + correlate(s,e)
        else:
            out[key] = np.sum(s*e) + correlate(i,s)
    for key in ("ge","qe"):
        out[key] = out[key+"_E"] + out[key+"_B"]
    out["qe_minus_ge"] = out["qe"] - out["ge"]
    i, e = ion["ey"], electron["ey"]
    out["ey_power"] = np.mean(i*i + e*e) + (2/i.size)*correlate(i,e)
    if any(not np.isfinite(a).all() for a in out.values()):
        raise ValueError("nonfinite correlation")
    return out


def assess(data):
    stats = {}
    for key, a in data.items():
        origin, mean = float(a[0,0]), float(np.mean(a))
        stats[key] = dict(origin=origin, mean=mean, cross_at_origin=origin-mean,
                          mean_over_origin=mean/origin if origin else None,
                          sd=float(np.std(a)), min=float(a.min()), max=float(a.max()),
                          n_le_origin=int(np.count_nonzero(a <= origin)))
    n = data["ey_power"].size
    def test(flag):
        return "INCONCLUSIVE" if flag is None else ("HIT" if flag else "MISS")
    g, q = (stats[k]["mean_over_origin"] for k in ("ge","qe"))
    return dict(count=n, statistics=stats, verdicts=dict(
        low_power=test(stats["ey_power"]["n_le_origin"] <= .01*n),
        mean_ge=test(None if g is None else abs(g) < .01),
        mean_qe=test(None if q is None else abs(q) > .10)))


def reconstruct(c, box, markers, check):
    mask = fields.retained_mask(c.nx,c.ny)
    if not np.array_equal(mask,box.keep.numpy()):
        raise ValueError("unexpected retained modes")
    ni = fields.vec2_complex(box.ni_hat.numpy())
    phi, db = fields.reference_solve(ni,fields.solve_params(c),mask)
    ey = fields.e_from_phi(phi,c.lx,c.ly,c.nx,c.ny)[1]
    ion = dict(ey=ey, db=fields.real_field(db,c.nx,c.ny))
    electron = {name: getattr(box,name).numpy()-v for name,v in ion.items()}
    source = signed.sources(c,markers,1,check)
    return maps(source,ion,electron)


def compare(data, x, y, direct):
    result = {}
    for key, ref in direct.items():
        a = data[key]
        scale = float(np.max(np.abs(a)))
        if not np.isfinite(ref) or not scale > 0:
            raise ValueError("invalid comparison "+key)
        result[key] = abs(float(a[y,x])-float(ref))/scale
    return result


def analyse(root, check, done):
    deps = replay.real_deps(root)
    c, B = deps["cfg"], deps["B"]
    meta, ions, ele, _ = replay.read_t172(root,deps,c)
    old = json.loads((root/"findings/t177_signed_flux.json").read_bytes())
    if (meta["split_step"] != mesh.SPLIT or old["branch_sha256"] != meta["branch_sha256"]
            or c.nx != 96 or c.ny != 96):
        raise ValueError("unexpected T-172 state")
    check()
    m = B.load_markers(c)
    if deps["fingerprint"](m) != deps["expected_fp"]:
        raise ValueError("ring fingerprint mismatch")
    B._ensure_warp_init()
    box = B._Device(c,"cpu",m)
    if not (box.em and box.stage2 and box.f32 and str(box.dev) == "cpu"):
        raise ValueError("wrong device or field path")
    m.update(ions=ions,ele=ele)
    checks = []
    for x,y in OFFSETS:
        check()
        moved = ele.copy()
        if x or y:
            moved[0] = (ele[0]+x*c.lx/c.nx)%c.lx
            moved[1] = (ele[1]+y*c.ly/c.ny)%c.ly
        replay.restore_arrays(box,m,ions,moved)
        direct = signed.sums_from_box(c,box.diagnose()[0])
        direct["ey_power"] = float(np.mean(box.ey.numpy()**2))
        if (x,y) == (0,0):
            mesh.prerequisite(direct,old["cpu_direct"])
            data = reconstruct(c,box,m,check)
        checks.append(dict(x=x,y=y,direct=direct,errors=compare(data,x,y,direct)))
        done(f"{x},{y}")
    worst = max(max(r["errors"].values()) for r in checks)
    archive = root/"logs/t180_alignment.npz"
    tmp = archive.with_suffix(".tmp.npz")
    np.savez(tmp,**data)
    tmp.replace(archive)
    return dict(test="T-180", step=mesh.SPLIT, branch_sha256=meta["branch_sha256"],
                solver_sha256=meta["sources"]["lhd_box2d.py"], maps_sha256=replay.driver.sha(archive),
                offsets_xy=checks, worst_relative=worst, validated=worst < 1e-5,
                score=assess(data) if worst < 1e-5 else None)


def main():
    from opentrap.runctl import RunReporter, Phase, lower_priority, PauseRequest
    lower_priority("idle")
    pause = PauseRequest()
    if pause.requested():
        return 3
    dst = ROOT/"findings/t180_alignment.json"
    rep = RunReporter(title="T-180 species alignment (CPU)",kind="generic",uses_gpu=False,
                      artifacts={"result":dst},resume_argv=[sys.executable,"-X","utf8",str(Path(__file__).resolve())],
                      run_key="t180_alignment",workers=1,workers_max=1)
    keys = [f"{x},{y}" for x,y in OFFSETS]
    rep.plan([Phase("Offsets",keys=keys,weights_quality="prior")])
    def check():
        if pause.requested() or rep.control().pause:
            raise replay.Paused()
    def done(key):
        rep.unit_done("Offsets",key)
        if key != keys[-1]:
            rep.unit_started("Offsets", keys[keys.index(key)+1])
    try:
        rep.unit_started("Offsets",keys[0])
        result = analyse(ROOT,check,done)
        replay.driver.write_json(dst,result)
        print(result["worst_relative"],(result["score"] or {}).get("verdicts"),flush=True)
        if not result["validated"]:
            rep.close(state="failed",message="Direct and circular sums disagree")
            return 4
    except replay.Paused:
        rep.close(state="paused",message="Resume recomputes the single snapshot")
        return 3
    except Exception as exc:
        rep.close(state="failed",message=str(exc))
        raise
    rep.close(state="finished",message="Saved "+dst.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
