"""T-216. First-harmonic growth available on each transverse lattice (m_x = 0).
Run via scripts/launch.py --slot cpu --expect-seconds 110 -- scripts/t216_lattice.py.
"""
import json
import math
from pathlib import Path

from opentrap.runctl import PauseRequest
import t144_eta_scan as scan

ROOT = Path(__file__).resolve().parents[1]
LENGTHS = {"small": 3.191060780883806, "wide": 6.382121561767612, "strip": 25.6}
PROFILES = {"flat20": (.20, 0., 0.), "mixed16": (.16, .5, 0.),
            "flat16": (.16, 0., 0.), "mixed20": (.20, .5, 0.),
            "flat25": (.2*.1875/.15, 0., 0.), "ion20": (.20, 0., .5)}


def sample(d, ee, ei, length, m):
    p = scan.L.LayerParams(drift=d, tau=1., beta_i=.15, sigma=.645, mass_ratio=3670.48,
                           ions="magnetised", eta_e=ee, eta_i=ei)
    k = math.tau*m/length
    b = k/p.k_rho_i(1.)
    low, high = scan.lw_span(ei)
    spans = []
    for _ in range(1 + scan.LW_MAX_WIDEN):
        r = scan.L.magnetised_roots(p, b, stage_floors=(), deep=True,
                                    harmonic_floor=scan.HARMONIC_FLOOR_L, re_span=(low, high))
        if not r.complete or not r.deep or not math.isclose(p.k_ve(b)/p.omega_ci, k*d, rel_tol=1e-12):
            raise ValueError((d, ee, ei, k, r))
        xs = [z.real/p.k_ve(b) for z in r.roots]
        spans.append(dict(lo=low, hi=high, frequencies=xs))
        left = any(x <= low + scan.LW_EDGE_GAP for x in xs)
        right = any(x >= high - scan.LW_EDGE_GAP for x in xs)
        if not left and not right:
            break
        low -= scan.LW_WIDEN * left
        high += scan.LW_WIDEN * right
    else:
        raise ValueError((d, ee, ei, k, "unresolved search edge", spans))
    modes = []
    for z in r.roots:
        omega = (z.real-p.k_ve(b))/p.omega_ci
        modes.append(dict(gamma=float(z.imag/p.omega_ci), frame=float(omega),
                          selected=bool(abs(omega + 1.) <= .30)))
    return dict(m=m, k=k, roots=modes, spans=spans)


def best(rows):
    choices = [(v["gamma"], a["m"]) for a in rows for v in a["roots"] if v["selected"] and v["gamma"] > 0]
    rate, m = max(choices, default=(0., None))
    return dict(gamma=rate, m=m, amplitude_efolds_per_100=100*rate)


def inventory(paused):
    ref = json.loads((ROOT/"findings/t208_strip_modes.json").read_bytes())["roots"]
    for m in (19, 20):
        row = sample(.22, 0., 0., LENGTHS["strip"], m)
        original = ref[str(m)]["roots"][0]
        v = max(row["roots"], key=lambda w: w["gamma"])
        if not v["selected"] or abs(v["gamma"]-original["gamma_over_Om"]) > 1e-10 or abs(
                v["frame"]-original["wr_ExB_over_Om"]) > 1e-10:
            raise ValueError("T-208 regression")
    detail, peaks = {}, {}
    for name, (d, ee, ei) in PROFILES.items():
        detail[name], peaks[name] = {}, {}
        for label, ly in LENGTHS.items():
            rows = []
            for m in range(1, 100):
                if paused():
                    raise SystemExit(3)
                if .65 <= math.tau*m*d/ly <= 1.35:
                    rows.append(sample(d, ee, ei, ly, m))
            if not rows:
                raise ValueError("empty band")
            detail[name][label] = rows
            peaks[name][label] = best(rows)
        print(name, [(k, v["m"], v["gamma"]) for k,v in peaks[name].items()], flush=True)
    hit = dict(wide=peaks["flat20"]["wide"]["gamma"] >= .01,
               small=peaks["flat20"]["small"]["gamma"] < .01,
               gap=any(p["strip"]["gamma"] >= .01 and p["small"]["gamma"] < .5*p["strip"]["gamma"]
                       for p in (peaks["flat20"], peaks["mixed16"])))
    return dict(test="T-216", lengths=LENGTHS, profiles_d_ee_ei=PROFILES, peaks=peaks, detail=detail,
                verdicts={k:"HIT" if v else "MISS" for k,v in hit.items()},
                scope="m_x=0, 0.65 <= k*d <= 1.35, frame -1 +/- 0.30. Zero means no selected growing root found.")


if __name__ == "__main__":
    out = inventory(PauseRequest().requested)
    print(out["verdicts"])
    dest = ROOT/"findings/t216_lattice.json"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(dest)
