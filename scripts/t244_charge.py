"""T-244. Explicit electron routes at fixed T-243 ion drain, no new particle sampling."""
import hashlib
import json
from math import exp, isclose, sqrt, erfc, pi
from pathlib import Path
from scipy.optimize import brentq
from estimate_stage3a_axial_potential import I_cohen

DATA = Path(__file__).resolve().parents[1] / "findings"


def barrier(x0, extra):
    """Electron Pastukhov lifetime must fall by 1 + extra at fixed density and Te."""
    if x0 <= 0.5 or extra < 0:
        raise ValueError("bad barrier or drain")
    def shape(x):
        return x * exp(x) / I_cohen(x)
    x = brentq(lambda v: shape(v) - shape(x0)/(1 + extra), .5, x0)
    # Check current with the unscaled complementary error function.
    def current(y):
        return (exp(-y)+.5*sqrt(pi/y)*erfc(sqrt(y)))/y
    if not isclose(current(x)/current(x0), 1 + extra, rel_tol=2e-11):
        raise ArithmeticError("current mismatch")
    return x


def paths(b, t, n, nt):
    d = b["direct_only"]
    thermal = n * t * 1.602176634e-16
    pump = n/nt
    ends = .5/d["tau_D_s"] + .5/d["tau_T_s"]
    ion = d["ion_W_m3"] + 1.5*thermal*pump
    for route, extra in (("paired", 0.), ("end", pump)):
        x = barrier(d["electron_x"], extra/ends)
        e = thermal*((1+x)*(ends+extra)+1.5*(pump-extra))
        if route == "paired" and not isclose(e, d["electron_W_m3"]+1.5*thermal*pump, rel_tol=1e-11):
            raise ArithmeticError("pair accounting")
        loss = ion+e
        need = (loss + b["full"]["brem_W_m3"] - .1*b["full"]["fusion_W_m3"])/(b["full"]["fusion_W_m3"]*3.5/17.6)
        yield dict(route=route, electron_x=x, ion_W_m3=ion, electron_W_m3=e, alpha_required=need,
                   **{k: dict(share=loss/b[k]["available_W_m3"], remaining_W_m3=b[k]["available_W_m3"]-loss)
                      for k in ("full","partial70")})


def main():
    files = [DATA/"t243_budget.json", DATA/"t243_pump.json"]
    budget, raw = [json.loads(p.read_bytes()) for p in files]
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files+[Path(__file__)]}
    if hashes["t243_budget.json"] != raw["sources"]["t243_budget.json"]:
        raise ValueError("budget changed")
    rows = []
    for k, block in raw["temperatures"].items():
        for r in block["rows"]:
            s = r["screen"]
            if not s["eligible"]:
                continue
            for level in ("n_tau", "upper_rate_n_tau"):
                for p in paths(budget[k], int(k), block["case"]["n_central_m3"], s[level]):
                    rows.append(dict(keV=int(k), length_m=r["L_C"], pump_s=r["tau_pump_s"], rate=level, **p))
                    print(k, int(r["L_C"]), level, p["route"], *(round(z,5) for z in (
                          p["electron_x"],p["full"]["share"],p["partial70"]["share"],p["alpha_required"])))
    if len(rows)!=24 or any(r["pump_s"]!=.01 for r in rows):
        raise ValueError("different sample")
    out = DATA/"t244_charge.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-244", sources=hashes, rows=rows), indent=1, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(out)


if __name__ == "__main__":
    main()
