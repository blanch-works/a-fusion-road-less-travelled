"""T-247. Total auxiliary power that can miss the central plasma under the stated Q10 model."""
import json
import hashlib
from math import sqrt, pi, isclose
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/"findings"


def main():
    paths = [DATA/name for name in ("t243_budget.json","t244_charge.json","t246_field.json")]
    b, c, f = [json.loads(p.read_bytes()) for p in paths]
    sha = {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths+[Path(__file__)]}
    if sha["t243_budget.json"]!=c["sources"]["t243_budget.json"] or sha["t244_charge.json"]!=f["sources"]["t244_charge.json"]:
        raise ValueError("source mismatch")
    d = b["30"]["full"]
    loss, = [r for r in c["rows"] if (r["keV"],r["length_m"],r["rate"],r["route"])==(30,300,"upper_rate_n_tau","end")]
    rows = []
    for r in f["rows"]:
        if r["B_throat_T"]!=25:
            continue
        a = r["a_m"]
        v = pi*a*a*300
        power = v*d["fusion_W_m3"]
        if not isclose(power,1e9*r["fusion_GW"]):
            raise ArithmeticError("volume")
        for label, dep in [("70pct",.70), ("edge",r["alpha"]["intact"])]:
            left = power*(.1+dep*3.5/17.6)-v*(d["brem_W_m3"]+loss["ion_W_m3"]+loss["electron_W_m3"])
            if not isclose(left,power*3.5/17.6*(dep-r["alpha_required"])):
                raise ArithmeticError("energy")
            for g in (1,10):
                radial = 2*pi*a*300*r["transport"]["classical_W_m2"]*g
                headroom = left-radial
                rows.append(dict(fusion_GW=r["fusion_GW"], deposit_case=label, alpha_fraction=dep,
                                 a_over_LT=g, throat_radius_m=a/sqrt(5), barrier_radius_m=a/sqrt(.3),
                                 before_radial_W=left, ion_radial_W=radial,
                                 max_chi_over_classical=left/radial, max_unreturned_W=headroom,
                                 min_deposition_at_40MW=r["alpha_required"]+(radial+40e6)/(power*3.5/17.6)))
                print(r["fusion_GW"],label,g,*(round(x,5) for x in
                      (left/1e6,radial/1e6,headroom/1e6,left/radial,rows[-1]["min_deposition_at_40MW"])))
    if len(rows)!=8:
        raise ValueError("wrong grid")
    out = DATA/"t247_headroom.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-247",sources=sha,rows=rows),indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)


if __name__ == "__main__":
    main()
