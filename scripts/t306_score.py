"""T-306 scorer: late-window radial increments from the saved per-particle radii (CPU, no GPU).

For each D/T unit, D_inc(t1, t2) = <(r(t2) - r(t1))^2>/(2 (t2 - t1)), stratified with the T-293 weights and the
8-group jackknife, with and without the connector band, plus the tail diagnostics. A cumulative <dr^2>/(2t) that
falls with the window can hide a settled late-time rate; the increment between the last snapshots is that rate.
Strata labels follow t293_orbits.stratify: the strata in STRATA order with ALLOC counts, then the control.
"""
import json
import sys
from pathlib import Path

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t306_efield as t  # noqa: E402
from c17_batches import ROOT, digest, encode  # noqa: E402

OUT = ROOT/"findings/t306_score.json"
PAIRS = ((2e-3, 5e-3), (5e-3, 1e-2), (1e-2, 2e-2), (5e-3, 2e-2))


def labels():
    lab = []
    for name, _, _ in t.m.STRATA:
        lab += [name]*t.m.ALLOC[name]
    lab += ["control"]*t.m.ALLOC["control"]
    return np.array(lab)


def main():
    doc = json.loads(OUT.with_name("t306_efield.json").read_text())
    labs = labels()
    out = {}
    for k, u in sorted(doc["units"].items()):
        sp = k.rsplit("_", 1)[1]
        if sp == "alpha":
            continue
        arr = np.load(t.CACHE/"units"/f"{k}.npz")
        R, snaps = arr["R"], [float(x) for x in u["snaps"]]
        probs = doc["strata"][sp]["probs"]
        lab, w, grp = t.weights(labs, probs)
        allm = w > 0
        noband = allm & (lab != t.BAND)
        rows = {}
        for t1, t2 in PAIRS:
            if t1 not in snaps or t2 not in snaps:
                continue
            d = R[:, snaps.index(t2)]-R[:, snaps.index(t1)]
            x = d*d/(2*(t2-t1))
            D_, se = t.estimate(x, w, grp, allm)
            Dn, sen = t.estimate(x, w, grp, noband)
            by = {nm: float(np.mean(x[lab == nm])) for nm in list(probs)+["control"]}
            rows[f"{t1:g}-{t2:g}"] = dict(D=D_, se=se, D_no_band=Dn, se_no_band=sen, by_stratum=by,
                                          tail=t.tail(x, w, allm))
        out[k] = rows
    res = dict(increments=out, source=digest(OUT.with_name("t306_efield.json").read_bytes()),
               script=digest(Path(__file__).read_bytes()))
    data = encode(json.loads(json.dumps(res, default=float)))
    for p in (OUT, t.BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    print(digest(data), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
