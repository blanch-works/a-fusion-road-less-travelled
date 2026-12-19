"""T-302 resume: rerun the cases the first pass skipped at the GPU cap, with frozen time taken out of the cap.

The launcher freezes a running job in memory while a short job uses the GPU; t302_levers times each unit with a
wall clock, so a unit that was frozen records the freeze as compute. The first pass charged two base D units this
way (base u07 at field d5cfc91e..., u11 at field 751efa16...), and the cap rule then skipped cases that fit the
40-minute GPU cap. Here every unit's excess over what its ticks need at the median rate is added to the cap
(equivalently subtracted from the spent time); nothing else changes: the same driver, cases, order, cached
units (their identities still check against the unchanged driver) and stream namespace. The first pass's skip list
is kept in logs/t302/resume.json, with the excess, for the record (levers.json may hold only case results)."""
from __future__ import annotations

import json
import sys

import numpy as np

import t302_levers as L


def freeze_excess():
    """Units whose wall time exceeds three times what their active ticks need at the median rate of their kind
    (D+T chunks 0-5, D-only chunks 6-11); the excess over that expectation is frozen time."""
    units = {p.name: json.loads(p.read_bytes()) for p in L.UNITS.glob("*.json")}
    kind = {n: int(n[-7:-5]) in L.D_CHUNKS for n in units}
    rate = {k: float(np.median([u["active_ticks"]/u["seconds"] for n, u in units.items() if kind[n] == k]))
            for k in set(kind.values())}
    excess = {}
    for n, u in units.items():
        need = u["active_ticks"]/rate[kind[n]]
        if u["seconds"] > 3*need:
            excess[n] = u["seconds"]-need
    return {("D-only" if k else "D+T"): r for k, r in rate.items()}, excess


def main():
    med, excess = freeze_excess()
    total = sum(excess.values())
    # levers.json may hold only case results: the driver reads every other key as a case. The record goes to resume.json.
    out = json.loads((L.CACHE/"levers.json").read_bytes())
    first = out.pop("skipped_first_pass", None) or (dict(skipped=out.pop("skipped")) if "skipped" in out else None)
    if first is not None:
        first.update(freeze_excess_s=excess, median_ticks_per_s=med, cap_used_s=L.GPU_CAP_S+total)
        L.save("resume.json", first)
        L.save("levers.json", out)
    L.GPU_CAP_S = L.GPU_CAP_S+total
    print("freeze excess", {k: round(v, 1) for k, v in excess.items()}, "cap now", round(L.GPU_CAP_S), flush=True)
    sys.argv = [sys.argv[0], "run"]+sys.argv[1:]
    return L.main()


if __name__ == "__main__":
    raise SystemExit(main())
