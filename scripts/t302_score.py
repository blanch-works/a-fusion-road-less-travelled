"""T-302 scorer (CPU): logs/t302/levers.json and the unit files -> findings/t302_levers.json (+ D mirror c17/t302).

Adds to the driver's per-case summaries: the forecasts of the lab row scored (Fable and the Astra desk's blind
T-298 review section 1), 3 T values by p(B0) = p(5 T) B0/5, and the top-ten share corrected (Astra review section
5.1): the driver's per-species `top10_share` is the largest single group's ten over the pooled sum; here it is
bracketed from the stored per-group values at the last closure iteration (at least the ten largest group maxima
and the largest group's ten, at most the ten largest per-group tens). Unit files are read directly and recorded by
digest (T-298's base units read-only)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from c17_batches import ROOT, MIRROR, digest, encode
import t298_geometry as G

CACHE = ROOT/"logs/t302"
OUT = ROOT/"findings/t302_levers.json"
T298_UNITS = ROOT/"logs/t298/units"
FABLE = dict(dip45=(.80, .74, .86), dip60=(.64, .56, .72), tau3=(1.35, 1.20, 1.50), tau30=(.74, .65, .82),
             plug135=(.99, .95, 1.03), slosh=(1.12, 1.05, 1.20))
ASTRA = dict(slosh=(1.12, 1.04, 1.24), dip45=(.84, .76, .93), dip60=(.73, .62, .85), tau3=(1.49, 1.30, 1.71),
             tau30=(.71, .60, .83), plug135=(1.02, .96, 1.09))
ASTRA_T289_SLOSH = (1.05, 1.20)
SOURCES = {}


def last_rows(name, key):
    rows = []
    for c in range(12):
        fn = f"{name}__{key}__u{c:02d}.json"
        p = CACHE/"units"/fn
        if name == "base" and c < 6:
            p = T298_UNITS/f"M_iii__{key}__u{c:02d}.json"
        data = p.read_bytes()
        SOURCES[p.relative_to(ROOT).as_posix()] = digest(data)
        rows += json.loads(data)["rows"]
    return rows


def topten(rows, s):
    rr = [r[s] for r in rows if s in r]
    tot = sum(v["P_pump"] for v in rr)
    maxima = sorted((v["max_wP"] for v in rr), reverse=True)
    tens = sorted((v["top10"] for v in rr), reverse=True)
    return dict(lower=max(sum(maxima[:10]), tens[0])/tot, upper=sum(tens[:10])/tot, old_statistic=tens[0]/tot,
                groups=len(rr))


def main():
    lev = json.loads((CACHE/"levers.json").read_bytes())
    SOURCES["logs/t302/levers.json"] = digest((CACHE/"levers.json").read_bytes())
    kat = json.loads((CACHE/"kat.json").read_bytes())
    doc = dict(test="T-302", status="PRELIMINARY (carried from T-298; kernel reviewed by the Astra desk)", kat=kat,
               skipped=lev.get("skipped"), skipped_first_pass=json.loads((CACHE/"resume.json").read_bytes()), cases={})
    for name, r in lev.items():
        if name in ("skipped", "skipped_first_pass"):
            continue
        key = r["history"][-1]["field_key"]
        rows = last_rows(name, key)
        rec = {k: v for k, v in r.items() if k not in ("history", "group_P")}
        rec["history"] = [{k: v for k, v in h.items() if k not in ("f_tr_in",)} for h in r["history"]]
        rec["p_3T"] = r["p_mean"]*3/5
        rec["p_4T"] = r["p_mean"]*4/5
        rec["top10_last_iteration"] = {s: topten(rows, s) for s in G.SPECIES}
        for s in G.SPECIES:
            rec["per_species_last"][s]["top10_share_old_statistic"] = rec["per_species_last"][s].pop("top10_share")
        if name in FABLE:
            ratio = r["paired"]["ratio"]
            f, a = FABLE[name], ASTRA[name]
            rec["forecasts"] = dict(fable=f, fable_hit=f[1] <= ratio <= f[2], astra=a, astra_hit=a[1] <= ratio <= a[2])
            if name == "slosh":
                rec["forecasts"]["astra_t289"] = ASTRA_T289_SLOSH
                rec["forecasts"]["astra_t289_hit"] = ASTRA_T289_SLOSH[0] <= ratio <= ASTRA_T289_SLOSH[1]
        doc["cases"][name] = rec
    units = {p.name: json.loads(p.read_bytes()) for p in sorted((CACHE/"units").glob("*.json"))}
    wall = sum(u["seconds"] for u in units.values())
    ticks = sum(u["active_ticks"] for u in units.values())
    # frozen time (launcher yields) as in t302_resume: wall time beyond 3x what the ticks need at the median rate
    kind = {n: int(n[-7:-5]) >= 6 for n in units}
    rate = {k: float(np.median([u["active_ticks"]/u["seconds"] for n, u in units.items() if kind[n] == k]))
            for k in set(kind.values())}
    frozen = {n: u["seconds"]-u["active_ticks"]/rate[kind[n]] for n, u in units.items()
              if u["seconds"] > 3*u["active_ticks"]/rate[kind[n]]}
    sec = wall-sum(frozen.values())
    doc["gpu"] = dict(units=len(units), seconds=sec+kat["seconds"], unit_seconds=sec, unit_wall_seconds=wall,
                      frozen_seconds=frozen, kat_seconds=kat["seconds"], active_ticks=ticks, ticks_per_second=ticks/sec,
                      median_ticks_per_second=dict(DT=rate.get(False), D_only=rate.get(True)))
    doc["sources"] = SOURCES
    data = encode(doc)
    for p in (OUT, MIRROR/"t302"/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    tab = {}
    for n, c in doc["cases"].items():
        tab[n] = dict(p=c["p_mean"], p_sd=c["p_sd"], se_frozen=c["se_frozen_mean"], p_3T=c["p_3T"],
                      paired=c.get("paired"), f_tr_b=c["f_tr_b"], f_pass_b=c["f_pass_b"],
                      ratio_b=c["f_tr_b_over_f_pass_b"], f_tr_vol=c["f_tr_volume_mean"],
                      f_pass_vol=c["f_pass_volume_mean"], stop=c["stop_rule_passes"],
                      species={s: dict(W_rem=v["W_rem"], ess=v["ess"], top10=c["top10_last_iteration"][s],
                                       fatal=v["fatal"], holds=v["holds"], P=v["P_pump"])
                               for s, v in c["per_species_last"].items()},
                      forecasts=c.get("forecasts"))
    print(json.dumps(dict(cases=tab, gpu=doc["gpu"], skipped=doc["skipped"]), indent=1, default=float))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
