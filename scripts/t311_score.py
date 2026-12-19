"""T-311 scorer: retention, heat split, loss split, retention against energy at loss and band visits ending without
loss, per law, from the unit files of scripts/t311_alpha_dwell.py (logs/t311/units); thresholds, gates and the orbit
measurement folded in; written to findings/t311_alpha_dwell.json and mirrored (Rule W launcher, CPU slot).

Statistics as T-307 (scripts/t307_score.py mask_stats, imported): 32 groups of 8,192 births, f_g = 1 - sum E_wall /
sum E0; shifts paired by group on the same births and paths. T-307's own units give the paired reference.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT  # noqa: E402
import t307_alpha_band as band  # noqa: E402
import t307_score as s7  # noqa: E402
import t311_alpha_dwell as m  # noqa: E402

OUT = ROOT/"findings/t311_alpha_dwell.json"
LAWS = ("cum", "walk", "reset", "reset_redraw")


def load_units():
    units = {}
    for p in sorted((m.CACHE/"units").glob("*.json")):
        r = json.loads(p.read_bytes())
        if r["compute"] != m.compute_identity():
            raise ValueError(f"stale unit {r['key']}")
        units[r["key"]] = r
    return units


def visit_rows(units, keys, mask):
    st = np.sum([units[k]["values"]["masks"][mask]["visits_started"] for k in keys], 0)
    lo = np.sum([units[k]["values"]["masks"][mask]["visits_lost"] for k in keys], 0)
    return dict(edges_keV=list(band.E_BINS), started=st.tolist(), lost=lo.tolist(),
                ended_without_loss=[float(1-l/s) if s else None for s, l in zip(st, lo)],
                all=float(1-lo.sum()/st.sum()) if st.sum() else None)


def energy_rows(units, keys, mask):
    E0 = sum(sum(units[k]["values"]["E0"]) for k in keys)
    Ew = np.sum([units[k]["values"]["masks"][mask]["loss_E_energy"] for k in keys], 0)
    pts = 100*Ew/E0
    return dict(edges_keV=list(band.E_BINS), lost_points=pts.tolist(),
                retention_if_losses_above_bin_only=[float(100-pts[i:].sum()) for i in range(len(pts))])


def main():
    units = load_units()
    gates = json.loads(m.GATES.read_bytes())
    th = json.loads(m.THRESH.read_bytes())
    doc = dict(test="T-311", masks=m.MASKS, clocks=m.clock_list(th), gates=gates,
               gates_passed=bool(all(gates[k]["passed"] for k in m.GATE_KEYS)),
               thresholds=dict(medians_ms=th["medians_ms"], w_trapped=th["w_trapped"], exponent_p=th["exponent_p"],
                               collapse=th["collapse"], fallback=th["fallback"],
                               curves={k: {kk: v[kk] for kk in ("n", "events", "censored_by_exit",
                                                                 "horizon_scaled_ms")}
                                       for k, v in th["curves"].items()}),
               results={}, shifts={}, visits={}, energy_at_loss={}, paired_t307={})
    u7 = s7.load_units()
    for te in band.TE_KEV:
        keys = [m.unit_key(te, 1024, b) for b in range(band.BATCHES) if m.unit_key(te, 1024, b) in units]
        if not keys:
            continue
        T = f"{te:g}"
        doc["results"][T] = {mk["name"]: s7.mask_stats(units, keys, mk["name"]) for mk in m.MASKS}
        doc["results"][T]["batches"] = len(keys)
        doc["visits"][T] = {mk["name"]: visit_rows(units, keys, mk["name"]) for mk in m.MASKS if mk["kind"] == 1}
        doc["energy_at_loss"][T] = {mk["name"]: energy_rows(units, keys, mk["name"]) for mk in m.MASKS}
        k5 = [m.unit_key(te, 512, 0)]
        if k5[0] in units:
            doc["shifts"][T] = {mk["name"]: s7.paired(units, k5, [m.unit_key(te, 1024, 0)], mk["name"])
                                for mk in m.MASKS}
        k7 = [band.unit_key(te, 1024, int(k.split("/")[3])) for k in keys]
        if all(k in u7 for k in k7):
            comb = {**{f"a{k}": u7[k] for k in k7}, **{f"b{k}": units[k] for k in keys}}
            ref = {}
            for name7 in ("k1", "black_C"):
                for mine in ("k1_exp", *LAWS):
                    E0a = s7.stack_top(comb, [f"a{k}" for k in k7], "E0")
                    E0b = s7.stack_top(comb, [f"b{k}" for k in keys], "E0")
                    if not np.array_equal(E0a, E0b):
                        raise ValueError("births differ from T-307")
                    fa = 1-s7.stack(comb, [f"a{k}" for k in k7], name7, "Ewall")/E0a
                    fb = 1-s7.stack(comb, [f"b{k}" for k in keys], mine, "Ewall")/E0b
                    d = 100*(fb-fa)
                    ref[f"{mine}-{name7}"] = dict(shift_points=float(d.mean()),
                                                  se_points=float(d.std(ddof=1)/math.sqrt(len(d))))
            doc["paired_t307"][T] = ref
    prec = {}
    for T, res in doc["results"].items():
        rows = {}
        for name in ("cum", "walk", "reset", "reset_redraw", "k1_exp"):
            s = doc["shifts"].get(T, {}).get(name)
            rows[name] = dict(half_width_95_points=1.96*100*res[name]["f_g_se"],
                              step_shift_points=None if s is None else s["shift_points"],
                              step_shift_plus_2se=None if s is None else abs(s["shift_points"])+2*s["se_points"])
        prec[T] = rows
    doc["precision"] = prec
    doc["precision_passed"] = bool(any(r["step_shift_plus_2se"] is not None for rows in prec.values() for r in rows.values()) and all(r["step_shift_plus_2se"] is None or r["step_shift_plus_2se"] <= .5
                                       for rows in prec.values() for r in rows.values()))
    cols = ("f_g %", "se", "e %", "D %", "T %", "E_loss keV", "lost MW", "passing pts", "trapped pts", "in-band pts",
            "pocket pts", "lost %", "visits/path", "visits kept %")
    summ = {}
    for T, res in doc["results"].items():
        rows = {}
        for mk in m.MASKS:
            r = res[mk["name"]]
            ls = r["loss_split"]
            vis = doc["visits"][T].get(mk["name"], {})
            vpp = None
            if mk["kind"] == 1:
                keys = [m.unit_key(float(T), 1024, b) for b in range(band.BATCHES) if m.unit_key(float(T), 1024, b) in units]
                vpp = round(float(np.mean([units[k]["values"]["masks"][mk["name"]]["visits_per_path"] for k in keys])), 2)
            rows[mk["name"]] = [round(100*r["f_g"], 2), round(100*r["f_g_se"], 2),
                                *[round(100*r["heat_fraction"][b]["fraction"], 2) for b in ("e", "D", "T")],
                                round(r["mean_energy_at_loss_keV"], 0), round(r["lost_MW"], 1),
                                round(ls["passing_side"]["energy_points"], 2),
                                round(ls["trapped_side"]["energy_points"], 2),
                                round(ls["born_in_band"]["energy_points"], 2),
                                round(ls["pocket_birth"]["energy_points"], 2), round(100*r["lost_fraction"], 2),
                                vpp, None if vis.get("all") is None else round(100*vis["all"], 1)]
        summ[T] = rows
    doc["summary"] = dict(columns=cols, rows=summ)
    orb = m.CACHE/"orbits.json"
    if orb.exists():
        doc["orbits"] = json.loads(orb.read_bytes())
    gpu = sum(u["values"]["gpu_seconds"] for u in units.values())
    doc["gpu_seconds"] = dict(units=gpu, gates=sum(gates["seconds"].values()),
                              orbits=doc.get("orbits", {}).get("seconds"))
    band.write_json(OUT, doc, m.BACKUP/"t311_alpha_dwell.json")
    print(json.dumps(dict(summary={T: {k: v[:2] for k, v in rows.items()} for T, rows in summ.items()},
                          precision_passed=doc["precision_passed"], paired_t307=doc["paired_t307"],
                          gpu=doc["gpu_seconds"]), default=float), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
