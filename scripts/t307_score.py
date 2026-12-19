"""T-307 scorer: retention, heat split, loss split and retention against hazard from the unit files of
scripts/t307_alpha_band.py (logs/t307/units), written to findings/t307_alpha_band.json (Rule W launcher, CPU slot).

f_g = 1 - sum E_wall / sum E0 (gross retained birth energy; a prompt pocket or black hit takes its whole birth energy),
standard errors from the 32 independent groups of 8,192 (8 per batch), shifts paired by group (same births and
paths). Heat to each bath per birth energy is the FP64 rate integral up to the stop. MW at 600 MW of birth power.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402
import t307_alpha_band as m  # noqa: E402

OUT = ROOT/"findings/t307_alpha_band.json"
P_BIRTH = 600.
SIDES = {"-1": "unknown", "0": "born_in_band", "1": "passing_side", "2": "trapped_side", "3": "pocket_birth"}


def load_units():
    units = {}
    for p in sorted((m.CACHE/"units").glob("*.json")):
        r = json.loads(p.read_bytes())
        units[r["key"]] = r
    return units


def stack(units, keys, mask, field):
    return np.concatenate([np.asarray(units[k]["values"]["masks"][mask][field], float) for k in keys])


def stack_top(units, keys, field):
    return np.concatenate([np.asarray(units[k]["values"][field], float) for k in keys])


def mask_stats(units, keys, mask):
    E0 = stack_top(units, keys, "E0")
    n = stack_top(units, keys, "n")
    G = len(E0)
    Ew = stack(units, keys, mask, "Ewall")
    fg = 1-Ew/E0
    row = dict(groups=G, births=int(n.sum()), f_g=float(1-Ew.sum()/E0.sum()), f_g_se=float(fg.std(ddof=1)/math.sqrt(G)))
    heat = {}
    for b, f in (("e", "Qe"), ("D", "QD"), ("T", "QT")):
        q = stack(units, keys, mask, f)/E0
        heat[b] = dict(fraction=float(q.mean()), se=float(q.std(ddof=1)/math.sqrt(G)))
    row["heat_fraction"] = heat
    tot = sum(v["fraction"] for v in heat.values())
    row["heat_share"] = {b: v["fraction"]/tot for b, v in heat.items()} if tot > 0 else {}
    lost = stack(units, keys, mask, "lost")
    prompt = stack(units, keys, mask, "prompt")
    hand = stack(units, keys, mask, "hand")
    unres = stack(units, keys, mask, "unres")
    row.update(P_H=float(hand.sum()/n.sum()), lost_fraction=float(lost.sum()/n.sum()),
               prompt_fraction=float(prompt.sum()/n.sum()), unresolved=int(unres.sum()),
               unresolved_energy_fraction=float(stack(units, keys, mask, "Eunres").sum()/E0.sum()),
               lost_energy_fraction=float(Ew.sum()/E0.sum()),
               mean_energy_at_loss_keV=float(Ew.sum()/max(lost.sum(), 1)),
               mean_energy_at_later_loss_keV=float((Ew.sum()-prompt.sum()*m.ta.E_MONO)/max(lost.sum()-prompt.sum(), 1)),
               lost_MW=float(Ew.sum()/E0.sum()*P_BIRTH))
    split = {}
    for s, name in SIDES.items():
        cnt = sum(sum(units[k]["values"]["masks"][mask]["side_n"][s]) for k in keys)
        en = sum(sum(units[k]["values"]["masks"][mask]["side_E"][s]) for k in keys)
        split[name] = dict(count_fraction=cnt/n.sum(), energy_points=100*en/E0.sum())
    row["loss_split"] = split
    row["loss_energy_hist"] = dict(edges_keV=list(m.E_BINS), counts=np.sum([units[k]["values"]["masks"][mask]
                                                                            ["loss_E_hist"] for k in keys], 0).tolist())
    row["loss_time_hist"] = dict(edges_s=list(m.T_BINS), counts=np.sum([units[k]["values"]["masks"][mask]
                                                                         ["loss_t_hist"] for k in keys], 0).tolist())
    row["lost_by_birth_stratum"] = {s: int(sum(units[k]["values"]["masks"][mask]["lost_birth_strata"][s]
                                               for k in keys)) for s, _, _ in m.STRATA}
    row["lost_by_shell"] = np.sum([units[k]["values"]["masks"][mask]["lost_shell"] for k in keys], 0).tolist()
    hand_t = stack(units, keys, mask, "t_hand").sum()
    row["mean_time_to_handoff_tau_star"] = float(hand_t/max(hand.sum(), 1))
    row["mean_time_to_handoff_s"] = float(stack(units, keys, mask, "tphys_hand").sum()/max(hand.sum(), 1))
    L = stack(units, keys, mask, "L")
    L2 = stack(units, keys, mask, "L2")
    N = n.sum()
    Lm = L.sum()/N
    row["ledger_keV"] = dict(mean=float(Lm), se=float(math.sqrt(max(L2.sum()/N-Lm*Lm, 0.)/(N-1))))
    return row


def paired(units, ka, kb, mask, field="f_g"):
    """Group-paired difference f_g(kb) - f_g(ka) in points."""
    def per(keys):
        E0 = stack_top(units, keys, "E0")
        return 1-stack(units, keys, mask, "Ewall")/E0
    d = (per(kb)-per(ka))*100
    return dict(shift_points=float(d.mean()), se_points=float(d.std(ddof=1)/math.sqrt(len(d))))


def main():
    units = load_units()
    gates = json.loads(m.GATES.read_bytes())
    tables = json.loads(m.TABLES.read_bytes())
    doc = dict(test="T-307", stage=1, spec="notes/t307_alpha_band_spec.md", masks=m.MASKS, kappa0_s=m.KAPPA0,
               scales=list(m.SCALES), gates_passed=gates["passed"], tables=dict(
                   pocket_fraction=tables["pocket_fraction"], pocket_C_fraction=tables["pocket_C_fraction"],
                   strata=tables["strata"], sensitivity=dict(pocket=tables["sensitivity"]["pocket_change_points"],
                                                             C=tables["sensitivity"]["C_change_points"]),
                   births=tables["births"]), results={}, shifts={}, hazard_curve={})
    gpu = sum(u["values"]["gpu_seconds"] for u in units.values())
    doc["gpu_seconds_units"] = gpu
    doc["gpu_seconds_gate_parts"] = sum(v for k, v in gates.get("seconds", {}).items())
    for te in m.TE_KEV:
        for r in m.RATES:
            keys = [m.unit_key(te, r, b) for b in range(m.BATCHES) if m.unit_key(te, r, b) in units]
            if not keys:
                continue
            doc["results"][f"{te:g}/{r}"] = {mk["name"]: mask_stats(units, keys, mk["name"]) for mk in m.MASKS}
            doc["results"][f"{te:g}/{r}"]["batches"] = len(keys)
        k5 = [m.unit_key(te, 512, b) for b in range(m.BATCHES) if m.unit_key(te, 512, b) in units]
        k1 = [m.unit_key(te, 1024, b) for b in range(m.BATCHES) if m.unit_key(te, 1024, b) in units]
        k1 = k1[:len(k5)]
        sh = {}
        if k5:
            sh["rate_1024_minus_512"] = {mk["name"]: paired(units, k5, k1, mk["name"]) for mk in m.MASKS}
        kr = m.unit_key(te, 1024, 0, 2)
        if kr in units:
            sh["angular_ref2_minus_ref1"] = {mk["name"]: paired(units, [m.unit_key(te, 1024, 0)], [kr], mk["name"])
                                             for mk in m.MASKS}
            doc["results"][f"{te:g}/1024/ref2_batch0"] = {mk["name"]: mask_stats(units, [kr], mk["name"])
                                                          for mk in m.MASKS}
        doc["shifts"][f"{te:g}"] = sh
        res = doc["results"].get(f"{te:g}/1024", {})
        if res:
            curve = [dict(scale=0., kappa_3500_s=0., f_g=res["pockets"]["f_g"], se=res["pockets"]["f_g_se"])]
            curve += [dict(scale=s, kappa_3500_s=s*m.KAPPA0, f_g=res[f"k{s:g}"]["f_g"], se=res[f"k{s:g}"]["f_g_se"])
                      for s in m.SCALES]
            curve.append(dict(scale="black_Cminus", f_g=res["black_Cminus"]["f_g"], se=res["black_Cminus"]["f_g_se"]))
            curve.append(dict(scale="black_C", f_g=res["black_C"]["f_g"], se=res["black_C"]["f_g_se"]))
            doc["hazard_curve"][f"{te:g}"] = curve
    # precision gate (spec 2.2 item 4) on the central finite mask and the black strip
    prec = {}
    for te in m.TE_KEV:
        rows = {}
        for name in ("k1", "black_C", "black_Cminus", "closed"):
            r = doc["results"].get(f"{te:g}/1024", {}).get(name)
            s = doc["shifts"].get(f"{te:g}", {}).get("rate_1024_minus_512", {}).get(name)
            a = doc["shifts"].get(f"{te:g}", {}).get("angular_ref2_minus_ref1", {}).get(name)
            if r is None:
                continue
            rows[name] = dict(half_width_95_points=1.96*100*r["f_g_se"],
                              rate_shift_plus_2se=None if s is None else abs(s["shift_points"])+2*s["se_points"],
                              angular_shift_plus_2se=None if a is None else abs(a["shift_points"])+2*a["se_points"])
        prec[f"{te:g}"] = rows
    doc["precision"] = prec
    central = {f"{te:g}": doc["results"].get(f"{te:g}/1024", {}).get("k1", {}).get("f_g") for te in m.TE_KEV}
    doc["stage2_trigger"] = dict(central=central, run=any(v is not None and .70 <= v <= .90 for v in central.values()))
    cols = ("f_g %", "se", "e %", "D %", "T %", "P_H", "E_loss keV", "E_later keV", "lost MW", "passing pts",
            "trapped pts", "in-band pts", "pocket pts", "lost %")
    summ = {}
    for te in m.TE_KEV:
        res = doc["results"].get(f"{te:g}/1024", {})
        rows = {}
        for name, r in res.items():
            if not isinstance(r, dict) or "f_g" not in r:
                continue
            ls = r["loss_split"]
            rows[name] = [round(100*r["f_g"], 2), round(100*r["f_g_se"], 2),
                          *[round(100*r["heat_fraction"][b]["fraction"], 2) for b in ("e", "D", "T")],
                          round(r["P_H"], 4), round(r["mean_energy_at_loss_keV"], 0),
                          round(r["mean_energy_at_later_loss_keV"], 0), round(r["lost_MW"], 1),
                          round(ls["passing_side"]["energy_points"], 2), round(ls["trapped_side"]["energy_points"], 2),
                          round(ls["born_in_band"]["energy_points"], 2), round(ls["pocket_birth"]["energy_points"], 2),
                          round(100*r["lost_fraction"], 2)]
        summ[f"{te:g}"] = rows
    doc["summary"] = dict(columns=cols, rows=summ)
    cal = m.CACHE/"calib"/"units"
    if cal.exists():
        cu = {}
        for p in sorted(cal.glob("*.json")):
            r = json.loads(p.read_bytes())
            cu[r["key"]] = dict(values=r["values"])
        cres = {}
        for te in m.TE_KEV:
            keys = [k for k in cu if k.startswith(f"cal/{te:g}/")]
            if not keys:
                continue
            names = list(cu[keys[0]]["values"]["masks"].keys())
            cres[f"{te:g}"] = {nm: mask_stats(cu, keys, nm) for nm in names}
            cres[f"{te:g}"]["batches"] = len(keys)
            cres[f"{te:g}"]["laws"] = cu[keys[0]]["values"]["laws"]
        doc["calibrated"] = cres
        doc["calibrated_summary"] = {te: {nm: [round(100*r["f_g"], 2), round(100*r["f_g_se"], 2),
                                               round(r["lost_MW"], 1)]
                                          for nm, r in v.items() if isinstance(r, dict) and "f_g" in r}
                                     for te, v in cres.items()}
        doc["gpu_seconds_calibrated_units"] = sum(u["values"]["gpu_seconds"] for u in cu.values())
    fitp = m.CACHE/"calib"/"fit.json"
    if fitp.exists():
        doc["calibration_fit"] = json.loads(fitp.read_bytes())
    data = encode(json.loads(json.dumps(doc, default=float)))
    OUT.write_bytes(data)
    (m.BACKUP/"t307_alpha_band.json").parent.mkdir(parents=True, exist_ok=True)
    (m.BACKUP/"t307_alpha_band.json").write_bytes(data)
    if digest((m.BACKUP/"t307_alpha_band.json").read_bytes()) != digest(data):
        raise ValueError("mirror readback")
    for te in m.TE_KEV:
        res = doc["results"].get(f"{te:g}/1024", {})
        if res:
            print(te, {k: round(100*res[k]["f_g"], 2) for k in ("closed", "pockets", "black_C", "black_Cminus", "k1",
                                                                "k0.25", "k4", "gamma0.5", "inner_half",
                                                                "k1_pockets_kept")}, flush=True)
    print(json.dumps(doc["summary"]["rows"]), flush=True)
    if "calibrated_summary" in doc:
        print(json.dumps(doc["calibrated_summary"]), flush=True)
    print(json.dumps(dict(stage2=doc["stage2_trigger"], gpu=gpu)), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
