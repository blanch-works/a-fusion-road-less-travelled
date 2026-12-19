"""T-303 scorer (CPU): parts 1 and 2 -> findings/t303_pump_precision.json (+ D mirror c17/t303).

Reads unit files directly (T-298 units read-only; T-303 part 1 logs/t303/units; part 2 logs/t303/part2) and records
their digests. Top-ten share (Astra review section 5.1 correction): exact where per-parent top tens were kept (the
24 T-298 groups rerun at the final field, part 2), otherwise bracketed from the stored per-group values: at least the
ten largest group maxima (each is one parent) and the largest single group's ten, at most the sum of the ten largest
per-group tens.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from c17_batches import ROOT, MIRROR, digest, encode
import t298_geometry as G
import t298_pump_profile as P

T298_UNITS = ROOT/"logs/t298/units"
U1 = ROOT/"logs/t303/units"
C2 = ROOT/"logs/t303/part2"
OUT = ROOT/"findings/t303_pump_precision.json"
KEY = "d5cfc91ed9d0ce95"
KEY_DZ = "5ed968b2ec121cce"
NU = {s: G.nu_entry(s) for s in G.SPECIES}
SOURCES = {}


def unit_rows(name, key, chunks):
    rows = []
    for c in chunks:
        fn = f"{name}__{key}__u{c:02d}.json"
        p = T298_UNITS/fn if (T298_UNITS/fn).exists() else U1/fn
        data = p.read_bytes()
        SOURCES[p.relative_to(ROOT).as_posix()] = digest(data)
        rows += json.loads(data)["rows"]
    return rows


def rate(rows, key="P_pump"):
    return np.array([sum(.5*NU[s]*r[s][key] for s in G.SPECIES) for r in rows])


def jk_mean(x):
    n = len(x)
    jk = np.array([(x.sum()-x[i])/(n-1) for i in range(n)])
    return float(x.mean()), math.sqrt((n-1)/n*np.sum((jk-jk.mean())**2))


def paired(a, b):
    n = len(a)
    r = b.mean()/a.mean()
    jk = np.array([(b.sum()-b[i])/(a.sum()-a[i]) for i in range(n)])
    se = math.sqrt((n-1)/n*np.sum((jk-jk.mean())**2))
    return dict(ratio=float(r), se=float(se), upper95=float(abs(r-1)+1.96*se), groups=n,
                pass_2pct=bool(abs(r-1)+1.96*se < .02))


def topten_bracket(rows, s):
    tot = sum(r[s]["P_pump"] for r in rows)
    maxima = sorted((r[s]["max_wP"] for r in rows), reverse=True)
    tens = sorted((r[s]["top10"] for r in rows), reverse=True)
    lo = max(sum(maxima[:10]), tens[0])
    return dict(lower=lo/tot, upper=sum(tens[:10])/tot, old_statistic=tens[0]/tot)


def broad_old(r, s):
    return sum(row[0] for row in r[s]["band_pump"])


def precision(base):
    geom = P.geometry_of(P.CONFIGS["M_iii"])
    out = {}
    tt = json.loads((C2/"topten.json").read_bytes()) if (C2/"topten.json").exists() else None
    for n in (24, 48, 96):
        rows = base[:n]
        if len(rows) < n:
            continue
        pl = P.pooled(rows, geom)
        per = {}
        for s in G.SPECIES:
            v = pl["per_species"][s]
            per[s] = dict(P=v["P_pump"], ess=v["ess"], W_rem=v["W_rem"], top10=topten_bracket(rows, s))
            if n == 24 and tt:
                per[s]["top10"]["exact"] = tt[s]["top10_share"]
                per[s]["top10"]["largest_parent_share"] = tt[s]["largest_share"]
        out[str(n)] = dict(p=pl["p"], se=pl["se"], rel_se=pl["rel_se"], ratio_to_0p1209=pl["p"]/.1209,
                           per_species=per)
    return out


def part2(base, dt2):
    files = sorted((C2/"units").glob("*.json")) if (C2/"units").exists() else []
    if not files:
        return None
    u = {}
    for p in files:
        data = p.read_bytes()
        SOURCES[p.relative_to(ROOT).as_posix()] = digest(data)
        r = json.loads(data)
        t = r["ident"]["ticks"]
        for row in r["rows"]:
            u.setdefault(t, {})[row["group"]] = row
    if 16 not in u:
        return None
    g16 = sorted(u[16])
    B16 = {s: np.array([u[16][g][s]["P"] for g in g16]) for s in G.SPECIES}
    out = dict(replicate_groups=len(g16), parents_per_species=len(g16)*32768)
    # new broad band at 16 ticks against the T-298-style broad band of the 96 base groups
    Bn = .5*NU["D"]*B16["D"]+.5*NU["T"]*B16["T"]
    bmean, bse = jk_mean(Bn)
    Bo = np.array([sum(.5*NU[s]*broad_old(r, s) for s in G.SPECIES) for r in base])
    omean, ose = jk_mean(Bo)
    O16 = rate(base)-Bo
    o16, o16se = jk_mean(O16)
    p16 = o16+bmean
    se16 = math.hypot(o16se, bse)
    out["t16"] = dict(broad_new=bmean, broad_new_se=bse, broad_old_96=omean, broad_old_96_se=ose,
                      other_strata_96=o16, other_strata_96_se=o16se, p=p16, se=se16,
                      broad_se_over_p=bse/p16, stop_broad_se_below_1pct=bool(bse/p16 < .01),
                      p_old_96=float(rate(base).mean()),
                      per_species={s: dict(broad_new=float(B16[s].mean()),
                                           broad_old=float(np.mean([broad_old(r, s) for r in base])),
                                           ess_broad=float(B16[s].sum()**2/sum(u[16][g][s]["sum_wP2"] for g in g16)),
                                           top10_broad=float(sum(sorted((v for g in g16 for v in
                                                                         u[16][g][s]["top10"]["values"]),
                                                                        reverse=True)[:10])/B16[s].sum()),
                                           cells=np.mean([u[16][g][s]["cells"] for g in g16], axis=0).tolist(),
                                           fatal=sum(u[16][g][s]["fatal"] for g in g16),
                                           holds=sum(u[16][g][s]["holds"] for g in g16))
                                   for s in G.SPECIES})
    if 32 in u and sorted(u[32]) == g16:
        B32 = {s: np.array([u[32][g][s]["P"] for g in g16]) for s in G.SPECIES}
        Bn32 = .5*NU["D"]*B32["D"]+.5*NU["T"]*B32["T"]
        dB, dBse = jk_mean(Bn32-Bn)
        n = len(dt2)
        Ob = O16[:n]
        Bo32 = np.array([sum(.5*NU[s]*broad_old(r, s) for s in G.SPECIES) for r in dt2])
        O32 = rate(dt2)-Bo32
        dO, dOse = jk_mean(O32-Ob)
        p16p = Ob.mean()+bmean
        p32 = O32.mean()+Bn32.mean()
        out["t32"] = dict(broad_shift=dB, broad_shift_se=dBse, other_shift=dO, other_shift_se=dOse,
                          other_groups=n, p16_paired=p16p, p32=p32, ratio=p32/p16p,
                          ratio_se=math.hypot(dBse, dOse)/p16p,
                          upper95=abs(p32/p16p-1)+1.96*math.hypot(dBse, dOse)/p16p)
        out["t32"]["pass_2pct"] = bool(out["t32"]["upper95"] < .02)
    return out


def main():
    base = unit_rows("M_iii", KEY, range(24))
    doc = dict(test="T-303", status="PRELIMINARY (T-298 kernel reviewed by the Astra desk: no factor error)",
               field_key=KEY)
    doc["precision"] = precision(base)
    gate = {}
    for name, key in (("dz2", KEY_DZ), ("dt2", KEY)):
        for n in (48, 36):
            try:
                alt = unit_rows(f"M_iii_{name}", key, range(n//4))
            except FileNotFoundError:
                continue
            b = base[:n]
            gate[name] = dict(paired(rate(b), rate(alt)), p_alt=float(rate(alt).mean()), p_base=float(rate(b).mean()))
            break
    doc["gate6"] = gate
    dt2 = unit_rows("M_iii_dt2", KEY, range(12))
    doc["part2"] = part2(base, dt2)
    for name in ("ray.json", "topten.json"):
        p = C2/name
        if p.exists():
            doc[name[:-5]] = json.loads(p.read_bytes())
            SOURCES[p.relative_to(ROOT).as_posix()] = digest(p.read_bytes())
    if "topten" in doc:
        doc["topten"] = {k: v for k, v in doc["topten"].items() if k != "groups"}
    units1 = [json.loads(p.read_bytes()) for p in sorted(U1.glob("*.json"))]
    units2 = [json.loads(p.read_bytes()) for p in sorted((C2/"units").glob("*.json"))] if (C2/"units").exists() else []
    s1 = sum(u["seconds"] for u in units1)
    s2 = sum(u["seconds"] for u in units2)
    t1 = sum(u["active_ticks"] for u in units1)
    extra = sum(doc.get(k, {}).get("seconds", 0.) for k in ("ray", "topten"))
    doc["gpu"] = dict(part1_seconds=s1, part1_units=len(units1), part2_broad_seconds=s2, part2_units=len(units2),
                      part2_diagnostics_seconds=extra, total_seconds=s1+s2+extra,
                      part1_ticks_per_second=t1/s1 if s1 else None)
    p96 = doc["precision"].get("96")
    score = {}
    if p96:
        score["p96_within_3pct"] = dict(value=p96["p"], hit=abs(p96["p"]/.1209-1) <= .03)
        e = p96["per_species"]["D"]["ess"]
        score["D_ess_96"] = dict(value=e, hit=1500 < e < 3000)
    for k in ("dz2", "dt2"):
        if k in gate:
            score[k] = dict(ratio=gate[k]["ratio"], upper95=gate[k]["upper95"], hit=gate[k]["pass_2pct"])
    doc["forecast_scoring"] = score
    doc["sources"] = SOURCES
    data = encode(doc)
    for p in (OUT, MIRROR/"t303"/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    show = dict(precision=doc["precision"], gate6=gate, part2=doc["part2"], ray=doc.get("ray"),
                topten=doc.get("topten"), gpu=doc["gpu"], score=score)
    print(json.dumps(show, indent=1, default=float))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
