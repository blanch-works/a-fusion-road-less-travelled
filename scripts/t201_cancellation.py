"""T-201. Signed cancellation ratio by |my|. Recheck T-198 before interpreting it."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

GROUPS = ((1, 7), (8, 14), (15, 32))
SINGLE = tuple((i, i) for i in range(1, 33))


def split(fields, groups=GROUPS):
    rows = []
    for e, b in fields:
        e, b = np.asarray(e, float), np.asarray(b, float)
        if e.shape != (49,) or b.shape != (49,) or not np.isfinite([e, b]).all():
            raise ValueError("invalid signed spectrum")
        E = e.sum()
        eg, bg = np.array([(e[i:j+1].sum(), b[i:j+1].sum()) for i,j in groups]).T
        if E <= 0 or min(eg) <= 0:
            return None
        w, r = eg/E, -bg/eg
        rows.append((w, r, -b.sum()/E, -(b[0]+b[33:].sum())/E))
    (w, r, H, h), (v, s, W, z) = rows
    inside = (v+w)/2*(s-r)
    share = (r+s)/2*(v-w)
    err = W-H-(inside.sum()+share.sum()+z-h)
    if abs(err) > 1e-12:
        raise ValueError("cancellation split failed to close")
    return dict(H=H, W=W, delta=W-H, within=inside.sum(), mix=share.sum(), remainder=z-h,
                closure=err, groups=groups, H_share=w.tolist(), W_share=v.tolist(),
                H_ratio=r.tolist(), W_ratio=s.tolist(), within_terms=inside.tolist(),
                mix_terms=share.tolist())


def verdict(rows):
    if any(row is None for row in rows):
        return "INCONCLUSIVE"
    return "HIT" if all(row["within"] > abs(row["mix"]) for row in rows) else "MISS"


def analyse(score):
    out = {}
    for key in ("primary", "secondary"):
        c = score[key]
        if not c.get("diagnostics"):
            out[key] = dict(grouped=None, modes=None)
            continue
        fields = []
        for lab in ("H","W"):
            bands = c["diagnostics"][lab]["bands_mean"]
            fields.append((bands["qe_E_my"], bands["qe_B_my"]))
            for col, arr in zip(("electric", "magnetic"), fields[-1]):
                x = c["comparison"]["qe"][col][lab]
                if abs(sum(arr)-x) > 1e-12+1e-5*sum(map(abs,arr)):
                    raise ValueError("flux sum mismatch")
        out[key] = dict(grouped=split(fields), modes=split(fields, SINGLE))
    out["verdict"] = (verdict([item["grouped"] for item in out.values()])
                      if score["seed"] == 2 else "EXPLORATORY")
    return out


if __name__ == "__main__":
    from t194_score import agree
    from t198_score import score
    p = argparse.ArgumentParser()
    p.add_argument("--seed", type=int, choices=(1,2), required=True)
    seed = p.parse_args().seed
    root = Path(__file__).resolve().parents[1]
    src = (root/"findings"/f"t198_seed{seed}.json").read_bytes()
    data = json.loads(src)
    agree(score(root, seed), data)
    out = dict(test="T-201", seed=seed, input_sha256=hashlib.sha256(src).hexdigest(), **analyse(data))
    dest = root/"findings"/f"t201_seed{seed}.json"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    tmp.replace(dest)
    print(out["verdict"])
    for key in ("primary", "secondary"):
        for kind, row in out[key].items():
            print(key, kind, None if row is None else [row[k] for k in ("H","W","within","mix","remainder")])
