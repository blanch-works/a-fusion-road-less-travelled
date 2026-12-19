"""Recalculate T-399 from stored per-birth data. CPU, via scripts/launch.py."""
from hashlib import sha256
import json
import math
from pathlib import Path
import numpy as np


def sha(p):
    return sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    return json.loads(Path(p).read_bytes())


def stats(x):
    n = len(x)
    mu = x.sum()/n
    se = np.sqrt(np.sum((x-mu)**2)/(n*(n-1)))
    return np.array([mu, se, mu-3.21*se])


def cuts(x, group):
    """Remove highest or lowest energy wall hits and recalculate the SE."""
    indices = np.where(group & (x > 0))[0]
    ix = indices[np.argsort(x[indices])]
    for order in (ix[::-1], ix):
        xx = x.copy()
        for j, i in enumerate(order, 1):
            xx[i] = 0
            st = stats(xx)
            if st[2] <= 10:
                print("  first failure", j, "points removed", (x-xx).mean(), "new stats", st)
                break


np.set_printoptions(precision=9, suppress=True)
base = Path("logs/t399")
doc = read(base/"result.json")
key = doc["identity"]
manifest = base/"manifests"/(key+".json")
assert sha(manifest) == key
assert sha(base/"result.json") == sha("findings/t399_capped_trace.json") == sha(base/"stage3.json")
assert sha(base/"result.json") == read(base/"verdict.json")["result_sha256"]
assert read(base/"stage1.json")["stage1"] == doc["stage1"]
assert read(base/"stage2.json")["production"] == doc["production"]
pins = {**read("findings/t395_direct_slowing.json")["sources"], **read(manifest)["sources"]}
print("Source count excluding evolving note", len(pins)-1,
      "mismatches", [p for p in pins if not p.startswith("notes/") and sha(p) != pins[p]])
archive = np.load("logs/t347/births/bc15_b0_n65536.npz")
pocket = archive["lam"] > 1/archive["H"]
print("Archive well count, fraction", pocket.sum(), pocket.mean())
v0 = math.sqrt(2*3520000*1.602176634e-19/(4.001506*1.66053906660e-27))
print("v0", v0, "20 tail sum", 10*math.erfc(3.21/math.sqrt(2)))
N = 8192
for pair, start, ms in [(("pair_coarse", "pair_fine"), N, 35), (("production", "confirmation"), 2*N, 38)]:
    sl = slice(start, start+N)
    well = pocket[sl]
    data = []
    for k, name in enumerate(pair):
        path = base/(name+".npz")
        assert sha(path) == (doc["stage1"]["states"][name] if ms == 35 else doc[name]["state_sha256"])
        with np.load(path) as a:
            s = a["st"]
            j = a["step"]
            depth = int(a["done"])
            cold = a["below"]
            hit = a["status"] == 1
            rows = json.loads(a["rows"].tobytes())
            assert str(a["identity"]) == key+"-"+name and np.isin(a["status"], [0, 1]).all()
        assert s.shape == (N, 14) and np.isfinite(s).all() and (s[:, 6] > 0).all()
        assert np.all(j[~hit] == depth) and np.all((0 < j) & (j <= depth))
        assert depth == math.ceil(.001*ms*v0/.1)*2**k
        dt = .1/v0/2**k
        t, e = s[:, 5], s[:, 6]
        assert np.all((j-1)*dt-1e-11 <= t) and np.all(t <= j*dt+1e-11)
        assert np.all(hit == (s[:, 13] >= 1))
        x = 100*hit*e/3520
        h = x*(e >= 1000)
        live = (100/3520)*(~hit)*e
        charge = (100/3520)*(~hit)*np.maximum(3520, e)
        res = 3520-e-s[:, 7:10].sum(axis=1)+s[:, 10]
        drift = s[:, 11]
        assert np.all(abs(drift) <= s[:, 12])
        data.append((hit, h, res, t))
        print("\n", name, "depth", depth, "hot hits", np.count_nonzero(h), "below", cold.sum(),
              "energies min-all/min-hit/max-hit", e.min(), e[hit].min(), e[hit].max())
        print("W_hot, SE, lower", stats(h), "live, charge", stats(live)[:2], stats(charge)[:2])
        print("residual mean SE z, rms, bias, drift, peak", stats(res)[:2], res.mean()/stats(res)[1],
              res.std(ddof=1), s[:, 10].mean(), drift.mean(), s[:, 12].max())
        print("residual contribution keV: live/well hit/other hit", *(np.mean(res*mask) for mask in
              (~hit, hit & well, hit & ~well)))
        print("effect on W_hot of replacing E by E0-Q+bias; removing net orbit drift",
              np.mean(res*hit)*100/3520, -np.mean(drift*hit)*100/3520)
        for label, mask in [("well", well), ("other", ~well)]:
            cut = hit & mask
            print(label, "births hits points", mask.sum(), cut.sum(), stats(h*mask)[:2],
                  "above birth", (cut & (e > 3520)).sum(),
                  "hit time ms quartiles + ends", np.percentile(t[cut]*1000, [0, 25, 50, 75, 100]),
                  "by 0.2, 1, 19 and nominal ms", [(cut & (t*1000 <= q)).sum() for q in (.2, 1, 19, ms)])
        print("clip shift and lower", np.minimum(100-h, 0).mean(), stats(h.clip(max=100))[-1])
        if ms == 38:
            assert rows == (doc[name]["looks"] if k == 0 else [doc[name]["row"]])
            for r in rows:
                for col, vals in [("W", x), ("W_hot", h)]:
                    obs = vals*(j <= r["depth"])
                    np.testing.assert_allclose(stats(obs), [r[col], r["se_"+col], r["lower_hot"]], atol=1e-12, rtol=0)
                print("look", r["look"], "hot from terminal records", stats(obs))
            for col, vals in [("L", live), ("C", charge)]:
                np.testing.assert_allclose(stats(vals)[:2], [r[col], r["se_"+col]], atol=1e-12, rtol=0)
            for label, mask in [("other", ~well), ("well", well)]:
                print(label, "deletions by descending/ascending energy")
                cuts(h, mask)
                # Scale just this subtotal, keeping all labels.
                lo, hi = 0., 1.
                for _ in range(45):
                    mid = (lo+hi)/2
                    if stats(h*np.where(mask, mid, 1))[-1] > 10:
                        hi = mid
                    else:
                        lo = mid
                print("  threshold scale, points", hi, hi*np.mean(h*mask))
            print("within-class mean reweighted to 8.29% well",
                  .0829*h[well].mean()+.9171*h[~well].mean())
    (a, x, r, ta), (b, y, u, tb) = data
    print("paired at", ms, "residual correlation and difference", np.corrcoef(r, u)[0, 1], stats(r-u)[:2])
    for label, mask in [("all", np.ones(N, bool)), ("well", well), ("other", ~well)]:
        both = mask & a & b
        print(label, "shared coarse-only fine-only", both.sum(), (mask & a & ~b).sum(), (mask & b & ~a).sum(),
              "coarse-fine +/-SE", stats(mask*(x-y))[:2], "shared-only means", np.mean(x*both), np.mean(y*both))
        if label == "all":
            print("hit diff", stats(100.*a-100.*b)[:2], "paired SE upper",
                  abs((x-y).mean())+2*stats(x-y)[1], "shared-only lower", stats(x*both)[2], stats(y*both)[2])
            if ms == 38:
                print("linear extrapolation, noise included", stats(2*y-x))
                print("19ms fine, retrospective", stats(y*(tb*1000 <= 19)))
