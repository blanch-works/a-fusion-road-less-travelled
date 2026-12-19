"""T-238 read-only check of means, controls and the locked peak. Run from project root."""
import json
import math
import hashlib
from pathlib import Path

import numpy as np


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def one(label, test, rows, scored):
    root = Path(f"logs/t{test}/seed2")
    run = read(root/"run.json")
    assert run["complete"] and run["seed"] == 2 and run["n_samples"] == rows
    assert run["config"]["d"] == .20 and run["ion_ppc"] == run["electron_ppc"] == 512
    assert [run["config"]["eta_i"],run["config"]["eta_e"]] == dict(W=[0,.5],J=[.5,0],split=[.25,.25])[label]
    for name in ("series","diagnostics"):
        digest = sha(root/(name+".npz"))
        assert digest == run[name+"_sha256"] == (scored if label=="split" else parent["runs"][label])[name+"_sha256"]
    with np.load(root/"series.npz") as a, np.load(root/"diagnostics.npz") as b:
        for z in (a,b):
            np.testing.assert_array_equal(z["step"],np.arange(rows)*87)
        t = a["t"]
        np.testing.assert_allclose(t,np.arange(rows)*87*.2/math.sqrt(3670.48),rtol=2e-13)
        peak = int(a["W"].argmax())
        if label=="split":
            assert peak == scored["full_record_peak"]["index_peak"]
            peak = 1378
        grew = peak > 0 and a["W"][peak] >= math.exp(6)*min(a["W"][:peak])
        covered = t[peak]+130 <= t[-1]+1e-10
        print(label,peak,grew,covered)
        record = scored["primary"]["development"][label]
        assert (peak,grew,covered)==(record["index_peak"],record["grew"],record["covered"])
        for which in ("primary","fixed"):
            if which == "primary" and not covered:
                continue
            ix = [j for j in range(rows) if t[peak]+30<=t[j]<=t[peak]+130]
            ix = ix[:len(ix)//8*8] if which == "primary" else list(range(488,768))
            arm = scored[which]["arms"][label]
            def avg(z):
                return math.fsum(z[ix])/len(ix)
            qe,ge = avg(a["qe"]),avg(a["ge"])
            for key,value in (("S_particle",qe+avg(b["particle"])),("S_anchor",qe+avg(b["anchor"]))):
                np.testing.assert_allclose(value,arm["energy"][key],rtol=1e-10,atol=1e-16)
            for key,total in (("qe",qe),("ge",ge),("qe_minus_ge",qe-ge),("qi",avg(a["qi"])),
                              ("D",(avg(a["gi"])+ge)/.4)):
                np.testing.assert_allclose(total,arm["means"][key]["total"],rtol=1e-10,atol=1e-16)
            print(which,qe+avg(b["particle"]),qe+avg(b["anchor"]),qe,ge)
            if which=="primary":
                value_s = qe+avg(b["particle"])
        return value_s if covered and grew else None


parent = read(Path("findings/t229_seed2.json"))
score = read(Path("findings/t238_seed2.json"))
assert score["test"] == "T-238" and score["fixed"] == parent["fixed"]
base, ext = [Path(f"logs/t{i}/seed2") for i in (229,238)]
assert sha(ext/"run.json") == score["run_sha256"]
assert sha(base/"terminal.npz") == score["sources"]["parent/terminal.npz"]
for name in ("series.npz","diagnostics.npz"):
    with np.load(base/name) as old, np.load(ext/name) as new:
        assert set(old.files)==set(new.files)
        for k in old.files:
            z = new[k] if k=="ky" else new[k][:1501]
            np.testing.assert_array_equal(old[k],z,strict=True)
        if "W" in old.files:
            assert np.argmax(old["W"]) == 1378
            moved = max(new["W"][1501:]) > max(old["W"])
w = one("W",198,1001,score)
j = one("J",214,2001,score)
s = one("split",238,1861,score)
fc = score["primary"]["forecasts"]
ok = not moved and w is not None and w > 0 and s is not None
assert ok == fc["gate"]["passed"]
for name, hit in (("lt_050",ok and s/w<.5),("gt_005",ok and s/w>.05)):
    result = fc["S_split_over_S_W_"+name]
    assert result["verdict"] == ("INCONCLUSIVE" if not ok else "HIT" if hit else "MISS")
    if ok:
        np.testing.assert_allclose(s/w,result["ratio"],rtol=1e-10)
    else:
        assert result["ratio"] is None
print("Locked split/W",s/w if ok else None,"peak moved",moved,"PASS")
