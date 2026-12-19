"""T-242 preflight. Linear roots in the two targeted modes, same convention as T-216."""
import json
from pathlib import Path
import t216_lattice as lattice

ROOT = Path(__file__).resolve().parents[1]
LX = 3.191060780883806
LY = LX * 180 / 96


def screen():
    ref = json.loads((ROOT/"findings/t216_lattice.json").read_bytes())
    results = {}
    for arm, profile, mode in (("W", "mixed20", 5), ("H", "flat25", 4)):
        p = lattice.PROFILES[profile]
        goal = ref["peaks"][profile]["strip"]["gamma"]
        if list(p) != ref["profiles_d_ee_ei"][profile] or goal <= 0:
            raise ValueError("T-216 mismatch")
        r = lattice.sample(*p, LY, mode)
        rate = lattice.best([r])["gamma"]
        results[arm] = dict(root=r, gamma=rate, reference=goal, fraction=rate/goal,
                            passed=rate >= .8*goal)
    return dict(test="T-242", ly=LY, arms=results, passed=all(a["passed"] for a in results.values()))


if __name__ == "__main__":
    result = screen()
    dst = ROOT/"findings/t242_modes.json"
    tmp = dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(dst)
    for name, a in result["arms"].items():
        print(name, a["gamma"], a["fraction"], a["passed"])
