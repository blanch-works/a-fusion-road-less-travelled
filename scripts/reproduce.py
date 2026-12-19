"""Recompute the T-362 axial mean exit times from the frozen T-350 sweep.

Usage: python scripts/reproduce.py T-362 --from archived --out build/T-362
The two-mesh CPU calculation needs NumPy and SciPy. Relative tolerance 1e-6
applies to numerical replay of the archived values, not model accuracy.
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from time import monotonic

FINDINGS = Path(__file__).resolve().parents[1] / "findings"
LEDGER = "t350_plant_ledger_full.json"
REFERENCE = "t362_helium_debt.json"
SHA256 = "7c349cd05c73704ab08a6ab900a66b144e0cb9ed12e1b25edf3f4f1d441a1885"
RTOL = 1e-6


def reproduce(inputs, solve, rows, check):
    data = (inputs / LEDGER).read_bytes()
    if sha256(data).hexdigest() != SHA256:
        raise ValueError(f"SHA-256 mismatch for {LEDGER}")
    sweep = json.loads(data)["sweep"]
    archive = json.loads((inputs / REFERENCE).read_bytes())["rows"]
    results = {}
    for case in ("P", "S", "F"):
        host, knot = rows[case]
        x = sweep[host][knot]["x"]
        ref = archive[case]
        if (host, float(knot), x) != (ref["host"], ref["kappa"], ref["x"]):
            raise ValueError(f"archive row mismatch for {case}")
        expected = ref["mean_exit_s"]
        value = solve(host, x, check)["mean_exit_s"]
        results[case] = dict(host=host, kappa=float(knot), x=x, computed_s=value, archived_s=expected,
                             passed=math.isclose(value, expected, rel_tol=RTOL))
        print(f"{case}  {value:.9f} s  archived {expected:.9f} s", flush=True)
    return dict(recipe="T-362", ledger_sha256=SHA256, relative_tolerance=RTOL, rows=results,
                passed=all(r["passed"] for r in results.values()))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recipe", choices=["T-362"])
    parser.add_argument("--from", required=True, choices=["archived"])
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args(argv)

    import t362_helium_debt as helium
    from opentrap.runctl import PauseRequest

    pause = PauseRequest()

    def check():
        if pause.requested():
            raise InterruptedError("PAUSE requested")

    start = monotonic()
    target = args.out / "T-362.json"
    try:
        check()
        if target.exists():
            raise FileExistsError(f"choose a fresh output directory, {target} exists")
        report = reproduce(FINDINGS, helium.he_point, helium.ROWS, check)
        report["elapsed_seconds"] = monotonic() - start
        args.out.mkdir(parents=True, exist_ok=True)
        with target.open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    except InterruptedError as exc:
        print(exc, file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"T-362 failed: {exc}", file=sys.stderr)
        return 1
    print("PASS" if report["passed"] else "FAIL", target, f"{report['elapsed_seconds']:.2f} s")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
