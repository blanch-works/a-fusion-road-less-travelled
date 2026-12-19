"""T-148: flux-matched thickness of the worked-example layer under printed saturation laws.

Laws of the form D = C d^2 (T/T_0)/u m^2/s (fluxmatch rule "empirical"), with C the printed
coefficient in rho_i^2 Omega_i units times rho_i0^2 Omega_i0:
  0.0198  Drake, Guzdar, Hassam & Huba 1984, Eq. 48 (mode coupling, deuterium)
  0.144   Steinhauer & Santarius 2010, chi_n = 2.3 D_B (rho_i/L_n)^2, rho_i = sqrt(T/m)/Omega
  0.29    the same with rho_i = sqrt(2T/m)/Omega
  C = 600 m^2/s is repeated as the check against T-141.
Run through scripts/launch.py (AGENTS.md Rule W); a few seconds on one core.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from opentrap import fluxmatch as fm  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "findings" / "t148_printed_laws.json"
N_S = (1e-4, 1e-2, 1e-1)
UNIT = fm.OMRHO2                      # rho_i0^2 Omega_i0, m^2/s
LAWS = (
    ("T-141 check, C 600", 600.0),
    ("Drake et al. 1984 mode coupling, 0.0198", 0.0198 * UNIT),
    ("Steinhauer & Santarius 2010, 0.144", 0.144 * UNIT),
    ("Steinhauer & Santarius 2010, 0.29", 0.29 * UNIT),
)


def main() -> None:
    rows = []
    for label, C in LAWS:
        case = fm.ShellCase(None, fm.Rule("empirical", C=C), eta=0.0, side="n", a_m=1.0)
        x = [fm.thickness(case, n_s) / fm.RHO_I0 for n_s in N_S]
        rows.append({"law": label, "C_m2_s": round(C, 1), "thickness_rho_i0": [round(v, 1) for v in x]})
        print(f"{label:45s} C {C:8.1f}  " + " / ".join(f"{v:6.1f}" for v in x), flush=True)
    OUT.write_text(json.dumps({"test": "T-148", "date": "2026-12-10", "unit_m2_s": UNIT, "n_s": list(N_S),
                               "floor": "flat 0.005 m^2/s", "eta": 0.0, "a_m": 1.0, "rows": rows}, indent=1),
                   encoding="utf-8")


if __name__ == "__main__":
    main()
