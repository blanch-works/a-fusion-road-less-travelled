"""T-139, Council 13 check: peak growth of the unmagnetised-ion model (a) over the drifts and local betas of
the magnetised map, at the density ratio the layer really has, sigma = beta m_e c^2 / (2 (T_e + T_i))
(2.151 beta for T_i 60 keV, T_e 58.8 keV).  Deuterium, T_e = T_i.  Takes a few minutes on one core.

Run:  .venv/Scripts/pythonw.exe scripts/t139_model_a_map.py > logs/t139_model_a_map.log 2>&1
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from opentrap import disp_lhd as L  # noqa: E402

SIGMA_PER_BETA = 511.0 / (2.0 * (60.0 + 58.8))
DRIFTS = (0.032, 0.05, 0.08, 0.101, 0.13, 0.17, 0.22, 0.30, 0.40, 0.60)
BETAS = (0.1, 0.3, 0.5, 1.0, 2.0, 4.0)
B_GRID = np.geomspace(0.03, 6.0, 90)


def main():
    from opentrap.runctl import lower_priority
    lower_priority("idle")
    rows = []
    for beta in BETAS:
        for d in DRIFTS:
            p = L.LayerParams(drift=d, tau=1.0, beta_i=beta / 2.0, sigma=SIGMA_PER_BETA * beta)
            om = p.omega_ci
            best = None
            for b in B_GRID:
                w, _, _ = L.fastest_root(p, float(b))
                if w is not None and w.imag > 0 and (best is None or w.imag / om > best[0]):
                    best = (w.imag / om, float(b), w.real / om)
            rows.append({"beta": beta, "drift": d, "sigma": SIGMA_PER_BETA * beta,
                         "gamma_over_Om": None if best is None else best[0],
                         "b_at_peak": None if best is None else best[1],
                         "k_rho_i_at_peak": None if best is None else p.k_rho_i(best[1]),
                         "wr_over_Om": None if best is None else best[2]})
            print(rows[-1], flush=True)
    out = {"what": "disp_lhd model (a) (unmagnetised ions): peak growth over k, sigma = 2.151 beta, deuterium, tau 1",
           "b_grid": "geomspace(0.03, 6, 90)", "rows": rows}
    (ROOT / "findings" / "t139_model_a_map_local_sigma.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
