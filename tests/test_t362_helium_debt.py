"""T-362 helium debt: helium tensor, lifetime solves, ash cap, and the T-350 L2 extension."""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t362_helium_debt as H  # noqa: E402
import t350_plant_ledger as PL  # noqa: E402
import t278_map as t8  # noqa: E402


def test_helium_tensor_bounds_and_restore():
    u = np.linspace(.05, 5, 400)
    keep = H.tm.diffusion
    with H.helium():
        assert H.tm.diffusion is H.he_diffusion
        hp, hq = H.tm.diffusion(u)
    assert H.tm.diffusion is keep
    tp, tq = H.tm.diffusion(u, "T")
    assert np.all(hp/tp <= H.M_HE/H.tm.MASS["T"]+1e-12) and np.all(hq/tq <= 1+1e-12)
    assert abs(H.CLOCK_HE-.0287) < 3e-4


def test_fuel_path_is_t350_and_mean_exit_near_principal():
    for s in ("D", "T"):
        r = H.lifetimes(s, 20., 3.07, 2., t8.MESHES[0])
        assert abs(r["principal"]/PL.eig_lifetime(s, 20., 3.07, 2., t8.MESHES[0])[0]-1) < 1e-9
    he = H.lifetimes("He", 20., 3.07, 2., t8.MESHES[0])
    assert he["prompt_loss"] == 0. and abs(he["mean_exit"]/he["principal"]-1) < .05


def test_ash_cap_bracketing():
    m = PL.machine()
    assert abs(m["a"]-.008351) < 2e-6 and abs(H.P_H(m, 2.6783)-.732) < .002
    pts = [dict(x=x, mean_exit_s=8.*math.exp(2*(x-2)), mean_exit_s_mesh=[8.*math.exp(2*(x-2))]*2) for x in (1.5, 2., 2.5)]
    c = H.cap_x(m, pts)
    assert c["bracket"] == [2., 2.5] and abs(H.ash(m, c["x_max"], 8.*math.exp(2*(c["x_max"]-2)))-H.ASH) < 1e-6


def test_l2_surplus_and_regression():
    full = json.loads(H.T350_FULL.read_bytes())
    m = PL.machine()
    for r, (host, k) in H.ROWS.items():
        row = full["sweep"][host][k]
        base = PL.ledger(m, row["T_e"], row["x"], float(k), row["d"])
        assert max(abs(base[c]-row[c]) for c in ("P_ext", "F_i", "F_e2", "P_e2")) < 1e-6
        s = PL.surplus_as_fuel_loss(m, row["T_e"], row["x"], float(k), row["d"])
        assert abs(s["F_i_new"]) < .01 and s["current_closure"] < 1e-12 and s["y2_new"] < s["y2_old"]
