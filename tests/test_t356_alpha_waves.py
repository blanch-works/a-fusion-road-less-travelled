"""T-356 alpha cyclotron waves: gates and building blocks (fast)."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t356_alpha_waves as T  # noqa: E402


def test_hand_numbers():
    h = T.hand_numbers()
    assert abs(h["OmA_over_OmD"]-1.0064) < 2e-4
    assert abs(h["twoOmA_over_3OmT"]-1) < 5e-3
    assert abs(h["kpar_bridge_per_n"]-.54) < .01
    assert abs(h["B3_wave_frac"]-.62) < .01 and abs(h["B3_exit_MeV"]-1.33) < .01
    assert abs(h["D2_isotropic_exit_ge_04"]-.684) < .002


def test_distributions_normalised_with_loss_cone():
    for kind in ("shell", "slowing", "slowing_iso"):
        g = T.grid_dist("B3D2_Te30", kind)
        assert abs(g.norm()-1) < 1e-10
        V = np.sqrt(g.v_perp[:, None]**2+g.v_par[None, :]**2)
        s2 = np.divide(g.v_perp[:, None]**2, V**2, out=np.zeros_like(V), where=V > 0)
        inside = (s2 < 1/8.33-.1) & (V > .2*T.scales("B3D2_Te30")["vb"])
        ratio = g.f[inside].max()/g.f.max()
        assert (ratio < 1e-2) if kind != "slowing_iso" else (ratio > .1)


def test_gates():
    assert T.qin_fisch_gate()["ok"]
    assert T.cold_limit_gate()["ok"]


def test_maxwellian_root_damped_and_dedupe():
    sc = T.scales("B3D2_Te30")
    em = T.build("B3D2_Te30", .01, "maxwell_Ti")
    rows = []
    for d, gi in T.SEEDS[:4]:
        r = em.solve_root(complex(1+d, gi)*sc["OmA"], 1./sc["rhoD"], sc["kb1"], max_iter=45)
        if T.accept(r, 1, sc["OmA"]):
            rows.append(T.root_row(em, r, sc["OmA"], 1))
    assert rows and all(r["g"] <= T.GROW_TOL for r in rows)
    assert len(T.dedupe(rows+rows, sc["OmA"])) == len(T.dedupe(rows, sc["OmA"]))


def test_exit_energy_reading():
    sc = T.scales("B3D2_Te30")
    R = T.HOSTS["B3D2_Te30"]["R"]
    v = 5e6
    w = 2+v*sc["kb1"]/sc["OmA"]
    E = R/(R-1)*.5*T.M_ALPHA*((w-2)*sc["OmA"]/sc["kb1"])**2/T.E/1e6
    assert abs(E-R/(R-1)*.5*T.M_ALPHA*v*v/T.E/1e6) < 1e-9
    assert math.isclose(T.critical_energy_eV(30.)/1e3, 14.8*30*4.0015*(.5/2.0136+.5/3.0155)**(2/3))
