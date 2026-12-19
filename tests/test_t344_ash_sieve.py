"""Host tests for scripts/t344_ash_sieve.py (no GPU launches)."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t344_ash_sieve as s  # noqa: E402
import t309_resonance as t9  # noqa: E402
import t276_alpha as ta  # noqa: E402


def test_nu_helium_matches_quadrature_and_t293_scale():
    for e in s.HE_E:
        a, b = s.nu_helium(e), s.nu_helium(e, quad=True)
        assert abs(a/b-1) < 1e-6
    nus = [s.nu_helium(e) for e in s.HE_E]
    assert all(x > y for x, y in zip(nus, nus[1:]))             # falls with energy
    assert abs(s.nu_helium(1., 1e20)/s.nu_helium(1.)-2) < 1e-12  # linear in density
    # T-293 used 0.15 s^-1 for 3.5 MeV alphas at its design density 2.44e20 (electrons included)
    assert .8 < s.nu_helium(3.5, 2.44e20)/.15 < 1.2


def test_nu_helium_fast_limit():
    # far above the ion thermal speeds erf - G -> 1 for ions, so nu ~ (n_D + n_T)/n0 / (u^3 tau*) plus electrons
    u = math.sqrt(3500/30)
    ions = 1/(u**3*ta.tau_star())
    assert 1. < s.nu_helium(3.5)/ions < 1.2


def test_potential_normalisation():
    a, E = .504, 1.4e5
    for shape in ("linear", "r4"):
        assert abs(t9.er_host(shape, a, s.ea_kernel(shape, E), a)/E-1) < 1e-12
        for x in (.2, .5, .9):
            assert abs(t9.er_host(shape, x*a, s.ea_kernel(shape, E), a)/s.er_edge_norm(shape, x*a, E, a)-1) < 1e-12


def test_survival_series():
    S = s.survival([0., .01, .05, .2, 1.])
    assert abs(S[0]-1) < 2e-3
    assert np.all(np.diff(S) < 0)
    assert S[-1] < 1e-2
    # late times follow the first mode
    j1 = 2.404825557695773
    r = s.survival([.3, .4])
    assert abs(math.log(r[0]/r[1])/(.1*j1*j1)-1) < 1e-3


def test_convolution_limits_and_closure():
    E = list(s.HE_E)
    small = s.convolution(E, [1e-6]*len(E))
    assert small["remain_at_stop"] > .999 and small["left"] < 1e-3
    big = s.convolution(E, [1e4]*len(E))
    assert big["left"] > .999 and big["mean_exit_MeV"] > 3.
    mid = s.convolution(E, [1.]*len(E))
    assert abs(mid["left"]+mid["remain_at_stop"]-1) < 1e-12
    assert abs(mid["leave_above_band"]+mid["leave_in_band"]+mid["leave_below_band"]-mid["left"]) < 1e-12
    # constant D: tau = D x time; the slowing time matches the t276 closed form
    st = ta.stix()
    t_closed = st["time"](3500., 100.)
    assert abs(mid["time_to_stop_s"]/t_closed-1) < 1e-4
    assert abs(mid["tau_to_stop_m2"]/mid["time_to_stop_s"]-1) < 1e-9
    assert abs(sum(b["time_s"] for b in mid["bands"])/mid["time_to_stop_s"]-1) < 1e-9


def test_convolution_band_selectivity():
    # D large only inside the band (0.15-0.45 MeV; the log-log interpolation spreads it up to the next grid
    # energy, here 0.6): helium leaves in the band
    E = list(s.HE_E)
    D = [1e-4 if not (.15 <= e <= .45) else 50. for e in E]
    c = s.convolution(E, D)
    assert c["leave_in_band"] > .9
    assert c["mean_exit_MeV"] < .6


def test_sizes_and_streams():
    assert sum(s.alloc(s.HE_SCALE).values()) == 512
    assert sum(s.alloc(s.FUEL_SCALE).values()) == 1024
    b = s.stream_blocks()
    assert b["helium"] == [2938000, 2938090]
    assert b["fuel"][0] >= 2938100 and b["fuel"][1] <= 2938159
    assert b["gate"] == 2938800
    assert b["numpy"] == [2938900, 2938999]
    used = [(2930000, 2930699), (2932000, 2933999), (2934000, 2934099), (2935000, 2935999), (2936000, 2936099),
            (2937000, 2937099), (2939000, 2939002)]
    for lo, hi in (b["helium"], b["fuel"], (b["gate"], b["gate"]+10), b["numpy"]):
        assert all(hi < u0 or lo > u1 for u0, u1 in used)


def test_helium_species():
    sp = s.helium(.3)
    a35 = s.helium(3.5)
    assert abs(sp["v"]/a35["v"]-math.sqrt(.3/3.5)) < 1e-12
    assert abs(sp["qm"]-a35["qm"]) == 0
    mass = 2*1.602176634e-19/sp["qm"]/1.66053906660e-27
    assert abs(mass-4.001506) < 1e-6


def _doc(he_band, fuel, fuel_e, shear=None):
    def he(val):
        return dict(energies={f"{e:g}": dict(E_MeV=e, D_5ms=val if .15 <= e <= .6 else 1e-3, inc_2_5ms=val,
                                             D_1ms=val) for e in s.HE_E})

    def fu(v, ve):
        return dict(windows={"0.02": dict(D=v, D_energy=ve), "0.005": dict(D=v, D_energy=ve)})
    units = {"He_lin140": he(he_band), "D_lin140": fu(fuel, fuel_e), "T_lin140": fu(fuel, fuel_e)}
    if shear:
        units.update({"He_sr4140": he(shear[0]), "D_sr4140": fu(shear[1], shear[1]), "T_sr4140": fu(shear[1], shear[1])})
    return dict(fields_V_m=[1.4e5], units=units, a_m=.504, best_field_V_m=1.4e5)


def test_score_logic():
    doc = _doc(20., .03, .05, shear=(15., .05))
    sc = s.score(doc)
    row = sc["selectivity"][0]
    assert abs(row["selectivity"]-20/.03) < 1e-9
    f = sc["fields"]["140"]
    assert f["pass_b"]
    assert f["pass_a"] == (f["convolution"]["leave_in_band"] >= .75 and f["convolution"]["mean_exit_over_birth"] <= .15)
    assert sc["shear"]["pass_c"]
    bad = s.score(_doc(20., .05, .05, shear=(5., .2)))
    assert not bad["fields"]["140"]["pass_b"] and not bad["shear"]["pass_c"]
