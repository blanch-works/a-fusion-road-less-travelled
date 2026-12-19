"""T-321: force-free neutral advection, the free-surface centrifugal mode, zero-flow trial quotients, energy budget,
profile metrics against the note's numbers."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t321_shear_spectrum as S  # noqa: E402


def test_control_neutral_advection():
    Om = 1e5
    pc = S.Profile("control", amp=Om)
    for m in (1, 3, 17):
        lam = S.spectrum(pc, m, 64, "wall")*S.OM_REF
        assert np.abs(lam.real).max() < 1e-6*m*Om
        assert np.abs(-lam.imag-m*Om).max() < 1e-8*m*Om


def test_free_surface_centrifugal_mode():
    Om = 1e5
    pf = S.Profile("control_free", amp=Om)
    for m in (2, 5):
        g = S.spectrum(pf, m, 128, "free").real.max()*S.OM_REF
        assert abs(g-Om*math.sqrt(m-1)) < .03*Om*math.sqrt(m-1), (m, g)


def test_zero_flow_quotients():
    p0 = S.Profile("none", eps=0.)
    mc = S.machine()
    g1 = math.sqrt(2*mc["C"]*mc["p_pk"]/(mc["rho_pk"]*mc["I"]))
    assert abs(S.quotient(p0, 1, lambda x: x)/g1-1) < 1e-4
    assert abs(g1-69321.42) < 1.
    q = S.quotient(p0, 4000, lambda x: x*np.exp(-(x-.5)**2/(2*.003**2)), N=40000)
    assert abs(q/35797.43-1) < .01


def test_zero_flow_m1_eigenvalue_and_budget():
    pa = S.Profile("none")
    lam = S.spectrum(pa, 1, 64, "free")
    top = lam[np.argmax(lam.real)]
    assert top.real*S.OM_REF > .9*69321.
    v = S.eigvec(pa, 1, 64, "free", top)
    b = S.budget(pa, 1, 64, "free", top, v)
    assert b["mechanism"] == "flute" and abs(b["closure"]) < .1, b


def test_metrics_base_profile():
    m = S.metrics(S.Profile("counter", 1.))
    assert abs(m["peak_to_trough_kV"]-105.2) < .5
    assert abs(m["edge_field_kV_m"]-420.) < 2 and abs(m["edge_speed_km_s"]-140.) < 1
    assert abs(m["viscous_MW_per_nuM"]-12.8) < .1 and abs(m["rf_pair_MW_per_nuM"]-26.2) < .5
    assert abs(m["stored_flow_MJ"]-.398) < .01
    assert abs(m["net_angular_momentum_kg_m2_s"]) < 1e-6*m["peak_viscous_torque_Nm_per_nuM"]
    q = S.metrics(S.Profile("quartic", 450e3))
    assert abs(q["peak_to_trough_kV"]-450*S.A/2) < 1
