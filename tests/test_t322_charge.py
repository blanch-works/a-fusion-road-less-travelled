"""T-322 host checks: the ceiling formula, the knot basis and monotone class, the stream manifest, the kappa
integrals against the sealed face quadratures, and the charge bookkeeping on a manufactured neutral profile."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t322_charge as C  # noqa: E402
import t304_host as H  # noqa: E402


def test_ceiling_is_the_maximum_over_d():
    d = np.linspace(0, 6, 600001)
    for beta in (.1, .256, .355, .6, .9):
        brute = np.max(np.exp(-d)-np.sqrt(1-beta)*np.exp(-d/(1-beta)))
        assert abs(float(C.ceil_beta(beta))-brute) < 1e-9
    assert abs(float(C.ceil_beta(.355))-.2384) < 5e-4
    assert float(C.ceil_beta(1.)) == 1.


def test_knots_anchors_and_monotone_class():
    M = C.mesh(1)
    g = M.g
    for f in (0, g.b_face, g.p_face, g.nf-1, g.p_face-1, g.p_face+1):
        assert np.all(M.P[f] == 0)
    for m in range(C.NK):
        f = C.middle_face(g, m)
        e = np.zeros(C.NK)
        e[m] = 1.
        assert abs((M.P@e)[f]-1) < 1e-12
    assert C.admissible(M, np.zeros(C.NK))["ok"]
    xf, _ = C.flat_start(M)
    assert C.admissible(M, xf)["ok"]
    bad = np.zeros(C.NK)
    bad[9] = 40.          # a 40 kV bump on the inner flank breaks the monotone class
    assert not C.admissible(M, bad)["ok_lp"]


def test_regions_match_sealed_volumes():
    M = C.mesh(1)
    vols, vb = H.volumes(M.g)
    assert np.max(np.abs(M.V[:32]/vb-1)) < 1e-12
    for w in C.WIN:
        assert abs(M.V[C.RI(w)]/vols[w]-1) < 1e-12
    assert np.max(np.abs(M.V[32:96:2]+M.V[33:96:2]-M.V[:32])) < 1e-9


def test_streams_disjoint_from_other_tests():
    blocks = C.manifest()
    flat = [g for v in blocks.values() for g in v]
    assert len(flat) == len(set(flat))
    words = [C.stream(p, g) for p in range(3) for g in flat]
    assert min(words) >= 3_220_000 and max(words) < 3_230_000
    with pytest.raises(ValueError):
        C.stream(0, 1000)


def test_kappa_integrals_against_sealed_quadratures():
    M = C.mesh(1)
    g = M.g
    pp = C.populations(M, M.phi0, 2048)
    sp = C.sealed_populations(M, M.phi0)
    for k in ("fp", "ne", "nw"):
        assert np.max(np.abs(pp[k]-sp[k])) < 1e-4, k


def test_manufactured_profile_is_neutral():
    M = C.mesh(1)
    x = C.project(M, 3.*np.cos(np.arange(C.NK)))
    ev = C.evaluate(M, C.phi_of(M, x), np.ones(len(M.names)))
    Qc = ev["Qc"]
    R = np.zeros(len(M.names))
    half = np.maximum(Qc[32:96], 0)
    R[32:96] = half
    R[:32] = half[0::2]+half[1::2]
    for w in C.WIN:
        R[C.RI(w)] = max(Qc[C.RI(w)], 0)
    e = C.evaluate(M, C.phi_of(M, x), R)
    pos = [32+s for s in range(64) if Qc[32+s] > 0]
    assert np.max(np.abs(e["rho"][pos])) < 1e-12
    assert abs(e["rho"][C.RI("p05")]) < 1e-12
    assert abs(e["Ip"]-C.E_N0*Qc[C.RI("p05")]/R[C.RI("p05")]) < 1e-9
