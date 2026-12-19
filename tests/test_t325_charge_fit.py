"""T-325 checks on the CPU: exact flight-time fractions against the sealed face oracle, the T-308 / T-304 reproduction
and template, the electron variations at their null settings, the flank remap, a positive synthetic mixture through
the LP, and the interval certificate on a valid and an invalid dual vector."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
pytest.importorskip("warp")
import t325_charge_fit as T  # noqa: E402
import t304_host as H  # noqa: E402
import t322_charge as C2  # noqa: E402


@pytest.fixture(scope="module")
def M():
    return C2.mesh(1)


def test_columns_match_face_oracle(M):
    # the oracle evaluates F at its interpolated turn point; the square root of that rounding residue enters its
    # flight (about 1e-8 relative); turns exactly on a face (tags 1, 2) carry sqrt(ulp) either way
    rows = list(range(32))+[T.IB05, T.IP05]
    for var, ph in (("base", T.drawn_phi(M)), ("outer0", T.outer0_phi(M))):
        g = H.geometry(var, 1)
        win = {n: w for n, w in H.windows_of(g).items() if n in ("b05", "p05")}
        tt, ll, tag = T.family(M, ph, 6, 9)
        sel = np.linspace(0, len(tt)-1, 40).astype(int)
        sel = [i for i in sel if tt[i] > 0]
        A, _ = T.columns(M, ph, tt[sel], ll[sel], rows)
        for j, i in enumerate(sel):
            y = 1/tt[i]
            o = H.orbit_times(g, y, ll[i]*y, win)
            ref = np.concatenate([o["bins"]/o["D"], [o["windows"]["b05"]/o["D"], o["windows"]["p05"]/o["D"]]])
            assert np.max(np.abs(A[:, j]-ref)) < (1e-6 if tag[i] in (1, 2) else 1e-7), (var, i, tag[i])
        assert np.allclose(A[:32].sum(0), 1, atol=1e-12)


def test_reproduction(M):
    r = T.reproduction(M)
    assert r["n_req_z_vs_t308"]["base"] < 1e-12 and r["n_req_z_vs_t308"]["outer0"] < 1e-12
    assert abs(r["station_vs_t304"]["b"]) < 1e-12 and abs(r["station_vs_t304"]["p"]) < 1e-12
    tm = r["template"]
    assert tm["max_dev_bins"] < 1e-5 and tm["max_dev_windows"] < 1e-5
    assert abs(tm["f_b05"]-tm["stored_b05"]) < 1e-5 and abs(tm["f_p05"]-tm["stored_p05"]) < 1e-5
    assert tm["V_vs_host"] < 1e-9
    assert abs(tm["density_p05"]/.3337-1) < .002 and abs(tm["density_b05"]/.02636-1) < .002


def test_electron_variations_null(M):
    ph = T.drawn_phi(M)
    pop = C2.populations(M, ph)
    assert np.max(np.abs(T.ne_connected(M, ph, 0.)-pop["ne"])) < 1e-14
    assert np.max(np.abs(T.nw_variant(M, ph, "drawn")-pop["nw"])) < 1e-14
    ns = T.ne_connected(M, ph, 2.)
    assert np.all(ns <= pop["ne"]+1e-15) and ns[0] < pop["ne"][0]
    # T-only cut against its closed forms (d >= 0: exp(-d) - sqrt(1-beta) exp(-d/(1-beta)); d < 0: erfcx form)
    nt = T.ne_connected(M, ph, prefix="T")
    beta = np.asarray(M.g.r, float)/5.
    d = -ph/T.TE
    ok = beta < 1-1e-9
    from scipy.special import erfcx
    pos = np.exp(-d)-np.sqrt(1-beta)*np.exp(-d/np.where(ok, 1-beta, 1.))
    neg = erfcx(np.sqrt(np.maximum(-d, 0)))-np.sqrt(1-beta)*erfcx(np.sqrt(np.maximum(-d, 0)/np.where(ok, 1-beta, 1.)))
    ref = np.where(d >= 0, pos, neg)
    assert np.max(np.abs(nt[ok]-ref[ok])) < 2e-4
    assert np.all(nt >= pop["ne"]-1e-12)
    un = T.nw_variant(M, ph, "uncut")
    assert np.all(un >= pop["nw"]-1e-12)
    tr = T.trapped_reservoir(M, ph)
    assert np.all(tr >= 0) and np.all(tr[M.g.b_face+1:] == 0)


def test_flank_remap(M):
    ph = T.drawn_phi(M)
    assert np.max(np.abs(T.flank_phi(M, ph, 0.)-ph)) < 1e-9
    b, p = M.g.b_face, M.g.p_face
    for a in (-.6, .6):
        f = T.flank_phi(M, ph, a)
        assert np.all(np.diff(f[b:p+1]) >= 0) and np.array_equal(f[:b+1], ph[:b+1]) and np.array_equal(f[p:], ph[p:])


def test_synthetic_mixture_and_sign_test(M):
    ph = T.drawn_phi(M)
    rows = T.regions_of(32)
    pop = C2.populations(M, ph)
    Q, V, delta = T.charge(M, ph, pop, rows)
    tt, ll, _ = T.family(M, ph, 16, 32)
    A, _ = T.columns(M, ph, tt, ll, rows)
    rng = np.random.default_rng(325)
    x = np.zeros(A.shape[1])
    pick = rng.choice(A.shape[1], 12, replace=False)
    x[pick] = rng.uniform(.5, 5., 12)
    s = T.solve(A, A@x, V*delta)
    assert s["t"] < 1e-7
    s = T.solve(A, Q, V*delta)
    c = s["c"]
    assert abs(-(c@Q)-s["t"]) < 1e-6*max(1, s["t"]) and abs(s["ysum"]-1) < 1e-6
    assert np.min(c@A) > -1e-8
    tol = V*delta
    worst = int(np.argmin(Q/tol))
    if Q[worst] < -tol[worst]:
        assert s["t"] >= -Q[worst]/tol[worst]-1e-9


def test_certificate_verifier(M):
    ph = T.drawn_phi(M)
    rows = T.regions_of(32)
    good = np.zeros(len(rows))
    good[:32] = 1.
    r = T.verify(M, ph, good, rows, 60.)
    assert r["status"].startswith("proved"), r
    bad = np.zeros(len(rows))
    bad[20] = -1.
    bad[:20] = .01
    r = T.verify(M, ph, bad, rows, 60.)
    assert r["status"].startswith("counterexample"), r
