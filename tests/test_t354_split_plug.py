"""T-354 checks on the CPU: the field mesh against T-322's own on the unchanged field, the closed-run bookkeeping, the
generalised ion columns against T-325's (and no extra closed run on the drawn field), the two field variants, the
electron columns' structure (fractions, classes, the convexity statement on the drawn T->b leg), a synthetic ion plus
electron mixture through the LP, and the council hand numbers."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
pytest.importorskip("warp")
import t354_split_plug as S  # noqa: E402
import t325_charge_fit as T5  # noqa: E402
import t322_charge as C2  # noqa: E402


@pytest.fixture(scope="module")
def M():
    return C2.mesh(1)


@pytest.fixture(scope="module")
def pcs(M):
    return T5.pieces(M, S.ROWS_ALL)


def test_field_mesh_identity(M):
    Mf = S.field_mesh(M, M.g.r)
    for k in ("Wf", "Vc", "V", "ceil", "Bmin", "Bmax"):
        assert np.allclose(getattr(Mf, k), getattr(M, k), rtol=1e-13, atol=1e-15), k


def test_closed_runs():
    P = np.array([[1, -1, 2, 3, -1, 1, -1, -1], [-1, 1, 1, -1, -1, -1, 1, -1], [-1]*8], float)
    ro, s, e = S.closed_runs(P)
    assert [tuple(int(v) for v in x) for x in zip(ro, s, e)] == [(0, 2, 3), (0, 5, 5), (1, 1, 2), (1, 6, 6)]


def test_ion_columns_match_t325(M, pcs):
    rows = list(range(32))+[T5.IB05, T5.IP05]
    for ph in (T5.drawn_phi(M), T5.outer0_phi(M)):
        tt, ll, _ = T5.family(M, ph, 8, 12)
        ion = S.ion_columns(M, ph, tt, ll, pcs, "b")
        assert ion["A"].shape[1] == len(tt)
        A, _ = T5.columns(M, ph, tt, ll, rows)
        assert np.max(np.abs(ion["A"][S.POS32]-A)) < 1e-12
        gt, gl = S.generic_grid(M, ph, 32, 64)
        rest = S.ion_columns(M, ph, gt, gl, pcs, "rest")
        assert rest["A"].shape[1] == 0


def test_field_variants(M):
    for fn, top in ((S.ridge_field, 12.), (S.bump_field, 8.)):
        r, info = fn(M)
        fi = S.field_info(S.field_mesh(M, r), info)
        assert fi["anchors_T"] == pytest.approx(dict(T=25., b=1.5, p=4.15, O=8.), abs=1e-12)
        assert abs(fi["face_max_T"]/top-1) < .01
        if fn is S.bump_field:
            assert abs(fi["face_pocket_min_T"]/4.-1) < .02


def test_electron_columns_structure(M, pcs):
    ph = T5.drawn_phi(M)
    pop = C2.populations(M, ph)
    E = S.electron_columns(M, ph, pcs, pop, grid=(24, 1))
    for c in ("up", "ring"):
        assert E[c]["A"].shape[1] > 0
        assert np.allclose(E[c]["A"][:32].sum(0), 1, atol=1e-10)
        assert np.all(np.isfinite(S.electron_cost(E[c], True))) and np.all(S.electron_cost(E[c], False) > 0)
    assert np.all(M.g.bin_of[E["up"]["s"]-1] <= 4)
    assert np.all((M.g.bin_of[E["ring"]["s"]-1] >= 5) & (M.g.bin_of[E["ring"]["s"]-1] <= 15))
    # Phi is linear in r on the drawn T->b leg, so p_par^2 is convex in r there: every closed run crosses b
    assert np.all(E["up"]["e"] >= M.g.b_face) and np.all(E["ring"]["e"] >= M.g.b_face)


def test_lp_synthetic_mixture(M, pcs):
    ph = T5.drawn_phi(M)
    tt, ll, _ = T5.family(M, ph, 6, 9)
    ion = S.ion_columns(M, ph, tt, ll, pcs, "b")
    E = S.electron_columns(M, ph, pcs, C2.populations(M, ph), grid=(16, 1))
    A = np.hstack([ion["A"][S.POS32], -E["up"]["A"][S.POS32]])
    x = np.zeros(A.shape[1])
    x[[3, 10]] = [.5, .2]
    x[-1] = .05
    sol = T5.solve(A, A@x, np.full(len(S.POS32), 1e-3))
    assert sol["t"] < 1e-6


def test_hand_numbers(M):
    h = S.hand_numbers(M)
    assert abs(h["Kperp_min_full_descent_keV"]-111.0) < .1
    assert abs(h["E_bottles_5T_MJ"]-8.2) < .05 and abs(h["P_bottles_5T_MW"]-41.) < .5
    assert abs(h["E_bottles_3T_MJ"]-4.9) < .05 and abs(h["P_bottles_3T_MW"]-24.6) < .2
    assert abs(h["D5_charge_C"]-3.28) < .01
    assert abs(h["D5_sync_7T_200keV_MW_per_end"]-15.) < .5
    assert abs(h["C9_sync_gross_4T_MW"]-16.) < .5
    assert abs(h["beta_perp_012_4T_300keV_relativistic"]-.037) < .001
