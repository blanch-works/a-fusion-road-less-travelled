"""T-346: B0 gates (lab debts, gamma_1, overlaps, section B item 4), friction symmetry, cold limit of the hot tensor."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t346_rf_anchor as T  # noqa: E402


def test_b0_reproduces_lab_debts_and_section_b4():
    b = T.b0(T.hosts())
    assert b["passed"]
    assert abs(b["gamma1_ruler"]/69321.42-1) < 1e-6
    assert b["section_B4_ok"], [r for r in b["section_B4"] if not r["ok"]]


def test_overlap_signs_and_values():
    sh, sm = T.Prof("sharp"), T.Prof("smooth", 4)
    for s in T.SS:
        assert abs(sh.edge(lambda x: x*T.Env(s, True).dg(x))-s) < 1e-12
        assert abs(sm.edge(lambda x: x*T.Env(s, False).dg(x), 128)+4*s/(s+4)) < 1e-5


def test_friction_zero_for_equal_q_over_m_and_common_drift():
    assert T.equal_qm_zero() == 0.
    vD = T.vpm(T.E, T.M_D, 1e-4/T.OM_D*T.OM_D, 1.)          # omega << Omega: E x B common drift
    ve = T.vpm(-T.E, T.M_E, 1e-4/T.OM_D*T.OM_D, 1.)
    assert abs(vD[0]-ve[0]) < 1e-3*abs(ve[0]) and abs(vD[1]-ve[1]) < 1e-3*abs(ve[1])


def test_hot_tensor_cold_limit():
    assert T.cold_limit_check(T.hosts()["open"])["ok"]


def test_t349_all_species_linear_limit_and_electron_term():
    for q in T.QS:
        a = T.coef_circ(q, .5, T.ALL)
        assert abs(a/T.Cq(q, electrons=True)-1) < 1e-10          # B1's linear electron check
        i = T.coef_circ(q, .5, ("D", "T"))
        assert abs(T.coef_circ(q, .5, T.ALL, me=T.M_E*1e-6)/i-1) < 1e-8   # electrons cancel for linear, m_e -> 0
        u = T.o_unit(q)
        assert abs(T.coef_circ(q, 1., ("e",))/u-1) < 2e-3          # e |E+|^2 / (4 B omega)
        assert abs(T.coef_circ(q, 0., ("e",))/u+1) < 2e-3          # -e |E-|^2 / (4 B omega)


def test_t349_cold_core_chain_matches_exact_stix():
    H = T.hosts()
    for q in (.75, 1.1, 1.6):
        c = T.cold_core(q, H["open"]["n"])
        assert abs(c["wplus_hand_chain"]/c["wplus_exact"]-1) < 2e-2
        assert abs(c["C_all_hand_chain"]-c["C_all_exact"]) < 2e-2
        assert abs((c["C_all_exact"]-c["C_ions_exact"])-(2*c["wplus_exact"]-1)) < 2e-3


def test_t349_kbad_rulers():
    H = T.hosts()
    sm = T.Prof("smooth", 4)
    assert abs(H["closed"]["D"]*sm.edge(lambda x: x*x)/2.727e5-1) < 1e-3
    assert abs(H["open"]["D"]*sm.edge(lambda x: x*x)/6.939e5-1) < 1e-3
