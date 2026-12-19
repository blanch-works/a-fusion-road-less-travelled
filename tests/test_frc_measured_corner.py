"""T-138: the measured FRC corner table recomputes and every quoted value has a source."""
from __future__ import annotations

import copy
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import frc_measured_corner as fmc  # noqa: E402


def _data():
    return fmc.load()


def _rec(data, rid):
    for r in fmc.all_records(data):
        if r["id"] == rid:
            return r
    raise KeyError(rid)


def test_check_reports_no_problems():
    assert fmc.check(_data()) == []


def test_derived_values_recompute_from_inputs():
    data = _data()
    stripped = copy.deepcopy(data)
    for rec in fmc.all_records(stripped):
        for q in rec["q"].values():
            if q.get("kind") == "derived":
                q["value"] = None
    n = fmc.fill(stripped)
    assert n > 50
    for a, b in zip(fmc.all_records(data), fmc.all_records(stripped)):
        for name, q in a["q"].items():
            if q.get("kind") != "derived":
                continue
            va, vb = fmc.as_interval(q["value"]), fmc.as_interval(b["q"][name]["value"])
            assert va is not None and vb is not None, (a["id"], name)
            for x, y in zip(va, vb):
                assert math.isclose(x, y, rel_tol=1e-3), (a["id"], name, va, vb)


def test_every_quoted_or_assumed_value_has_a_source():
    data = _data()
    sources = data["metadata"]["sources"]
    for rec in fmc.all_records(data):
        for name, q in rec["q"].items():
            assert q.get("kind") in ("quoted", "derived", "assumed", "not on file"), (rec["id"], name)
            if q["kind"] in ("quoted", "assumed"):
                src = q.get("source", "")
                assert isinstance(src, str) and len(src) > 10, (rec["id"], name)
            if q["kind"] == "quoted":
                # a quoted value names a filed source key and a locator (line, page, table, figure or JSON key)
                key = src.split(":")[0].strip()
                assert key in sources, (rec["id"], name, key)
                assert any(t in src for t in ("line", "p.", "Table", "Fig", "B1_thin_shell", "A5_B_wall")), (rec["id"], name)
            if q["kind"] == "derived":
                assert q.get("formula") in fmc.FORMULAS and isinstance(q.get("inputs"), dict), (rec["id"], name)


def test_a_wrong_derived_value_is_caught():
    data = _data()
    bad = copy.deepcopy(data)
    _rec(bad, "FRX-C_20mTorr")["q"]["tau_sonic"]["value"] = 1.0e-5
    assert any("tau_sonic" in p for p in fmc.check(bad))


def test_prediction_definitions_by_hand():
    data = _data()
    # rho_i = sqrt(T_i m_i)/(e B), FRX-C 20 mTorr: 150 eV deuterons in 0.7 T
    m = 2.013553 * 1.6605390666e-27
    rho = math.sqrt(150 * 1.602176634e-19 * m) / (1.602176634e-19 * 0.7)
    assert math.isclose(_rec(data, "FRX-C_20mTorr")["q"]["rho_i"]["value"], rho, rel_tol=1e-3)
    # tau_sonic = l_s / (2 sqrt((T_e + T_i)/m_i)), same row: 1.5 m, 250 eV
    ts = 1.5 / (2 * math.sqrt(250 * 1.602176634e-19 / m))
    assert math.isclose(_rec(data, "FRX-C_20mTorr")["q"]["tau_sonic"]["value"], ts, rel_tol=1e-3)


def test_shell_gyroradius_is_t137_over_root_two():
    data = _data()
    for rid in ("shell_a1_5T_k3.5", "shell_a1_5T_proton", "shell_a3_5.38T_proton"):
        q = _rec(data, rid)["q"]
        # T-137 evaluates its geometry gyroradius at the sizing temperature (61.3 keV guess for proton sizing),
        # within 1.2 percent of the solved T_i used here
        assert math.isclose(q["rho_i"]["value"], q["rho_i_T137"]["value"] / math.sqrt(2), rel_tol=0.015), rid
    k = _rec(data, "shell_a1_5T_k3.5")["q"]
    assert math.isclose(k["drift"]["value"], 0.101, rel_tol=0.01)
    assert math.isclose(k["Delta_over_rho_i"]["value"], 9.92, rel_tol=0.01)


def test_p6_margins():
    data = _data()
    (dlo, _), _ = fmc.extremes(data, "drift")
    _, (thi, thi_id) = fmc.extremes(data, "Te_over_Ti")
    _, (mhi, mhi_id) = fmc.extremes(data, "Te_over_Ti", where=fmc.te_measured)
    assert math.isclose(dlo, 0.2, rel_tol=1e-6)
    # highest over all rows: LSX 8 mTorr with the authors' inferred T_e 130 eV of T_tot 280 eV
    assert thi_id == "LSX_Theta_8mTorr" and math.isclose(thi, 130 / 150, rel_tol=1e-3)
    # highest with a T_e measured in that regime: LSX 5 mTorr, 175 of 430 eV
    assert mhi_id == "LSX_Z_5mTorr" and math.isclose(mhi, 175 / 255, rel_tol=1e-3)
    k = _rec(data, "shell_a1_5T_k3.5")["q"]
    assert dlo / k["drift"]["value"] < 2.0
    for rid in ("shell_a1_5T_k3.5", "shell_a1_5T_proton", "shell_a3_5.38T_proton"):
        assert _rec(data, rid)["q"]["Te_over_Ti"]["value"] / mhi < 1.5, rid
        assert _rec(data, rid)["q"]["Te_over_Ti"]["value"] / thi < 1.15, rid


def test_new_rows_by_hand():
    data = _data()
    e, amu = 1.602176634e-19, 1.6605390666e-27
    m = 2.013553 * amu
    # LSX 8 mTorr (Hoffman & Slough 1993 Table I): T_i = 280 - 130 eV, B_e 0.41 T, l_s 3.8 m, tau_N 685 us
    q = _rec(data, "LSX_Theta_8mTorr")["q"]
    assert math.isclose(q["T_i"]["value"], 150.0)
    assert math.isclose(q["rho_i"]["value"], math.sqrt(150 * e * m) / (e * 0.41), rel_tol=1e-3)
    ts = 3.8 / (2 * math.sqrt(280 * e / m))
    assert math.isclose(q["tau_sonic"]["value"], ts, rel_tol=1e-3)
    assert math.isclose(q["tauN_over_tausonic"]["value"], 685e-6 / ts, rel_tol=1e-3)
    # the tabulated r_s/2 sqrt(rho_i) (cm) is reproduced by rho_i from T_i = T_tot - T_e
    assert math.isclose(24.0 / (2 * math.sqrt(q["rho_i"]["value"] * 100)), 18.3, rel_tol=0.02)
    q = _rec(data, "LSX_Z_0.7mTorr")["q"]
    assert math.isclose(14.3 / (2 * math.sqrt(q["rho_i"]["value"] * 100)), 9.1, rel_tol=0.02)
    assert math.isclose(q["Te_over_Ti"]["value"], 0.5)
    # TRX-2 (Carlson 1987 Table I): beta_e,s box and the pressure-balance reading
    q = _rec(data, "TRX-2_Carlson")["q"]
    mu0 = 1.25663706212e-06
    lo = 0.6 * 3e21 * 100 * e / (1.0 ** 2 / (2 * mu0))
    hi = 0.6 * 6e21 * 100 * e / (0.6 ** 2 / (2 * mu0))
    assert math.isclose(q["beta_e_s"]["value"][0], lo, rel_tol=1e-3)
    assert math.isclose(q["beta_e_s"]["value"][1], hi, rel_tol=1e-3)
    assert q["beta_e_s_alt"]["value"] == [0.128, 0.256]
    assert q["drift"]["value"] == [0.5, 0.6] and q["drift_local_field_reading"]["value"] == [0.3, 0.36]
    assert math.isclose(q["tauN_over_tausonic"]["value"][0], 40e-6 / (0.8 / (2 * math.sqrt(250 * e / m))), rel_tol=1e-3)


def test_p3_p4_on_the_new_rows():
    data = _data()
    _, (shi, shi_id) = fmc.extremes(data, "s")
    assert shi == 8 and shi_id == "LSX_high_s_asym"
    for rec in data["records"]:
        if rec["machine"] != "LSX":
            continue
        iv = fmc.as_interval(rec["q"].get("s", {}).get("value"))
        if iv is not None:
            assert iv[1] <= 8
        iv = fmc.as_interval(rec["q"].get("tauN_over_tausonic", {}).get("value"))
        if iv is not None:
            assert 5 <= iv[0] and iv[1] <= 200, rec["id"]
    iv = fmc.as_interval(_rec(data, "TRX-2_Carlson")["q"]["tauN_over_tausonic"]["value"])
    assert 5 <= iv[0] and iv[1] <= 200


def test_inferred_te_is_flagged():
    data = _data()
    assert _rec(data, "LSX_Theta_8mTorr")["q"]["T_e"].get("inferred") is True
    assert _rec(data, "TRX-2_Carlson")["q"]["T_e"].get("inferred") is True
    assert not _rec(data, "LSX_Z_5mTorr")["q"]["T_e"].get("inferred")
    assert not fmc.te_measured(_rec(data, "LSX_Theta_8mTorr"))


def test_simulation_row_excluded_from_extremes():
    data = _data()
    (dlo, dlo_id), _ = fmc.extremes(data, "drift")
    assert dlo_id != "C-2_SOL_gyrokinetic_input"
    assert _rec(data, "C-2_SOL_gyrokinetic_input")["q"]["drift"]["value"] < dlo


def test_markdown_table_has_every_row():
    data = _data()
    table = fmc.table_md(data)
    for rec in data["records"]:
        assert f"| {rec['machine']}, {rec['regime_short']} |" in table
    for rec in data["shell_rows"]:
        assert f"| {rec['regime_short']} |" in table


def test_record_files_have_no_dollar_and_lf_endings():
    for p in (fmc.JSON_PATH, fmc.MD_PATH):
        raw = p.read_bytes()
        assert b"$" not in raw, p
        assert b"\r\n" not in raw, p
