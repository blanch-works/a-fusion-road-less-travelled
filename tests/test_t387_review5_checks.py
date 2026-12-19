"""Independent controls and consistency checks for the T-387 saved-checkpoint audit."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import t387_review5_checks as audit  # noqa: E402


@pytest.fixture(scope="module")
def result():
    doc = json.loads(audit.OUT.read_bytes())
    assert doc["status"] == "complete"
    return doc


@pytest.mark.parametrize("electron,fuel,expected", [
    (1., 0., True), (.8, .2, False), (None, None, False),
    (1., None, False), (None, 0., False), (.65, .19, True), (.649, .19, False),
])
def test_share_cuts(electron, fuel, expected):
    assert audit.passes(electron, fuel) is expected


def test_work_rejects_reactive_terms_and_keeps_sign():
    e = np.array([.5, .5j, (1-1j)/2])
    reactive = np.array([[5., 1j, 3.], [-1j, 7., 2j], [3., -2j, -1.]]) * 1e10
    assert audit.work(reactive, e, 2.) == 0.
    # Rank-one loss tensor. |(1,i,0)^H e| = 1, independently of the overall phase.
    v = np.array([1., 1j, 0.])
    for sign in (-1., 1.):
        q = reactive + sign * 3j * np.outer(v, v.conj())
        assert audit.work(q, e * np.exp(.43j), 2.) == pytest.approx(sign*6., abs=1e-12)


def test_unresolved_denominator_and_resolved_zero():
    p = {"D": -1., "T": 0., "e": 1e-15, "alpha": -1.}
    assert audit.shares(p)[:2] == (None, None)
    assert audit.shares(dict(p, e=0.)) == (None, None, 0.)
    assert audit.shares(dict(p, e=.5)) == (1., 0., .5)
    assert audit.shares(dict(p, e=.25, T=.75)) == (.25, .75, 1.)


def test_padding_keeps_stress_shift_only():
    pair = {n: {v: {"exit150_hi": x} for v, x in zip(("base", "double", "stress"), xs)}
            for n, xs in (("160", (.70, .85, .96)), ("320", (.701, .852, .97)))}
    r = audit.score_pair(pair)
    assert r["padded"] == pytest.approx({"160": .88, "320": .882})
    assert r["verdict"] == "unresolved" and r["drift_source"] == "stress"
    assert audit.decision(.89, .001) == "clears" and audit.decision(.87, .001) == "misses"


def test_alignment_arbitrary_complex_phases_and_orthogonal_stop():
    raw = np.array([[1, 1j, 0], [1, 2j, .1], [1, 3j, .2]], complex)
    raw /= np.linalg.norm(raw, axis=1)[:, None]
    phases = np.exp(1j * np.array([0., 2.4, -1.9]))[:, None]
    for mode in ("aligned", "alternating_aligned"):
        np.testing.assert_allclose(audit.transform(raw*phases, mode), raw, atol=1e-14, rtol=0)
    assert audit.phase_controls() == pytest.approx(dict(stored=1., alternating=0., aligned=1.,
                                                        alternating_aligned=1.), abs=1e-12)
    with pytest.raises(ValueError, match="overlap"):
        audit.transform(np.eye(3), "aligned")


def test_saved_line_identities_and_work(result):
    a = result["A"]
    sets = {k: set(ids) for k, ids in a["sets"].items()}
    assert len(sets["all"]) == 10 and len(sets["old"]) == 6
    assert sets["old"] | {"1.05133666", "4.16462186"} == sets["zero_only"] == sets["optimistic"]
    assert sets["unresolved"] == {"1.01896935", "3.05667552"}
    assert sets["zero_only"] - sets["unresolved"] == sets["corrected"]
    assert sets["corrected"] & sets["funded"] == sets["funded_filtered"] == {"3.09406880"}
    for line, d in a["lines"].items():
        if line in sets["unresolved"]:
            assert d["phase_over_c"] > 1 and d["min_nonzero_e_zeta"] > 26
            assert d["work"]["e"] == 0. and d["positive_absorption_over_drive"] < 1e-14
            assert d["eta_e"] is None and d["eta_DT"] is None
        else:
            assert d["eta_e"] == pytest.approx(d["old_e"], abs=1e-5)
            assert d["eta_DT"] == pytest.approx(d["old_fuel"], abs=1e-5)


def test_saved_scores_against_archive_and_direct_padding(result):
    a = result["A"]
    old = json.loads(audit.gate.OUT.read_bytes())["w2"]
    for key, name in (("old", "all_shares_ok"), ("funded_filtered", "funded_shares_ok"),
                      ("all", "all"), ("funded", "funded")):
        ref = old[name]["exit150_hi"]["bound_no_stress"]
        assert abs(a["results"][key]["padded"]["320"] - ref) < 1e-6
    for r in a["results"].values():
        lo, hi = (r["scores"][n] for n in ("160", "320"))
        drift = max(abs(hi[k]["exit150_hi"] - lo[k]["exit150_hi"]) for k in lo)
        for n, v in r["scores"].items():
            x = max(v["base"]["exit150_hi"], v["double"]["exit150_hi"]) + drift + .02
            assert abs(x - r["padded"][n]) < 1e-12
            assert all(0 <= s["exit150_lo"] <= s["exit150_hi"] + 1e-12 <= 1+2e-12 for s in v.values())


def test_corrected_return_and_optimistic_sensitivity(result):
    a = result["A"]
    assert a["sets"]["optimistic"] == a["sets"][a["optimistic_scores_from"]]
    old, extra, fixed = (a["results"][k] for k in ("old", "zero_only", "corrected"))
    for n in ("160", "320"):
        for width in ("base", "double"):
            assert old["scores"][n][width] == extra["scores"][n][width]
        assert fixed["padded"][n] < extra["padded"][n] < .88 - max(fixed["drift"], extra["drift"])
        assert fixed["verdicts"][n] == extra["verdicts"][n] == "misses"
    assert fixed["padded"] == pytest.approx({"160": .74584776, "320": .74463387}, abs=1e-6)


def test_saved_rf_rows_and_power_balance(result):
    b = result["B"]
    original = json.loads(audit.rf.OUT.read_bytes())["rows"]
    expected = sorted(audit.row_id(r) for r in original if any(
        e["all_species"]["verdict"].startswith("conditional pass") for e in r.get("hot", [])))
    assert len(expected) == 18 and expected == b["stored"]["pass_ids"]
    assert expected == b["aligned"]["pass_ids"] == b["alternating_aligned"]["pass_ids"]
    assert not b["aligned"]["entry_changes"] and not b["aligned"]["row_changes"]
    assert len(b["alternating"]["row_changes"]) == 6
    assert b["alternating"]["counts"] == {"closed": 17, "open": 7}
    assert b["aligned"]["path_stats"]["nonpositive_real"] == 0
    assert max(b["aligned_max_relative_error"].values()) <= 1e-8
    for mode in audit.RF_MODES:
        runs = b[mode]
        assert runs["entries_scored"] == 434 and len(runs["restoring"]) == 90
        assert not runs["sign_changes"]
        for eid, row in runs["restoring"].items():
            q = float(eid.split("|")[3])
            x = row["coarse"]
            watts = x["slip_W"] + x["absorption_W"] + q * audit.rf.OM_D * x["stored_J"] / 1e6
            assert row["input_MW_1e6"] == pytest.approx(watts / 1e6, rel=1e-12)


@pytest.mark.parametrize("host,mw", [("open", 314.297), ("closed", 126.079)])
def test_sharp_leader_is_minimum_over_conditional_entries(result, host, mw):
    for mode in ("stored", "aligned", "alternating_aligned"):
        runs = result["B"][mode]
        passing = {k: v for k, v in runs["restoring"].items()
                   if k.startswith(host+"|") and v["verdict"].startswith("conditional pass")}
        best = min(passing, key=lambda k: passing[k]["input_MW_1e6"])
        leader = runs["leaders"][host]
        assert leader["id"] == best == f"{host}|sharp|1-x^32|0.95|0.05|uniform"
        assert abs(leader["input_MW_1e6"]-mw) < .01
        x = passing[best]["coarse"]
        real = x["slip_W"] + x["absorption_W"]
        required = .95 * audit.rf.OM_D * x["stored_J"] / (1e8-real)
        assert required == pytest.approx(passing[best]["Q_ext_min"], rel=1e-12)
