"""T-340: source hash, plot calibration, marker reads, T-254 pressures and the bracket logic."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t340_qiu_centring as Q  # noqa: E402


def test_figure_and_calibration():
    img, _ = Q.figure()
    assert img.shape == (938, 1250, 3)
    cal = Q.calibrate(img)
    assert cal["res_beta"] <= .002 and cal["res_shift"] <= .005 and cal["log_res"] > 10*cal["res_shift"]


def test_markers_and_origin():
    img, _ = Q.figure()
    cal = Q.calibrate(img)
    red = Q.markers(img, cal, "red")
    blue = Q.markers(img, cal, "blue")
    assert len(red) == 6 and 5 <= len(blue) <= 6
    assert abs(red[0]["beta_B"]) < .003 and abs(red[0]["shift_B"]) < .01
    for c in (red, blue):
        s = [p["shift_B"] for p in c]
        assert all(np.diff(s) > 0)


def test_pressures_match_spec_table():
    rows, base = Q.pressure_rows()
    assert abs(base["broad"]-.1694) < 5e-4 and abs(base["steep"]-.2118) < 5e-4
    get = lambda name, ff, prof: [r["beta"] for r in rows if r["row"] == name and r["f_fast"] == ff and r["profile"] == prof][0]
    assert abs(get("low density", 0., "broad")-.04235) < 5e-5 and abs(get("low density", 0., "steep")-.05295) < 5e-5
    assert abs(get("low density, 24 keV electrons", .29, "broad")-.0492) < 5e-4
    assert abs(get("literal peak 5e19", 0., "steep")-.0309) < 5e-4


def test_bracket_logic():
    b = np.array([0., .03, .06]); s = np.array([0., .13, .30]); us = np.full(3, .005); ub = np.full(3, .001)
    iv = Q.at(.045, b, s, us, ub)
    assert iv["lower"] == .125 and iv["upper"] == .305 and Q.verdict(iv) == "PARK"
    iv = Q.at(.02, b, s, us, ub)
    assert iv["lower"] == 0 and Q.verdict(iv) == "OPEN"
    iv = Q.at(.2, b, s, us, ub)
    assert iv["out_of_range"] and iv["upper"] is None and abs(iv["lower"]-.295) < 1e-12
    inv = Q.invert(b, s, us, ub)
    assert inv["lo"] == 0 and abs(inv["hi"]-.031) < 1e-12
