"""T-373 stage 0: the Fig. 15 reader on a synthetic raster with the same frame and grid layout (no source image)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t373_fig15 as f  # noqa: E402


def synthetic(S_of_t, colour=(230, 30, 30), width=4):
    H, W = 882, 1104
    img = np.full((H, W, 3), 255, int)
    X0, X1, Y1, Y0 = 114.5, 1082.5, 15.5, 768.5
    px = lambda t: X0+(X1-X0)*t/0.1
    py = lambda S: Y0+(Y1-Y0)*(S-0.5)/0.5
    for k in range(1, 5):
        img[int(Y1)+2:int(Y0)-1, int(round(px(.02*k)))-1:int(round(px(.02*k)))+2] = 220
        img[int(round(py(.5+.1*k)))-1:int(round(py(.5+.1*k)))+2, int(X0)+2:int(X1)-1] = 220
    for x in np.arange(int(X0)+2, int(X1)-1):
        y = py(S_of_t((x-X0)/(X1-X0)*0.1))
        img[int(round(y-width/2)):int(round(y+width/2)), x] = colour
    img[:, int(X0)-1:int(X0)+2] = 0
    img[:, int(X1)-1:int(X1)+2] = 0
    img[int(Y1)-1:int(Y1)+2, :] = 0
    img[int(Y0)-1:int(Y0)+2, :] = 0
    return img


def test_reader_recovers_a_known_curve_and_its_gates():
    S = lambda t: 0.87+0.13*np.exp(-t/0.01)
    img = synthetic(S)
    cal = f.calibrate(img)
    assert cal["res_px"] <= 1
    s, _ = f.series(f.trace(img, cal, "red"), cal)
    out = f.analyse(s)
    assert abs(out["S_end"]-S(0.0998)) < 0.0015
    for k in (10, 20, 40, 60, 80):
        assert abs(out["table"][str(k)]-S(k/1e3)) < 0.0015
    g = out["gates"]
    assert g["coverage_4_99ms"] >= .95 and g["reads_max_diff_points"] <= .2 and g["max_rise_points"] <= .2
    assert g["last_clear_within_0p5ms"]
    # observed-loss median of an exponential: L/2 lost at t = tau ln 2 (to plotting accuracy)
    assert abs(out["t50_observed_losses_ms"]-10*np.log(2)) < 0.5


def test_blue_channel_and_drag_ceiling():
    S = lambda t: 0.93+0.07*np.exp(-t/0.015)
    img = synthetic(S, colour=(20, 40, 230))
    cal = f.calibrate(img)
    s, _ = f.series(f.trace(img, cal, "blue"), cal)
    out = f.analyse(s)
    d = out["ceilings"]["drag"]["compact"]["d"]
    assert abs(d-0.01126) < 1e-4
    assert abs(out["ceilings"]["drag"]["compact"]["ceiling"]-(out["S_end"]+d*(1-out["S_end"]))) < 1e-12
