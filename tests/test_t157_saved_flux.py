"""Synthetic checks of scripts/t157_saved_flux.py (no real data, no runs)."""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "t157_saved_flux.py"
spec = importlib.util.spec_from_file_location("t157_saved_flux", SCRIPT)
T = importlib.util.module_from_spec(spec)
spec.loader.exec_module(T)

D = {"S2|d0.2": 7.8e-4, "S2|d0.2|f32": 7.4e-4, "S2|d0.2|box2": 7.5e-4, "S2|d0.2|m256": 1.02e-3,
     "S2|d0.2|fine": 8.8e-4, "S2|d0.2|m64": 6.5e-4, "S2|d0.2|m512": 1.2e-3}
PPC = {"S2|d0.2|m256": 256, "S2|d0.2|m64": 64, "S2|d0.2|m512": 512}
L = 3.19106
KCUT = 1.04 * math.sqrt(T.M_D)


def make_root(tmp, drop_npz=None, incomplete=None):
    (tmp / "findings").mkdir()
    sd = tmp / "logs" / "t145_series"
    sd.mkdir(parents=True)
    t = np.arange(0.0, 260.0, 0.1)
    rows = {}
    for key, dv in D.items():
        win = [130.0, 240.0] if key == "S2|d0.2|fine" else [100.0, 215.0] if key == "S2|d0.2|box2" else [90.0, 259.9]
        rows[key] = {"d": 0.2, "D": dv, "D_err": 1e-5, "ppc": PPC.get(key, 128), "tau": 1.0, "complete": key != incomplete,
                     "sat_window": win}
        g = np.full_like(t, dv * T.D_DRIFT)
        if key == "S2|d0.2|m64":                                   # a linear trend: thirds differ
            g = dv * T.D_DRIFT * (1.0 + 1e-3 * (t - 170.0))
        n_ky = 49
        ky = 2 * np.pi * np.arange(n_ky) / L
        kys = np.ones((len(t), n_ky), np.float32)
        kys[:, 0] = 3.0
        if key == "S2|d0.2|m256":
            kys[:, 1:8] = 2.0                                       # long waves doubled
        ks = np.full((len(t), 32), 0.5, np.float32)
        z = dict(t=t, gi=g, ge=g, qi=1.1 * g, qe=1.1 * g + 0.01, w2i=np.full_like(t, 0.004),
                 w2e=np.full_like(t, 0.002), kys=kys, ky=ky, ks=ks, kb=np.linspace(0.0, KCUT, 33))
        if key != drop_npz:
            np.savez_compressed(sd / (T.safe_name(key) + ".npz"), **z)
    for key, v in (("IX|8mTorr", 7.79e-3), ("IX|3mTorr", 1.887e-2), ("IX|8mTorr|m256", 7.79e-3),
                   ("IX|3mTorr|m256", 2 * 1.887e-2)):
        rows[key] = {"complete": key != incomplete, "ripple_sat": {"dn_e_rms_window": v}}
    rows["IX|3mTorr"]["sat_window"] = [1.0, 2.0]
    np.savez(sd / "IX_3mTorr.npz", t=np.arange(4), kys=[[0, 0, 90], [1, 4, 0], [1, 0, 4], [0, 0, 90]])
    (tmp / "findings" / "t145_lhd_box.json").write_text(json.dumps({"rows": rows}), encoding="utf-8")
    return tmp


@pytest.fixture(autouse=True)
def _home(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))


def run(root):
    rc = T.main(["--root", str(root)])
    p = root / "findings" / "t157_saved_flux.json"
    return rc, (json.loads(p.read_text(encoding="utf-8"), parse_constant=lambda c: pytest.fail(c))
                if p.exists() else None)


def test_values_and_scores(tmp_path):
    rc, o = run(make_root(tmp_path))
    assert rc == 0
    assert o["common_window"] == [130.0, 215.0]
    shares = o["T160_own_window_phi2"]
    assert shares["IX|3mTorr"] == {"window": [1, 2], "samples": 2, "ky0": 0.2, "ky1": 0.4, "above_30_percent": True}
    assert shares["S2|d0.2|m64"]["ky1"] == pytest.approx(1 / 51)
    assert not shares["S2|d0.2|m64"]["above_30_percent"]
    r = o["runs"]
    assert r["S2|d0.2"]["whole"]["D"] == pytest.approx(7.8e-4)
    th = [r["S2|d0.2|m64"][w]["D"] for w in ("third1", "third2", "third3")]
    mids = [130 + 85 / 6, 172.5, 215 - 85 / 6]
    assert th == pytest.approx([6.5e-4 * (1 + 1e-3 * (m - 170)) for m in mids], rel=2e-3)
    w = r["S2|d0.2|f32"]["whole"]
    assert w["Qe_over_Ge"] == pytest.approx(1.1 + 0.01 / (7.4e-4 * 0.2))
    assert w["qe_minus_ge"] == pytest.approx(0.1 * 7.4e-4 * 0.2 + 0.01)
    assert w["qi_minus_gi_err"] == pytest.approx(0.0, abs=1e-15)
    assert w["eps_half_sum_w2_over_ppc"] == pytest.approx(0.003 / 128)
    assert w["long_share_nonzonal"] == pytest.approx(7 / 48)
    assert w["ky0_fraction"] == pytest.approx(3 / 51)
    assert w["tail_phi2"] == pytest.approx(0.5 * 0.30 / (1.04 / 32), rel=1e-5)
    assert r["S2|d0.2|m256"]["whole"]["long_share_nonzonal"] == pytest.approx(14 / 55)
    s = o["scores_own_window"]
    assert [s[k]["verdict"] for k in ("P155-1", "P155-2", "P155-3", "P155-4")] == ["HIT", "MISS", "HIT", "MISS"]
    assert s["P155-2"]["band"].startswith("above")
    assert o["scores_common_window"]["P155-2"]["verdict"] == "MISS"
    lp = o["lab_prediction_long_share"]
    assert lp["rel_change"] == pytest.approx((14 / 55) / (7 / 48) - 1)
    assert lp["verdict"] == "MISS" and lp["branch_test_motivated"] is True
    assert o["lab_prediction_Qe_over_Ge"]["verdict"] == "MISS"


@pytest.mark.parametrize("kw", [{"drop_npz": "S2|d0.2|m512"}, {"incomplete": "S2|d0.2|m64"},
                                {"incomplete": "IX|3mTorr|m256"}])
def test_missing_writes_nothing(tmp_path, kw):
    rc, o = run(make_root(tmp_path, **kw))
    assert rc == 2 and o is None


def test_ratio_uses_same_blocks_as_flux():
    q, g = np.arange(19.0), np.ones(19)
    assert T.ratio(q, g)[0] == T.block_mean(q)[0] / T.block_mean(g)[0]
    with pytest.raises(T.Missing):
        T.ratio(q, g * 0)
