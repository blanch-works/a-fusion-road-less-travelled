"""T-308 host-side checks: hazard factors, scenario table, stream block, ratio statistics, smallest-lambda search."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))

import t304_sloshing as S  # noqa: E402
import t308_selective as T  # noqa: E402
import t308_score as SC  # noqa: E402


def test_uniform_s30_factors_match_t304_bitwise():
    for dt in (1e-4, 5e-5, 2.5e-5):
        assert T.fdec_of(100./30., dt) == float(np.exp(-S.LAM*dt)[1])
        assert T.fexp_of(100./30., dt) == [dt if l == 0 else -math.expm1(-l*dt)/l for l in S.LAM][1]
        assert T.fdec_of(0., dt) == 1.0 and T.fexp_of(0., dt) == dt


def test_scenario_table():
    names = [n for n, _, _ in T.SCEN]
    assert names[0] == "inf" and T.SCEN[0][2] == 0.
    assert names[1] == "u30" and T.SCEN[1][1] > 1e29 and T.SCEN[1][2] == 100./30.
    assert len(set(names)) == len(names) == T.NS
    for need in ("e0_l30", "e0_l100", "e0_l300", "e0_l1000", "ep5_l100", "em5_l100"):
        assert need in names


def test_stream_block_disjoint():
    s = [T.stream(p, g) for p in range(7) for g in range(64)]
    assert min(s) >= 3_080_000 and max(s) < 3_090_000 and len(set(s)) == len(s)
    t304 = {S.stream(p, g) for p in range(7) for g in range(1000)}
    assert not t304.intersection(s)


def test_jackknife_ratio_exact_for_proportional_groups():
    gid = np.repeat(np.arange(8), 10)
    den = np.random.default_rng(1).uniform(1, 2, 80)
    r, se = T.jack_ratio(3*den, den, gid)
    assert abs(r-3) < 1e-12 and se < 1e-12


def test_smallest_lambda_interpolates_in_log_lambda():
    rows = {"inf": dict(Ib_over_Ip=.12)}
    for x in T.LAM_E0:
        rows[f"e0_l{x:g}"] = dict(Ib_over_Ip=.12+.88*math.log10(x)/math.log10(100.))
    out = SC.smallest_lambda(rows)
    assert out["grid"] == 100.
    assert abs(out["ratio_1"]/100.-1) < 1e-9
    assert out["interpolated_entry"] < 100. and out["interpolated_entry"] > 50.
