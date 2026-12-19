"""T-397 changes of coordinate, orbit scale, gates and paired statistics."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t397_linked_mirror_alphas as a  # noqa: E402


def test_rigidity_and_axis_scale():
    assert a.SPEED**2*a.o.MA/2 == pytest.approx(3.52e6*a.o.QE)
    assert a.RHO == pytest.approx(a.o.MA*a.SPEED/(2*a.o.QE))
    assert 2*np.pi*a.RHO/(25*a.HF) == pytest.approx(85.)
    r = a.candidate()
    L = (a.lm.V_TARGET/r["full"]["V_traced_s1_compact"])**(1/3)*1.5
    assert L == pytest.approx(8.17756762412149)


def test_ellipse_normalisation_and_s():
    th = np.arange(256)*np.pi/128
    axis = np.array([[4., .2]])
    xy = np.column_stack([np.cos(th), np.sin(th)])@np.array([[.25, .04], [-.02, .18]])
    edge = axis+xy
    fr = a.frames(axis, edge[None])[0]
    uv = a.to_uv(fr, edge)
    assert np.max(abs(np.linalg.norm(uv, axis=1)-1)) < .0001
    np.testing.assert_allclose(a.xyz(fr, uv, 0.)[:, [0, 2]], edge, atol=1e-14)
    labels = np.array([0., .36, .81, 1.21])
    contours = np.sqrt(labels[1:, None, None])*uv
    s = a.flux_on_mesh(.825*uv, contours, labels)
    np.testing.assert_allclose(s, .825**2, atol=1e-12)
    with pytest.raises(ValueError):
        a.flux_on_mesh(.825*uv, contours[::-1], labels)


def test_moving_grid_chain_rule_and_period():
    # |B| = 10 + R + 2 Z + sin(2 phi), with non-constant origin, tilt and stretch.
    n = 128
    theta = np.arange(n)*np.pi/n-np.pi/2
    c, s = np.cos(2*theta), np.sin(2*theta)
    frame = np.column_stack([4+.3*c, .1*s, 1+.05*c, .05*s, .05*s, 1-.05*c])
    uv = a.mesh(24, .05)
    X = a.xyz(frame[:, None], uv, theta[:, None])
    R = np.hypot(*X[:, :2].T)
    mag = 10+R+2*X[:, 2]+2*X[:, 0]*X[:, 1]/R**2
    grid = np.zeros((n, 49, 49, 5))
    grid[..., 2:4] = mag.reshape(n, 49, 49, 1)
    L, kB = 1.7, 2.5
    D = a.Device(*a.prepare(grid, frame, -1.2, .05, -1.2, .05, L, kB))
    phi = np.array([.2, -.33, np.pi/2-1.e-8, -np.pi/2, 3.4])
    x = a.lm.fa.cart(4.11, phi, .22)
    val = D(L*x)
    np.testing.assert_allclose(val[:, 3], kB*(10+4.11+.44+np.sin(2*phi)), atol=1.e-7)
    cs, sn = np.cos(phi), np.sin(phi)
    gp = 2*np.cos(2*phi)/4.11
    grad = np.column_stack([cs-sn*gp, sn+cs*gp, np.full(len(cs), 2.)])
    np.testing.assert_allclose(val[:, 4:7], kB/L*grad, atol=2.e-6)
    np.testing.assert_allclose(D(L*x*[-1., -1., 1.])[:, 3], val[:, 3], atol=1.e-12)


def test_grid_hierarchy_reuses_planes_once():
    indices = []
    for n in a.LEVELS:
        indices.extend(np.concatenate(list(a.batches(n))))
        np.testing.assert_array_equal(np.sort(indices), np.arange(0, 2048, 2048//n))


def test_gate_direction_discordances_and_overlap():
    fo, gc = np.zeros(256, bool), np.zeros(256, bool)
    fo[:23], gc[3:24] = True, True
    row = a.compare(fo, gc)
    assert row["delta"] == pytest.approx(2/256)
    assert row["overlap"] == pytest.approx(20/24)
    assert row["passed"]
    gc[:] = False
    assert not a.compare(fo, gc)["passed"]
    # A small central difference does not rescue a broad interval.
    fo[:128], gc[128:] = True, True
    assert not a.compare(fo, gc)["passed"]


def test_pair_is_the_independent_unit():
    z = a.paired_estimate([1., 0., 1., 0.])
    assert z == {"mean": .5, "se": 0.}
    z = a.paired_estimate([1., 1., 0., 0.])
    assert z == {"mean": .5, "se": .5}


def test_first_exit_at_horizon_and_edge_span():
    ev = np.zeros((200, 15))
    ev[:4, 6] = 40.
    ev[:3, 7] = 50.
    ev[:2, 0] = 75.
    row = a.step_score(ev, ev, 1.)
    assert row["50"]["fine"]["counts"] == [196, 197, 200]
    assert not row["50"]["edge_pass"]
    assert row["100"]["edge_pass"]
    assert row["100"]["fine"]["counts"] == [196, 197, 198]
    assert row["600"]["step_pass"]


def test_direction_and_location_at_first_nominal_hit():
    data = np.array([[0., 0., 0., 10., .3, .1, 0.]]*4)
    ev = np.zeros((4, 15))
    ev[:2, 7] = [20., 21.]
    ev[0, 8], ev[1, 9] = 3., -1.
    ev[:2, 11] = [.5, -.8]
    ev[:2, 12:14] = [12., 1.]
    row = a.loss_score(data, ev, 1., 1.)
    assert row["count"] == 2 and row["u_below_1"] == 1
    assert row["right_bend"] == 1 and row["lower_leg"] == 1
    assert row["energy_MeV"]["median"] == pytest.approx(3.52)
    assert row["mean_energy_lost_MeV_per_birth"] == pytest.approx(1.76)


def test_two_circuits_and_one_ms_end_at_record(monkeypatch):
    monkeypatch.setattr(a, "scales", lambda: dict(circuit=142.51910853165))
    for k in ("direct", "grid", "phase", "shift"):
        n, h = a.span(k)
        assert n % (a.EVERY if k in a.FIELDS else a.o.FO_CHK) == 0
        assert n*h == pytest.approx(285.0382170633 if k in a.FIELDS else a.SPEED*.001)
        assert h <= a.HF and h*a.EVERY <= .15
    for k in a.KINDS:
        assert a.groups(k)[-1][1] == a.span(k)[0]


def test_straight_chord_current_and_sign():
    # Finite segment from -1 to +1 on the z-axis at unit radius.
    p = np.array([[1., 0., 0.]])
    z = np.array([[0., 0., 1.]])
    current = np.array([1.e7])
    np.testing.assert_allclose(a.polygon_field(p, -z, z, current), [[0., np.sqrt(2), 0.]])
    np.testing.assert_allclose(a.polygon_field(p, z, -z, current), [[0., -np.sqrt(2), 0.]])


def test_preserve_loss_indices_across_bands():
    data = np.array([[0., 0., 0., 10., .3, .1, 0.]]*2304)
    ev = np.zeros((2304, 15))
    ev[[0, 2048, 2050], 7] = [1., 100., 101.]
    ev[[0, 2048], 11] = [.5, -.8]
    ev[[0, 2048], 12:14] = [12., 1.]
    hits = a.loss_table(data, ev, 100.)
    assert hits["id"] == [0, 2048]
    assert hits["side"] == ["trapped", "passing"]
    assert hits["energy_MeV"] == [3.52, 3.52]


def test_isotropic_u_bins_and_post_horizon_exclusion():
    data = np.array([[0., 0., 0., 10., .3, .1, 0.]]*6)
    data[:, 5] = np.sqrt(1.-np.array([.8, .95, 1.05, 1.2, 1.8, 2.1])*.4)
    ev = np.zeros((6, 15))
    ev[:, 7] = [0., 40., 50., 60., 70., 110.]
    ev[:, 11:13] = data[:, [5, 3]]
    row = a.by_pitch(data, ev, 100.)
    assert row["born"] == [1, 1, 1, 1, 2]
    assert row["lost"] == [0, 1, 1, 1, 1]
    assert row["delta_u_max"] == pytest.approx(0.)
