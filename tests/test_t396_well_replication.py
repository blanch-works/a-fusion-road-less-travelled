"""Independent normalisations and analytic surfaces for the T-396 tracer."""
import numpy as np

from scripts.t396_well_replication import (
    TAU, Wires, advance, basis, evaluate, flux, nodes, rhs, volume,
)


def test_finite_wire():
    # Right hand rule at (r,0,0) on the perpendicular bisector.
    r, length, amps = .13, 2.3, 347.
    w = Wires([[0, 0, -length]], [[0, 0, length]], amps)
    b = 2e-7 * amps * length / (r*np.hypot(length, r))
    np.testing.assert_allclose(w([[r, 0, 0]]), [[0, b, 0]], rtol=3e-14)


def test_loop_axis():
    a, amps = 2.3, 450.
    z = np.array([0., .7, -1., 4.])
    b = 2*np.pi*1.e-7*amps*a*a/(a*a+z*z)**1.5
    errors = []
    for n in [1024, 2048]:
        t = TAU*np.arange(n)/n
        p = a*np.stack([np.cos(t), np.sin(t), np.zeros(n)], axis=1)
        w = Wires(p, np.roll(p, -1, axis=0), amps)
        actual = w(np.stack([0*z, 0*z, z], axis=1))
        np.testing.assert_allclose(actual[:, :2], 0., atol=1e-17)
        errors.append(np.max(abs(actual[:, 2]/b-1)))
    assert errors[1] < 1.2e-6
    assert 3.99 < errors[0]/errors[1] < 4.01


def test_known_tori():
    # Continue the circular bend frame for one turn. B_phi = R0 and
    # (B_R,B_z) = omega*R0/R*(-z,R-R0) are solenoidal with exact circles.
    k, omega = 2., .213
    R0 = 1.2*k

    def field(xyz):
        x, y, z = xyz.T
        x = x - 2*R0
        R = np.hypot(x, y)
        return np.stack([-y-omega*z*x/R, x-omega*z*y/R, omega*(R-R0)], axis=1)*(R0/R)[:,None]

    v = np.zeros((10, 3))
    radii = np.linspace(.03, .8, len(v))
    v[:, 0] = radii
    h = TAU*R0/12
    for i in range(12):
        v = advance(lambda l, q: rhs(field, k, 1, l, q), i*h, v, h)
    np.testing.assert_allclose(v[:, 0], radii*np.cos(omega*TAU), atol=2.e-13, rtol=0)
    np.testing.assert_allclose(v[:, 1], radii*np.sin(omega*TAU), atol=2.e-13, rtol=0)
    exact = TAU+radii*np.sin(omega*TAU)/(omega*R0)
    np.testing.assert_allclose(v[:, 2], exact, atol=2.e-13, rtol=0)


def test_map_cardinals():
    grid = nodes(10, 13)
    np.testing.assert_allclose(basis(grid, 10, 13), np.eye(len(grid)), atol=1.e-13)


def test_offset_tube():
    # Translation of a circular rim changes bend volume by area * 2pi * offset.
    class Rigid:
        nr, m, n = 8, 10, 4
        tracks = np.tile(nodes(nr,m), (4*n+1,1,1))

        def weights(self, q):
            return basis(q, self.nr, self.m)

    k = 3.
    theta = np.arange(64)*TAU/64
    radii = np.array([.1, .4])
    centre = np.array([.53, .15])
    rim = centre + radii[:,None,None]*np.stack([np.cos(theta),np.sin(theta)], axis=1)
    area = np.pi*radii**2
    expected = area * (9.6*k + TAU*(1.2*k+centre[0]))
    full, _, _ = volume(Rigid(),k,rim)
    np.testing.assert_allclose(full, expected, rtol=1.e-13)
    phi = flux(lambda xyz: np.broadcast_to([2.,0,0],xyz.shape), k, centre, rim)
    np.testing.assert_allclose(phi, 2*area, rtol=1.e-13)


def test_volume_per_flux_on_unequal_grid():
    s = np.linspace(.1, 1., 19)**2
    # Reference flux 3 Wb. dV/dPhi = 40 (1 - .01 s) m/T.
    out = evaluate(s, 120*s*(1-.005*s), 40*(1-.01*s), 40.)
    for key in ("fit", "difference", "line"):
        np.testing.assert_allclose(out[key], [.5, .9], rtol=0, atol=2.e-11)
