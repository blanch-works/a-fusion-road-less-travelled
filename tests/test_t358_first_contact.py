"""T-358 stage 0 controls (spec section 2.2): collision-only axial loss, pure perpendicular removal, refinement."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t358_first_contact as F  # noqa: E402


def test_perp_removal_two_face():
    frac, kpar = F.perp_removal(400.)
    assert abs(frac-.6753) < .001 and abs(kpar-371.08) < .05
    assert abs(F.perp_removal(400., dict(F.MASK, phi_kV=0.))[0]-.6838) < .001     # zero plug, verdict 13


def test_contact_off_reproduces_t297_and_refines():
    a, b = F.control(30., 160), F.control(30., 320)
    assert abs(a-.275) < .025 and abs(b-.275) < .025
    assert abs(a-b) <= .015


def test_contact_raises_score_and_escape_mask():
    u, xf, xi = F.grid(80, 80)
    esc, sc = F.exit_scores(u, xi)
    line = dict(w=2.8122, g=2.73e-4, kpar=3.254)
    hit = F.contact([line], u, xf, xi, 30., .5)
    assert hit.any()
    h0 = F.solve(u, xf, xi, 30., .5, np.zeros_like(hit), sc[:1], esc)[0]
    h1 = F.solve(u, xf, xi, 30., .5, hit, sc[:1], esc & ~hit)[0]
    assert F.birth_score(u, h1) >= F.birth_score(u, h0) and np.all((h1 >= -1e-12) & (h1 <= 1+1e-12))
    assert F.escapes(np.array([380.]), np.array([20.])).all() and not F.escapes(np.array([350.]), np.array([5.])).any()
