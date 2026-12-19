"""T-302 host module: the T-289 end-cell profile with the dip depth and the plug height as parameters, and the
sloshing-ion bath of notes/t289_end_cell_profile.md section 3 ("Additional baths", rank 2, and the paragraph after
the table). Wraps the sealed T-298 geometry (scripts/t298_geometry.py); with d_b = 1, x = 6 every array is the T-298
one bit for bit (tests/test_t302_geometry.py).

Profile (units of T-289 section 1: r = B/B0 at 5 T, phi = e Phi / T with T = 30 keV). r(z) is unchanged. Potential:
    T -> b   phi = -d_b (5 - r)/4.7
    b -> p   t = (r - .30)/.53, F = 3t^2 - 2t^3 + c t(1-t)^2 + (3 - c - a2) t^2 (1-t)^2, phi = -d_b + (x + d_b) F
    p -> O   phi = x - Q_x (r - .83)^2,   Q_x = 2x/(1.60 - .83)^2   (outer mirror at -x: scaled like the peak)
Join conditions in r (r(z) has dr/dz = 0 at b on both sides with equal d2r/dz2, and is one smooth function through p):
    b: dphi/dr = d_b/4.7 on both sides  ->  (x + d_b) c/.53 = d_b/4.7,  c = .53 d_b/(4.7 (x + d_b))
    p: F'(1) = 0 and d2phi/dr2 = (x + d_b) F''(1)/.53^2 = -2 (x + d_b) a2/.53^2 = -2 Q_x  ->  a2 = Q_x .53^2/(x + d_b)
On [0, 1] F'/(1 - t) is a concave quadratic with end values c and 2 a2, both positive, so the rise is monotone.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

import t298_geometry as G

W_SLOSH = 445.                 # total energy of the sloshing D reference ray, keV (notes/t289 section 3)


def coefficients(db, x):
    """(c, a2, Q_x) of the generalised rise and hill; at d_b = 1, x = 6 the T-298 (C_, A2_, Q_) bit for bit."""
    Qx = (x+x)/(1.60-.83)**2
    c = .53*db/((x+db)*4.7)
    a2 = Qx*.53**2/(x+db)
    return c, a2, Qx


@dataclass(frozen=True)
class ProfileX(G.Profile):
    db: float = 1.
    x: float = 6.

    def phi(self, z):
        z = np.asarray(z, float)
        r = self.r(z)
        L = self.L
        db, x = self.db, self.x
        c, a2, Qx = coefficients(db, x)
        t = (r-.30)/.53
        Fp = 3*t*t-2*t**3+c*t*(1-t)**2+(3-c-a2)*t*t*(1-t)**2
        inner = -db*(5-r)/4.7
        rise = -db+(x+db)*Fp
        hill = x-Qx*(r-.83)**2
        out = np.where(z <= L, inner, np.where(z <= self.z_p, rise, hill))
        far = z > L+self.J
        if np.any(far):
            out = np.where(far, -x-(1.60-r)/1.55, out)
        return out


def rise_slope(db, x, t):
    """dF/dt on the rise (monotone-rise test)."""
    c, a2, _ = coefficients(db, x)
    t = np.asarray(t, float)
    k = 3-c-a2
    return 6*t-6*t*t+c*((1-t)**2-2*t*(1-t))+k*(2*t*(1-t)**2-2*t*t*(1-t))


def full_geometry(name="M", db=1., x=6., refine=1, bin_refine=1):
    """As t298_geometry.full_geometry, with the parameterised potential and exact face values -d_b, x, -x."""
    pr = ProfileX(name, G.case_length(name), db, x)
    n = (128*refine, 64*refine, 64*refine)
    nb = (16*bin_refine, 8*bin_refine, 8*bin_refine)
    z = G._segments([0., pr.z_b, pr.z_p, pr.z_O], n)
    r = pr.r(z)
    ph = pr.phi(z)
    nf = len(z)
    b_face, p_face = n[0], n[0]+n[1]
    r[0], ph[0] = 5., 0.
    r[b_face], ph[b_face] = .30, -db
    r[p_face], ph[p_face] = .83, x
    r[-1], ph[-1] = 1.60, -x
    bin_of = np.concatenate([np.repeat(np.arange(nb[0]), n[0]//nb[0]),
                             nb[0]+np.repeat(np.arange(nb[1]), n[1]//nb[1]),
                             nb[0]+nb[1]+np.repeat(np.arange(nb[2]), n[2]//nb[2])]).astype(np.int32)
    if len(bin_of) != nf-1:
        raise ValueError("bins must align with cells")
    nbins = sum(nb)
    Vp = np.zeros(nbins)
    for m in range(nbins):
        cells = np.nonzero(bin_of == m)[0]
        Vp[m] = G._vp(pr.r, z[cells[0]], z[cells[-1]+1])
    return G.Geometry(name=f"{name}_full", z=z, r=r, phi=ph, r_x=1.60, phi_x=-x, kick=np.ones(nf-1, np.int32),
                      bin_of=bin_of, nbins=nbins, Vp=Vp, full=True, p_face=p_face, b_face=b_face, L=pr.L,
                      meta=dict(case=name, L=pr.L, J=pr.J, z_p=pr.z_p, z_O=pr.z_O, cells=list(n), bins=list(nb),
                                d_b=db, x=x))


def slosh_faces(geom, n=400):
    """Sloshing D bath on the faces of a base-potential M geometry: density (units n0) from the sealed T-300
    orbit-weighted inventory (uniform orbit flux in E_par,p 13-25 keV at W = 445 keV, both signs between the true
    turns, n = .0264 at b), and the isotropic-proxy temperature T_s = 2 (W - e Phi)/3 in keV. Only valid for the
    base potential (d_b = 1, x = 6) and L = 6 m, the geometry T-300 integrates."""
    import t300_veto_check as V
    if geom.meta.get("case") != "M" or geom.meta.get("d_b", 1.) != 1. or geom.meta.get("x", 6.) != 6.:
        raise ValueError("the T-300 inventory is for the base M potential only")
    dens = np.array([V.slosh_at(float(zz), n)["n"] for zz in geom.z])
    kin = W_SLOSH-G.T_KEV*np.asarray(geom.phi, float)
    Ts = 2*kin/3
    return dens, Ts


def slosh_q(Ts):
    """q_s per test species per face: q^2 = (m_D / m_test)(T / T_s) (notes/t289 section 4.1, bath j = sloshing D)."""
    return np.array([np.sqrt(G.MASS["D"]/G.MASS[s]*G.T_KEV/np.asarray(Ts, float)) for s in G.SPECIES])


def slosh_mass_factor():
    """(1 + m_test / m_D) per test species: the drag factor A_j = (1 + m/m_j) q_j^2 C_j."""
    return np.array([1+G.MASS[s]/G.MASS["D"] for s in G.SPECIES])
