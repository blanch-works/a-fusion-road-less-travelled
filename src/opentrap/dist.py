"""Canonical gyrotropic velocity distribution contract (``f(v_perp, v_par)``).

This module defines the shared distribution seam used across Stage 1 (electrostatic
dispersion, semi-analytic mirror slowing-down) and Stage 2 (2D Fokker-Planck,
quasilinear diffusion, and Warp PIC):

Normalization convention:
    Every distribution represents a probability density normalized to unity in 3D
    velocity space:
        ``integral_0^inf (2 pi v_perp dv_perp) integral_{-inf}^{inf} dv_par f(v_perp, v_par) = 1``
    Physical phase-space density is ``n_s * f(v_perp, v_par)`` where ``n_s = species.density``.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Literal
import numpy as np

from .species import E_CHARGE, speed_from_energy_eV

BirthSpectrumKind = Literal["delta_2p9", "flat_secondary", "end_peaked"]


@dataclass(frozen=True)
class ColdRingDistribution:
    """Monoenergetic perpendicular ring ``f(v_perp, v_par) = delta(v_perp - v_h0)/(2 pi v_h0) * delta(v_par)``.

    Matches Qin & Fisch (2026) Eq. (1) exactly.
    """

    v_h0: float  # m / s

    @classmethod
    def from_energy_eV(cls, E_eV: float, mass_kg: float) -> "ColdRingDistribution":
        return cls(v_h0=speed_from_energy_eV(E_eV, mass_kg))

    def mean_energy_eV(self, mass_kg: float) -> float:
        return 0.5 * mass_kg * (self.v_h0 ** 2) / E_CHARGE


@dataclass(frozen=True)
class SeparableGaussianRing:
    """Gaussian perpendicular ring x Maxwellian parallel distribution.

    ``f_perp(v_perp) proportional to exp(-(v_perp - v_h0)^2 / (2 sigma_perp^2))`` on ``[0, v_max]``,
    normalized so ``integral 2 pi v_perp f_perp(v_perp) dv_perp = 1``;
    ``f_par(v_par) = (1 / (sqrt(pi) v_th_par)) exp(-v_par^2 / v_th_par^2)``.

    Used for direct comparison against Fable 5.2's Round-3 checks and as an exact
    analytic-``v_par`` verification target for the general 2D ``GyrotropicGrid`` integrator.
    """

    v_h0: float          # ring center speed [m/s]
    sigma_perp: float    # perpendicular Gaussian width [m/s] (e.g. 0.25 * v_h0)
    v_th_par: float      # parallel Maxwellian thermal speed sqrt(2 T_par / m) [m/s]
    n_perp: int = 320
    n_sigma_cut: float = 6.0

    @classmethod
    def from_energy_and_spreads(
        cls,
        E_eV: float,
        mass_kg: float,
        perp_frac: float,
        par_frac: float,
        n_perp: int = 320,
        match_mean_energy: bool = False,
    ) -> "SeparableGaussianRing":
        """Construct from nominal ring energy ``E_eV`` and fractional spreads ``sigma_perp/v_h0``, ``v_th_par/v_h0``.

        Note: with ``match_mean_energy=False`` (default, matching Fable 5.2 Round-3 convention),
        ``v_h0 = sqrt(2 E_eV / m)``, so the cylindrical spread raises ``<E>/E_eV ≈ 1 + 3*perp_frac^2 + 0.5*par_frac^2``
        (e.g. ~3.81 MeV for E_eV=2.9 MeV, 25%/50%). Pass ``match_mean_energy=True`` to rescale ``v_h0``
        so the actual mean kinetic energy equals ``E_eV``.
        """
        v_h0 = speed_from_energy_eV(E_eV, mass_kg)
        if match_mean_energy:
            # First-order exact scale + one refinement step using actual quadrature moments
            scale = math.sqrt(1.0 + 3.0 * (perp_frac ** 2) + 0.5 * (par_frac ** 2))
            v_try = v_h0 / scale
            cand = cls(v_h0=v_try, sigma_perp=perp_frac * v_try, v_th_par=par_frac * v_try, n_perp=n_perp)
            vp, wp, fp = cand.perp_grid_and_weights()
            v2_mean = float(np.sum(2.0 * math.pi * (vp ** 3) * wp * fp)) + 0.5 * (cand.v_th_par ** 2)
            v_h0 = v_try * math.sqrt((v_h0 ** 2) / v2_mean)
        return cls(
            v_h0=v_h0,
            sigma_perp=perp_frac * v_h0,
            v_th_par=par_frac * v_h0,
            n_perp=n_perp,
        )

    def mean_energy_eV(self, mass_kg: float) -> float:
        """Exact mean kinetic energy ``0.5 m (<v_perp^2> + <v_par^2>)`` [eV]."""
        vp, wp, fp = self.perp_grid_and_weights()
        vperp2 = float(np.sum(2.0 * math.pi * (vp ** 3) * wp * fp))
        vpar2 = 0.5 * (self.v_th_par ** 2)
        return 0.5 * mass_kg * (vperp2 + vpar2) / E_CHARGE

    def perp_grid_and_weights(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return ``(v_perp, dv_weights, f_perp)`` with ``sum(2 pi v_perp * dv_weights * f_perp) = 1``."""
        v_lo = max(0.0, self.v_h0 - self.n_sigma_cut * self.sigma_perp)
        v_hi = self.v_h0 + self.n_sigma_cut * self.sigma_perp
        # Gauss-Legendre on [v_lo, v_hi] gives spectral accuracy for smooth Gaussian integrands
        nodes, weights = np.polynomial.legendre.leggauss(self.n_perp)
        v_perp = 0.5 * (v_hi - v_lo) * nodes + 0.5 * (v_hi + v_lo)
        dv_w = 0.5 * (v_hi - v_lo) * weights
        raw = np.exp(-0.5 * ((v_perp - self.v_h0) / self.sigma_perp) ** 2)
        norm = float(np.sum(2.0 * math.pi * v_perp * dv_w * raw))
        f_perp = raw / norm
        return v_perp, dv_w, f_perp

    def to_grid(self, n_par: int = 241, n_par_sigma: float = 6.0) -> "GyrotropicGrid":
        """Materialize on a 2D ``GyrotropicGrid`` for cross-checking."""
        v_perp, w_perp, f_perp = self.perp_grid_and_weights()
        v_par_max = n_par_sigma * self.v_th_par
        v_par = np.linspace(-v_par_max, v_par_max, n_par, dtype=np.float64)
        f_par = (1.0 / (math.sqrt(math.pi) * self.v_th_par)) * np.exp(-((v_par / self.v_th_par) ** 2))
        f_2d = np.outer(f_perp, f_par)
        return GyrotropicGrid(
            v_perp=v_perp,
            v_par=v_par,
            f=f_2d,
            w_perp=w_perp,
            label=f"GaussianRing(perp={self.sigma_perp/self.v_h0:.2f},par={self.v_th_par/self.v_h0:.2f})",
        )


def _trapezoid_weights(grid: np.ndarray) -> np.ndarray:
    """Composite trapezoidal quadrature weights on a strictly increasing 1D grid."""
    w = np.empty_like(grid, dtype=np.float64)
    w[0] = 0.5 * (grid[1] - grid[0])
    w[-1] = 0.5 * (grid[-1] - grid[-2])
    w[1:-1] = 0.5 * (grid[2:] - grid[:-2])
    return w


@dataclass
class GyrotropicGrid:
    """Canonical tabulated 2D gyrotropic distribution ``f(v_perp, v_par)``.

    Attributes
    ----------
    v_perp : ndarray, shape ``(N_perp,)``
        Perpendicular speed grid ``>= 0`` [m/s].
    v_par : ndarray, shape ``(N_par,)``
        Parallel velocity grid (strictly increasing, typically symmetric around 0) [m/s].
    f : ndarray, shape ``(N_perp, N_par)``
        Normalized probability density ``[m^-3 s^3]`` such that
        ``sum_{i,j} (2 pi v_perp[i] w_perp[i] w_par[j] f[i, j]) = 1``.
    w_perp : ndarray, shape ``(N_perp,)``, optional
        Quadrature weights in ``v_perp`` (defaults to trapezoidal weights).
    w_par : ndarray, shape ``(N_par,)``, optional
        Quadrature weights in ``v_par`` (defaults to trapezoidal weights).
    """

    v_perp: np.ndarray
    v_par: np.ndarray
    f: np.ndarray
    w_perp: np.ndarray | None = None
    w_par: np.ndarray | None = None
    label: str = "tabulated"

    def __post_init__(self) -> None:
        self.v_perp = np.asarray(self.v_perp, dtype=np.float64)
        self.v_par = np.asarray(self.v_par, dtype=np.float64)
        self.f = np.asarray(self.f, dtype=np.float64)
        if self.f.shape != (self.v_perp.size, self.v_par.size):
            raise ValueError(
                f"f shape {self.f.shape} does not match ({self.v_perp.size}, {self.v_par.size})"
            )
        if self.w_perp is None:
            self.w_perp = _trapezoid_weights(self.v_perp)
        else:
            self.w_perp = np.asarray(self.w_perp, dtype=np.float64)
        if self.w_par is None:
            self.w_par = _trapezoid_weights(self.v_par)
        else:
            self.w_par = np.asarray(self.w_par, dtype=np.float64)

    def norm(self) -> float:
        """Compute ``integral d^3v f = sum(2 pi v_perp w_perp w_par f)``."""
        vol = (2.0 * math.pi * self.v_perp * self.w_perp)[:, None] * self.w_par[None, :]
        return float(np.sum(vol * self.f))

    def normalize_(self) -> "GyrotropicGrid":
        """Normalize ``f`` in place so ``self.norm() == 1.0``."""
        n = self.norm()
        if n <= 0.0:
            raise ValueError("Cannot normalize distribution with non-positive integral.")
        self.f = self.f / n
        return self

    def df_dvpar(self) -> np.ndarray:
        """Second-order finite-difference derivative ``df / dv_par`` along axis 1."""
        return np.gradient(self.f, self.v_par, axis=1, edge_order=2)

    def moments(self, mass_kg: float) -> dict[str, float]:
        """Return normalization, ``<v_perp^2>``, ``<v_par^2>``, and mean energy [eV]."""
        vol = (2.0 * math.pi * self.v_perp * self.w_perp)[:, None] * self.w_par[None, :]
        norm = float(np.sum(vol * self.f))
        vperp2 = float(np.sum(vol * (self.v_perp[:, None] ** 2) * self.f)) / norm
        vpar2 = float(np.sum(vol * (self.v_par[None, :] ** 2) * self.f)) / norm
        e_mean_eV = 0.5 * mass_kg * (vperp2 + vpar2) / E_CHARGE
        return {
            "norm": norm,
            "v_perp2": vperp2,
            "v_par2": vpar2,
            "E_perp_eV": 0.5 * mass_kg * vperp2 / E_CHARGE,
            "E_par_eV": 0.5 * mass_kg * vpar2 / E_CHARGE,
            "E_mean_eV": e_mean_eV,
            "anisotropy_ratio": vperp2 / max(2.0 * vpar2, 1e-30),  # T_perp / T_par
        }

    @classmethod
    def maxwellian(
        cls,
        T_eV: float,
        mass_kg: float,
        n_perp: int = 160,
        n_par: int = 241,
        n_vth: float = 6.0,
    ) -> "GyrotropicGrid":
        """Construct an isotropic Maxwellian on ``GyrotropicGrid`` (for integrator tests)."""
        v_th = math.sqrt(2.0 * T_eV * E_CHARGE / mass_kg)
        nodes, weights = np.polynomial.legendre.leggauss(n_perp)
        v_max = n_vth * v_th
        v_perp = 0.5 * v_max * (nodes + 1.0)
        w_perp = 0.5 * v_max * weights
        v_par = np.linspace(-v_max, v_max, n_par, dtype=np.float64)
        v2 = v_perp[:, None] ** 2 + v_par[None, :] ** 2
        f = (1.0 / (math.pi ** 1.5 * v_th ** 3)) * np.exp(-v2 / (v_th ** 2))
        grid = cls(v_perp=v_perp, v_par=v_par, f=f, w_perp=w_perp, label=f"Maxwellian({T_eV}eV)")
        return grid

    @classmethod
    def from_spherical_xm(
        cls,
        x_grid: np.ndarray,
        mu_grid: np.ndarray,
        f_xm: np.ndarray,
        v_ref: float,
        n_perp: int = 180,
        n_par: int = 241,
        label: str = "mirror_falpha",
    ) -> "GyrotropicGrid":
        """Map a spherical ``(x = v / v_ref, mu = v_par / v)`` distribution onto ``(v_perp, v_par)``.

        Preserves exact 3D phase-space density ``f(v_perp, v_par) = f_xm(x, mu) / v_ref^3``
        via bilinear interpolation inside ``[x_min, x_max] x [-mu_max, mu_max]`` and zero
        outside the trapped/modeled domain, then renormalizes strictly to unity.
        """
        from scipy.interpolate import RegularGridInterpolator

        x_grid = np.asarray(x_grid, dtype=np.float64)
        mu_grid = np.asarray(mu_grid, dtype=np.float64)
        f_xm = np.asarray(f_xm, dtype=np.float64)

        interp = RegularGridInterpolator(
            (x_grid, mu_grid),
            f_xm,
            method="linear",
            bounds_error=False,
            fill_value=0.0,
        )

        v_max = float(x_grid[-1]) * v_ref
        mu_max = float(np.max(np.abs(mu_grid)))
        # Extend slightly beyond mu_max * v_max in v_par so boundary drop is cleanly resolved
        v_par_max = min(v_max, 1.05 * mu_max * v_max)
        # Use Gauss-Legendre in v_perp for high-accuracy Bessel quadrature
        nodes, weights = np.polynomial.legendre.leggauss(n_perp)
        v_perp = 0.5 * v_max * (nodes + 1.0)
        w_perp = 0.5 * v_max * weights
        v_par = np.linspace(-v_par_max, v_par_max, n_par, dtype=np.float64)

        VP, VZ = np.meshgrid(v_perp, v_par, indexing="ij")
        V = np.hypot(VP, VZ)
        X = V / v_ref
        MU = np.where(V > 0.0, VZ / np.maximum(V, 1e-30), 0.0)
        pts = np.stack([X.ravel(), MU.ravel()], axis=-1)
        f_vals = interp(pts).reshape(VP.shape)
        f_vals = np.maximum(f_vals, 0.0)
        grid = cls(v_perp=v_perp, v_par=v_par, f=f_vals, w_perp=w_perp, label=label)
        grid.normalize_()
        return grid


def pb11_birth_spectrum(
    E_MeV: np.ndarray,
    kind: BirthSpectrumKind = "delta_2p9",
) -> np.ndarray:
    """Return normalized p-B11 alpha birth energy PDF ``p(E) [MeV^-1]`` on ``E_MeV``.

    Implements the three N-14 sensitivity spectra (all normalized so ``integral p(E) dE = 1``
    with mean energy ~2.90 MeV = 8.7 MeV / 3):
    - ``'delta_2p9'``: narrow Gaussian proxy for delta shell at 2.90 MeV (sigma = 0.04 MeV;
      exact delta handled analytically when needed).
    - ``'flat_secondary'``: sequential ``8Be*(2+, 3.03 MeV)`` picture — 1/3 primary near
      3.95 MeV (sigma 0.35 MeV) + 2/3 flat continuum over [0.25, 4.50] MeV (mean = 2.90 MeV).
    - ``'end_peaked'``: Stave et al. (2011)-like two-high-energy alpha picture — 1/3 primary
      near 3.95 MeV + 2/3 end-peaked (beta-like U-shape on [0.25, 4.50] MeV, mean = 2.90 MeV).
    """
    E = np.asarray(E_MeV, dtype=np.float64)
    if kind == "delta_2p9":
        sigma = 0.04
        pdf = np.exp(-0.5 * ((E - 2.90) / sigma) ** 2)
    elif kind == "flat_secondary":
        # Primary: mean 3.95 MeV (weight 1/3); Secondary flat on [0.25, 4.50] has mean 2.375 MeV.
        # Combined mean: (1/3)*3.95 + (2/3)*2.375 = 2.900 MeV exactly!
        prim = np.exp(-0.5 * ((E - 3.95) / 0.35) ** 2)
        prim /= np.trapezoid(prim, E)
        # Smooth box over [0.25, 4.50] MeV using sharp tanh edges (width 0.08 MeV)
        sec = 0.5 * (np.tanh((E - 0.25) / 0.08) - np.tanh((E - 4.50) / 0.08))
        sec = np.maximum(sec, 0.0)
        sec /= np.trapezoid(sec, E)
        pdf = (1.0 / 3.0) * prim + (2.0 / 3.0) * sec
    elif kind == "end_peaked":
        # Stave-like: 1/3 primary near 3.95 MeV + 2/3 symmetric U-shaped secondary on [0.25, 4.50]
        # peaking near ~0.6 MeV and ~4.15 MeV (still exact mean 2.375 MeV -> total mean 2.900 MeV!).
        prim = np.exp(-0.5 * ((E - 3.95) / 0.35) ** 2)
        prim /= np.trapezoid(prim, E)
        mid = 2.375
        half = 2.125
        u = (E - mid) / half
        in_band = 0.5 * (np.tanh((E - 0.25) / 0.08) - np.tanh((E - 4.50) / 0.08))
        # Symmetric U-shape 0.25 + 1.5 * u^2 (peaked near both ends of secondary band)
        sec = np.maximum(in_band, 0.0) * (0.25 + 1.5 * np.minimum(u * u, 1.0))
        sec /= np.trapezoid(sec, E)
        pdf = (1.0 / 3.0) * prim + (2.0 / 3.0) * sec
    else:
        raise ValueError(f"Unknown birth spectrum kind {kind!r}")

    area = float(np.trapezoid(pdf, E))
    if area <= 0.0:
        raise ValueError("Birth spectrum grid does not cover the support of the distribution.")
    return pdf / area
