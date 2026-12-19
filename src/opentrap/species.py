"""Physical constants, nuclear/integer mass modes, and plasma species definitions.

Explicitly separates the two thermal-speed conventions used across mirror papers:
- Single-axis / Qin & Fisch (2026) convention: ``v_t = sqrt(T / m)``
- Most-probable / Mesa Dame (2025) / Fried-Conte Z convention: ``v_th = sqrt(2 T / m)``

And explicitly separates mass conventions:
- ``mass_mode="integer"``: integer atomic mass numbers times AMU (for exact
  reproduction of Qin & Fisch 2026 and Mesa Dame 2025 benchmarks).
- ``mass_mode="real"``: bare nuclear masses (CODATA/AME2020) for reactor scans
  where real mass defects (e.g. ``2 Omega_alpha = 1.006897 Omega_p``,
  ``Omega_alpha / Omega_B = 1.100242``) control harmonic separation.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Literal

# CODATA 2018 / SI fundamental constants
E_CHARGE: float = 1.602176634e-19        # C
EPS0: float = 8.8541878128e-12           # F / m
MU0: float = 1.25663706212e-6            # H / m
C_LIGHT: float = 2.99792458e8            # m / s
AMU: float = 1.66053906660e-27           # kg (unified atomic mass unit u)
M_ELECTRON: float = 9.1093837015e-31     # kg
M_PROTON_REAL: float = 1.67262192369e-27 # kg (1.007276466621 u)

MassMode = Literal["integer", "integer_mp", "real"]

# Bare nuclear masses in unified atomic mass units (u):
# atomic mass minus Z * m_e (electron binding energy < 1e-6 u, negligible at 1e-6).
_ME_IN_U: float = M_ELECTRON / AMU

REAL_NUCLEAR_MASS_U: dict[str, float] = {
    "e": _ME_IN_U,
    "p": 1.007276466621,
    "H": 1.007276466621,
    "D": 2.013553212745,
    "T": 3.01550071621,
    "He3": 3.014932247175,
    "alpha": 4.001506179127,
    "He4": 4.001506179127,
    "B11": 11.009305167 - 5.0 * _ME_IN_U,  # 11.006562267 u -> Omega_B/Omega_p = 0.457580
    # heavy ions with a few electrons left (atomic mass minus the electrons removed): their fourth harmonic
    # lies inside the n = 3 alpha-harmonic wave of the mirror cases (stage3a_s6a_alpha_channel.md, section 3.8)
    "Xe136q51": 135.907214484 - 51.0 * _ME_IN_U,
    "W184q69": 183.95093092 - 69.0 * _ME_IN_U,
}

INTEGER_MASS_NUMBER: dict[str, float] = {
    "e": _ME_IN_U,
    "p": 1.0,
    "H": 1.0,
    "D": 2.0,
    "T": 3.0,
    "He3": 3.0,
    "alpha": 4.0,
    "He4": 4.0,
    "B11": 11.0,
    "Xe136q51": 136.0,
    "W184q69": 184.0,
}

DEFAULT_CHARGE_Z: dict[str, int] = {
    "e": -1,
    "p": 1,
    "H": 1,
    "D": 1,
    "T": 1,
    "He3": 2,
    "alpha": 2,
    "He4": 2,
    "B11": 5,
    "Xe136q51": 51,
    "W184q69": 69,
}


def species_mass_kg(symbol: str, mass_mode: MassMode = "real") -> float:
    """Return species mass in kg under the requested mass convention.

    Parameters
    ----------
    symbol : str
        Canonical species key: ``'e'``, ``'p'``, ``'D'``, ``'T'``, ``'alpha'``, ``'B11'``.
    mass_mode : {'integer', 'integer_mp', 'real'}
        - ``'real'``: bare nuclear masses (AME2020/CODATA).
        - ``'integer'``: ``A * AMU`` for ions (Qin & Fisch 2026 convention: ``m_p = u``).
        - ``'integer_mp'``: ``A * M_PROTON_REAL`` for ions (Mesa Dame 2025 Table 1 convention,
          where ``m_e / m_p = 1 / 1836.15``).
    """
    if symbol == "e":
        return M_ELECTRON
    if mass_mode == "real":
        if symbol not in REAL_NUCLEAR_MASS_U:
            raise ValueError(f"Unknown species symbol {symbol!r}")
        return REAL_NUCLEAR_MASS_U[symbol] * AMU
    if mass_mode == "integer":
        if symbol not in INTEGER_MASS_NUMBER:
            raise ValueError(f"Unknown species symbol {symbol!r}")
        return INTEGER_MASS_NUMBER[symbol] * AMU
    if mass_mode == "integer_mp":
        if symbol not in INTEGER_MASS_NUMBER:
            raise ValueError(f"Unknown species symbol {symbol!r}")
        return INTEGER_MASS_NUMBER[symbol] * M_PROTON_REAL
    raise ValueError(f"Unknown mass_mode {mass_mode!r}; expected 'integer', 'integer_mp', or 'real'.")


def ev_to_joule(energy_eV: float) -> float:
    """Convert energy or temperature from eV to Joules."""
    return energy_eV * E_CHARGE


def joule_to_ev(energy_J: float) -> float:
    """Convert energy or temperature from Joules to eV."""
    return energy_J / E_CHARGE


def v_t_single(T_eV: float, mass_kg: float) -> float:
    """Single-axis thermal speed ``v_t = sqrt(T / m)`` (Qin & Fisch / Stix convention)."""
    return math.sqrt(T_eV * E_CHARGE / mass_kg)


def v_th_2T(T_eV: float, mass_kg: float) -> float:
    """Most-probable thermal speed ``v_th = sqrt(2 T / m)`` (Mesa Dame / Fried-Conte Z convention)."""
    return math.sqrt(2.0 * T_eV * E_CHARGE / mass_kg)


def speed_from_energy_eV(E_eV: float, mass_kg: float) -> float:
    """Non-relativistic particle speed ``v = sqrt(2 E / m)`` from kinetic energy in eV."""
    return math.sqrt(2.0 * E_eV * E_CHARGE / mass_kg)


@dataclass(frozen=True)
class Species:
    """Single plasma species with explicit charge, mass, density, and temperature."""

    name: str
    Z: int
    mass: float           # kg
    density: float        # m^-3
    T_eV: float = 0.0     # eV (for thermal/Maxwellian species; 0 for cold ring)
    role: Literal["thermal", "cold_electron", "energetic"] = "thermal"

    @property
    def charge(self) -> float:
        """Signed charge in Coulombs."""
        return self.Z * E_CHARGE

    @property
    def omega_p(self) -> float:
        """Plasma frequency ``omega_ps = sqrt(n_s q_s^2 / (eps0 m_s))`` [rad/s]."""
        return math.sqrt(self.density * (self.charge ** 2) / (EPS0 * self.mass))

    @property
    def omega_p2(self) -> float:
        """Squared plasma frequency ``omega_ps^2`` [rad^2/s^2]."""
        return self.density * (self.charge ** 2) / (EPS0 * self.mass)

    def omega_c(self, B0: float, signed: bool = False) -> float:
        """Cyclotron frequency ``Omega_s = |q_s| B0 / m_s`` (or signed ``q_s B0 / m_s``) [rad/s]."""
        q = self.charge if signed else abs(self.charge)
        return q * B0 / self.mass

    @property
    def v_t(self) -> float:
        """Qin & Fisch single-axis thermal speed ``sqrt(T / m)`` [m/s]."""
        return v_t_single(self.T_eV, self.mass)

    @property
    def v_th(self) -> float:
        """Mesa Dame / Fried-Conte thermal speed ``sqrt(2 T / m)`` [m/s]."""
        return v_th_2T(self.T_eV, self.mass)

    def rho_t(self, B0: float) -> float:
        """Thermal Larmor radius using ``v_t = sqrt(T / m)`` (Qin & Fisch ``b_s = k_perp^2 rho_t^2``)."""
        return self.v_t / self.omega_c(B0)

    def rho_th(self, B0: float) -> float:
        """Thermal Larmor radius using ``v_th = sqrt(2 T / m)``."""
        return self.v_th / self.omega_c(B0)

    def lambda_D(self) -> float:
        """Debye length ``lambda_Ds = v_t / omega_ps = sqrt(eps0 T / (n q^2))`` [m]."""
        if self.T_eV <= 0.0:
            return 0.0
        return self.v_t / self.omega_p

    def b_param(self, k_perp: float, B0: float) -> float:
        """Dimensionless FLR parameter ``b_s = k_perp^2 v_t^2 / Omega_s^2 = (k_perp rho_t)^2``."""
        r = self.rho_t(B0)
        return (k_perp * r) ** 2


def make_species(
    symbol: str,
    density: float,
    T_eV: float = 0.0,
    *,
    mass_mode: MassMode = "real",
    role: Literal["thermal", "cold_electron", "energetic"] = "thermal",
    name: str | None = None,
) -> Species:
    """Convenience constructor for standard fusion species."""
    if symbol not in DEFAULT_CHARGE_Z:
        raise ValueError(f"Unknown species symbol {symbol!r}")
    return Species(
        name=name or symbol,
        Z=DEFAULT_CHARGE_Z[symbol],
        mass=species_mass_kg(symbol, mass_mode=mass_mode),
        density=density,
        T_eV=T_eV,
        role=role,
    )


def check_quasineutrality(species_list: list[Species], rtol: float = 1e-10) -> float:
    """Return relative charge imbalance ``|sum Z_s n_s| / sum |Z_s| n_s``."""
    net = sum(s.Z * s.density for s in species_list)
    scale = sum(abs(s.Z) * s.density for s in species_list)
    if scale == 0.0:
        return 0.0
    imbalance = abs(net) / scale
    if imbalance > rtol:
        raise ValueError(
            f"Quasineutrality violated: net charge / total = {imbalance:.3e} > {rtol:.1e}"
        )
    return imbalance


def plasma_beta(species_list: list[Species], B0: float) -> float:
    """Total thermal plasma beta ``sum_s n_s T_s / (B0^2 / (2 mu0))`` (excludes zero-T species)."""
    p_tot = sum(s.density * ev_to_joule(s.T_eV) for s in species_list if s.T_eV > 0.0)
    p_mag = (B0 ** 2) / (2.0 * MU0)
    return p_tot / p_mag
