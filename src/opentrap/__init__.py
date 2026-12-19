"""Open-Trap Moonshot Lab — Stage 1 electrostatic kinetic dispersion & mirror verification suite."""

from .disp_em import ElectromagneticDispersion, EMRootResult
from .disp_es import DispersionSpecies, ElectrostaticDispersion, RootResult
from .dist import ColdRingDistribution, GyrotropicGrid, SeparableGaussianRing, pb11_birth_spectrum
from .falpha_semi import (
    BackgroundCollisionalSpecies,
    LegendreEigenResult,
    MirrorFAlphaResult,
    asymptotic_Z_perp_eq8,
    mesa_dame_dt_backgrounds,
    mesa_dame_pb11_backgrounds,
    mesa_dame_table1_coefficients,
    mesa_dame_wkb_lambda0,
    rosenbluth_eq7_coeffs,
    solve_dirichlet_legendre,
    solve_mirror_falpha,
)
from .mirror_checks import (
    AxialLineAverageResult,
    CyclotronLayer,
    QL1DResult,
    analytic_bessel_lobe_plateau,
    compute_axial_layer_absorption,
    compute_axial_line_averaged_growth,
    list_axial_cyclotron_layers,
    rotation_coriolis_detuning,
    run_ql_1d_bessel_diffusion,
)
from .scan import (
    ScanCandidate,
    build_pb11_reactor_entries,
    classify_coherent_mode,
    classify_g4_mode,
    coherent_species_shares,
    evaluate_g4_gate,
    find_best_unstable_root_near_harmonic,
    ochs_merit_proxy,
    sweep_kpar_electron_hazard,
)
from .species import (
    AMU,
    C_LIGHT,
    E_CHARGE,
    EPS0,
    M_ELECTRON,
    M_PROTON_REAL,
    MU0,
    Species,
    check_quasineutrality,
    ev_to_joule,
    joule_to_ev,
    make_species,
    plasma_beta,
    species_mass_kg,
    speed_from_energy_eV,
    v_t_single,
    v_th_2T,
)
from .specfun import (
    bessel_j_and_dj2,
    bessel_jn_range,
    cauchy_pwlinear,
    gamma_n,
    gamma_n_table,
    one_plus_zeta_Z,
    plasma_Z,
    plasma_Z_prime,
)

__all__ = [
    "AMU",
    "C_LIGHT",
    "E_CHARGE",
    "EPS0",
    "M_ELECTRON",
    "M_PROTON_REAL",
    "MU0",
    "Species",
    "make_species",
    "species_mass_kg",
    "check_quasineutrality",
    "plasma_beta",
    "ev_to_joule",
    "joule_to_ev",
    "v_t_single",
    "v_th_2T",
    "speed_from_energy_eV",
    "plasma_Z",
    "plasma_Z_prime",
    "one_plus_zeta_Z",
    "gamma_n",
    "gamma_n_table",
    "bessel_j_and_dj2",
    "bessel_jn_range",
    "cauchy_pwlinear",
    "ColdRingDistribution",
    "SeparableGaussianRing",
    "GyrotropicGrid",
    "pb11_birth_spectrum",
    "DispersionSpecies",
    "ElectrostaticDispersion",
    "ElectromagneticDispersion",
    "RootResult",
    "EMRootResult",
    "PICConfig",
    "PICSpeciesSpec",
    "PICResult",
    "default_device",
    "run_pic1d3v",
    "LegendreEigenResult",
    "BackgroundCollisionalSpecies",
    "MirrorFAlphaResult",
    "solve_dirichlet_legendre",
    "mesa_dame_wkb_lambda0",
    "mesa_dame_table1_coefficients",
    "mesa_dame_pb11_backgrounds",
    "mesa_dame_dt_backgrounds",
    "asymptotic_Z_perp_eq8",
    "rosenbluth_eq7_coeffs",
    "solve_mirror_falpha",
    "QL1DResult",
    "CyclotronLayer",
    "AxialLineAverageResult",
    "analytic_bessel_lobe_plateau",
    "run_ql_1d_bessel_diffusion",
    "list_axial_cyclotron_layers",
    "compute_axial_layer_absorption",
    "compute_axial_line_averaged_growth",
    "rotation_coriolis_detuning",
    "ScanCandidate",
    "ochs_merit_proxy",
    "coherent_species_shares",
    "classify_g4_mode",
    "build_pb11_reactor_entries",
    "find_best_unstable_root_near_harmonic",
    "sweep_kpar_electron_hazard",
]


def __getattr__(name):
    """Keep Warp optional until a caller requests the PIC interface."""
    if name in {"PICConfig", "PICResult", "PICSpeciesSpec", "default_device", "run_pic1d3v"}:
        from . import pic1d3v

        value = getattr(pic1d3v, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
