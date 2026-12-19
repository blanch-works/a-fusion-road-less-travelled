"""Dependency markers, including tests whose driver imports Warp during collection.

Keep this inventory outside the archived drivers and byte-checked replay tests.
Keys omit the test_ prefix on file and function names. Parameter variants share
the function's dependencies.
"""
from importlib.util import find_spec
from pathlib import Path

import pytest


# Direct imports, decorated kernels or transitive imports at module scope.
_WARP_IMPORT = {
    "alpha_channel", "dressing_estimate", "lhd_box2d", "lhd_box2d_stage2", "lhd_box2d_t150",
    "multibounce", "multibounce_analysis", "pic1d3v", "spin_push", "t162_marker_balances",
    "t172_cadence_resume", "t175_start", "t191_diag", "t213_diag", "t304_sloshing",
    "t307_alpha_band", "t307_calibrate", "t308_selective", "t311_alpha_dwell", "t316_rotor_ash",
    "t322_charge", "t325_charge_fit", "t336_guide_field", "t338_d_spin_wobble", "t339_collisional",
    "t339_qh_control", "t344_ash_sieve", "t347_straight_throat", "t353_guarded_bends",
    "t354_split_plug", "t357_static_wiggler", "t365_short_bends", "t370_w7x_orbits",
    "t383_bend_alpha_checks", "t384_w7x_synchronised_orbits", "t385_straight_throat_rate",
    "t390_straight_throat_dwell", "t391_linked_mirror_well", "t393_straight_throat_bracket",
    "t394_straight_throat_bracket", "t395_direct_slowing", "t397_linked_mirror_alphas",
    "t398_capped_trace", "t399_capped_trace",  # Both import T-395 at collection.
    "t400_review_checks", "t400_third_step",  # Both import Warp at collection.
}
# Imports in fixtures or drivers used by every test in these modules.
_GPU_MODULES = _WARP_IMPORT | {
    "t184_paired_ions",  # The pair fixture imports lhd_box2d.
    # Their fixtures import t191_start -> t191_diag, which declares Warp kernels.
    "t203_wide_gradient", "t210_density", "t214_ion", "t215_wide_density",
    "fuel_sink_driver", "multibounce_driver", "t185_start", "t186_start", "t191_start",
    "t194_bridge", "t194_checkpoint", "t197_wide", "t198_gradient", "t199_gradient", "t200_replay",
    "t205_slope", "t211_density", "t223_layer", "t229_checkpoint", "t229_split", "t232_prompt",
    "t242_resonance", "t271_gpu", "t276_alpha", "t279_paths", "t286_paths", "t287_electrons",
    "t291_alpha_masks", "t293_orbits", "t297_alpha_te", "t303_broadband", "t306_efield",
    "t309_resonance",
}
_GPU_CASES = {
    "t164_seed_control": {"seed_only"},
    "t168_start_fields": {"reference_solve_cramer_beta0_and_production_tables"},
    "t172_dense_run": {"driver_series_flows_into_real_scorer"},
    "t185_replay": {"pause_during_input_checks"},
    "t242_score": {"mask_matches_solver_on_production_grid"},
    "t382_pocket_fill_recheck": {"signed_turn_and_accessible_rates"},  # T-304 imports T-276
    "t392_pocket_grid": {  # T-364 p1_modules imports T-304, then T-276 and Warp.
        "nested_field_cells_and_unchanged_stations", "uniform_density_optimum_and_split_closure",
        "crossed_grids_cover_each_field_cell_once", "pocket_terms_and_single_entry_charge",
    },
    "alpha_channel_driver": {
        "pause_flag_exits_3_without_output",
    },
    "minority_ql": {
        "a_heavy_ion_on_its_fourth_harmonic_is_kicked_as_the_transit_integral_says",
        "the_two_strong_waves_do_not_move_a_heavy_ion_that_is_on_n3_alone",
    },
    "portable_imports": {
        "pic_exports",
    },
    "runctl": {
        "driver_view_builders_pure_python",
    },
    "t167_start_audit": {
        "capture_prod_configs", "tiny_real_load",
    },
    "t169_start": {
        "prepare_preserves_state_and_requires_hash", "run_box_hooks_precede_first_step",
    },
    "t173_branch_work": {
        "real_cpu_branch_replay",
    },
    "t178_mesh_translation": {
        "fixed_cutoff_keeps_integer_modes",
    },
    "t185_score": {
        "driver_records_can_be_scored",
    },
    "t271_mirror": {
        "transport_coefficients",
    },
    "t298_geometry": {
        "field_transfer_kappa", "strata", "streams_new", "tables_identity",
    },
    "t302_geometry": {
        "d_only_reduce_and_pairing", "slosh_table_scaling",
    },
    "t314_return_transport": {
        "bins_partition_and_streams", "merged_module_builds_on_the_new_circuit",
        "new_module_constants_and_species", "patched_source_new_mode",
        "patched_source_old_mode_changes_only_the_wall_block", "pool_and_strata_on_new_circuit",
        "rate_block_recovers_synthetic_diffusion", "scorer_window_and_x_window",
    },
    "t323_tracer": {
        "rewrite", "rewrite_refuses_twice",
    },
    "t337_ion_leakage": {
        "sn_field_from_flux_differences", "sn_launch_is_real", "sn_qeq_geometry_and_A4",
    },
    "t341_centre_post": {
        "hill_matches_t331",
    },
    "t345_dense_line": {
        "one_row", "tau_and_pitch_regressions",
    },
    "t348_liner_cycle": {
        "gate_a_vacuum", "gate_b_adiabatic", "gate_c_frozen", "gate_d_step_halving_small",
    },
    "t352_pulse_batch": {
        "h1_fixed_temperature_burn_matches_t240",
    },
    "t363_council19_screens": {
        "e3_cx_rate",
    },
    "t366_pocket_fill": {
        "pocket_columns_unchanged_with_rates",
    },
}

# D66. Some archive tests import a withheld script before marker selection.
# Check the local tree explicitly so an installed private copy cannot satisfy it.
_SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
_EXTERNAL_IMPORTS = {
    name for name in (
        "t159_graham_scale", "t337_ion_leakage", "t339_collisional",
        "t388_frank_tandem", "t388_hot_electron_tandem", "t388_pulse_pinch_dipole",
    ) if not (_SCRIPTS / (name + ".py")).is_file()
}
# The capped traces also import local job accounting before marker selection.
if not (_SCRIPTS.parent / "src/opentrap/launch.py").is_file():
    _EXTERNAL_IMPORTS.update({"t398_capped_trace", "t399_capped_trace",
                              "t400_review_checks", "t400_third_step"})
if not (_SCRIPTS / "pb0d_check.py").is_file():
    _EXTERNAL_IMPORTS.update({"pb0d_fast", "exit_price", "heavy_ion_cost"})
_EXTERNAL_DRIVERS = {
    "pb0d": "pb0d_check",
    "t200_inputs": "t200_inputs", "t200_replay": "t200_inputs",
    "t212_mms_flow": "t212_mms_flow", "t222_mms_regime": "t159_graham_scale",
    "t229_checkpoint": "t229_checkpoint", "t242_resonance": "t242_resonance",
    "t303_broadband": "t303_broadband",
}
# T-191 donor files and the T-363 mirror check are module-wide fixtures.
_EXTERNAL_MODULES = {
    "t191_start", "t363_council19_screens",
    "t398_capped_trace", "t399_capped_trace",  # Local launcher and committed briefs.
    "t400_review_checks", "t400_third_step",  # Both import opentrap.launch.
} | _EXTERNAL_IMPORTS | {test for test, driver in _EXTERNAL_DRIVERS.items()
                        if not (_SCRIPTS / (driver + ".py")).is_file()}
# Inputs include the dummy console job, historical Git blobs, prepared archives,
# checkpoint tables, figures and paper extracts missing from the export.
_EXTERNAL_CASES = {
    "t337_ion_leakage": {"table_inputs_match_slough_text", "stage0_reproduces_printed_values"},
    "build_site": {"available_export", "local_render_twice"},  # Needs a private preview receipt.
    "t295_map": {"reused_map_points_match"},  # T-280 cached design units
    "runctl": {
        "dummy_job_protocol_pause_resume_and_fresh", "dummy_job_uses_gpu_flag",
        "root_inventory_frequency_band_options",
    },
    "screen_closed_line_heirs": {
        "flag_off_bit_identical_to_pre_change_engine",
        "flag_off_optimised_point_bit_identical",
    },
    "t194_bridge": {
        "archive",
    },
    "t291_alpha_masks": {
        "sealed_and_identity",
    },
    "t311_alpha_dwell": {
        "host_state_prompt_kills", "kernel_on_cpu_reproduces_black_closed_and_k1",
        "masks_clocks_and_cells", "threshold_tables_on_disk",
    },
    "t323_tracer": {
        "rewrite", "rewrite_refuses_twice",
    },
    "t340_qiu_centring": {
        "figure_and_calibration", "markers_and_origin",
    },
    "t360_plain_tandem": {
        "fractions_from_t350_proxy",
    },
    "t362_helium_debt": {
        "l2_surplus_and_regression",
    },
    "t364_exit_pocket_gate": {
        "w2_row_and_fraction",
    },
    "t369_industry_power_checks": {
        "conventions_and_inner_split", "journal_inputs_and_changes", "net_and_duty_gates",
        "parsed_inputs_and_eq9",
    },
    # The coil set is external. Only the parity check also needs T-261 (h5py).
    "t370_w7x_field": {
        "coil_file_digest_shape_and_columns", "curves_are_closed_coils_of_plausible_size",
        "symmetry_assembly_counts_and_currents", "vectorised_sum_matches_t261",
    },
    "t370_w7x_orbits": {
        "births_are_paired_stratified_and_on_the_shells", "ensemble_selection_whole_pairs_span_xi",
        "full_orbit_start_has_unit_speed_pitch_and_guiding_centre", "s_of_tolerates_missing_records",
    },
    "t381_purge_stock_check": {
        "saved_cycle",
    },
    "t384_w7x_synchronised_orbits": {
        "original_deck_and_two_gc_lists",
    },
    "t385_straight_throat_rate": {
        "physical_interval_and_archived_generator_against_spectral_reference",
    },
    "t386_review4_checks": {
        "saved_full_alpha_energy", "saved_piston_and_pressure_columns",
        "saved_refill_tally_by_incremental_alpha_credit", "two_liner_strokes_and_capped_stress",
    },
    "t387_review5_checks": {
        "corrected_return_and_optimistic_sensitivity", "saved_line_identities_and_work",
        "saved_rf_rows_and_power_balance", "saved_scores_against_archive_and_direct_padding",
        "sharp_leader_is_minimum_over_conditional_entries",
    },
    "t388_hot_electron_tandem": {
        # run() reads the external Scheffel text before any control is scored.
        "bad_control_stops_before_score", "deposit", "fuel_and_ash_balance", "inverse_charge_and_exchange",
    },
    "t388_pulse_pinch_dipole": {
        "replay", "store_boundaries",
    },
}


def pytest_ignore_collect(collection_path):
    # Marker filtering happens after import. A missing optional package must
    # not abort unrelated CPU tests before pytest can apply the selection.
    module = collection_path.stem.removeprefix("test_")
    if module in _EXTERNAL_IMPORTS or (module in _WARP_IMPORT and find_spec("warp") is None):
        return True


def pytest_terminal_summary(terminalreporter):
    if _EXTERNAL_IMPORTS:
        terminalreporter.write_line("Modules missing external dependencies at collection: " +
                                    ", ".join(sorted(_EXTERNAL_IMPORTS)))


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items):
    for item in items:
        module = item.path.stem.removeprefix("test_")
        case = (getattr(item, "originalname", None) or item.name).removeprefix("test_")
        quick_driver = module == "alpha_channel_driver" and "quick_run" in item.fixturenames
        if quick_driver or module in _GPU_MODULES or case in _GPU_CASES.get(module, ()):
            item.add_marker(pytest.mark.gpu)
        pb_balance = module == "zero_d_advanced_fuels" and not (_SCRIPTS / "pb0d_check.py").is_file() and (
            "of" in item.fixturenames or "zd_uninterrupted" in item.fixturenames or
            case in {"pB11_reactivity_matches_repo_model", "run_fresh_starts_over"})
        if pb_balance or module in _EXTERNAL_MODULES or case in _EXTERNAL_CASES.get(module, ()):
            item.add_marker(pytest.mark.external)
