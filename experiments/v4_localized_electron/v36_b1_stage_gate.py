"""Aggregate the fixed V4-002 V3.6 B=1 revalidation evidence."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
FULL = HERE / "v4_002_exact_v36_b1"
HALF = HERE / "v4_002_exact_v36_b1_dt_half"


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    digest.update(path.read_bytes())
    return digest.hexdigest()


def main() -> None:
    rest = load(FULL / "rest_gate.json")
    cache = load(FULL / "tangent_consistency_final.json")
    cache_half = load(HALF / "tangent_consistency_final.json")
    reach = load(FULL / "reach_10cycles_final.json")
    reach_half = load(HALF / "reach_10cycles_final.json")
    spectrum = load(FULL / "full_spectrum_screen.json")
    spectrum_half = load(HALF / "full_spectrum_screen.json")
    zero_chi = load(FULL / "reach_10cycles_zero_chi_control.json")
    kinetic_rescaled = load(
        FULL / "reach_10cycles_kinetic_rescaled_control.json")

    leakage_ratio = (
        reach_half["one_step_dirac_sector_leakage"]
        / reach["one_step_dirac_sector_leakage"])
    growth_rate_difference = abs(
        spectrum_half["leading_growth_rate_per_unit_time"]
        - spectrum["leading_growth_rate_per_unit_time"])
    checks = {
        "v36_b1_configuration": (
            reach["action_configuration"]["action_scale"] == 1.0),
        "exact_rest_orbit": (
            rest["verdict"] == "LIVE_CLIFFORD_BOND_REST_NULL"),
        "exact_action_caches": (
            cache["verdict"] == "TANGENT_CACHE_MATCHES_ACTION"
            and cache_half["verdict"] == "TANGENT_CACHE_MATCHES_ACTION"),
        "second_order_one_step_leakage": 0.20 < leakage_ratio < 0.30,
        "physical_launches_bounded_10_cycles": (
            not reach["physical_launches_exhibit_material_growth"]
            and reach["maximum_phase_space_norm_ratio"] < 2.0),
        "timestep_independent_growth_rate": growth_rate_difference < 0.01,
        "full_tangent_stable": (
            spectrum["leading_multiplier_modulus"] <= 1.0 + 1e-7),
        "zero_chi_launch_repairs_growth": (
            not zero_chi["physical_launches_exhibit_material_growth"]),
        "kinetic_coordinate_rescaling_repairs_growth": (
            not kinetic_rescaled["physical_launches_exhibit_material_growth"]),
    }
    passed = all(checks.values())
    result = {
        "stage": "V4-002",
        "status": "PASS" if passed else "OPEN",
        "framework": "V3.6_RESEARCH_ACTION_B1_KAPPA19",
        "source_sha256": {
            "base_action": sha256(HERE / "live_clifford_bond_action.py"),
            "normalization_runtime": sha256(HERE / "v36_b1_runtime.py"),
            "action_facade": sha256(
                HERE / "v36_b1_live_clifford_action.py"),
            "tangent_builder": sha256(
                HERE / "v4_rebuild_moving_tangent.py"),
            "reachability_runner": sha256(
                HERE / "v4_002_reachable_sector_audit.py"),
        },
        "action_configuration": {
            "B": 1.0,
            "kappa": 19.0,
            "frame_scale": 1.0,
            "spacetime_scale": 6 / 19**2,
            "parallel_matched_scale": 1.0,
            "parallel_potential_scale": 1.0,
            "optional_scales": [0.0] * 6,
        },
        "checks": checks,
        "metrics": {
            "rest_DEL_rms": rest["rest_DEL_rms"],
            "maximum_cache_relative_error": max(
                cache["maximum_relative_error"],
                cache_half["maximum_relative_error"]),
            "one_step_leakage_dt": (
                reach["one_step_dirac_sector_leakage"]),
            "one_step_leakage_dt_over_2": (
                reach_half["one_step_dirac_sector_leakage"]),
            "leakage_refinement_ratio": leakage_ratio,
            "maximum_10_cycle_norm_ratio_dt": (
                reach["maximum_phase_space_norm_ratio"]),
            "maximum_10_cycle_norm_ratio_dt_over_2": (
                reach_half["maximum_phase_space_norm_ratio"]),
            "leading_growth_rate_dt": (
                spectrum["leading_growth_rate_per_unit_time"]),
            "leading_growth_rate_dt_over_2": (
                spectrum_half["leading_growth_rate_per_unit_time"]),
            "leading_mode_Psi_power_fraction": (
                spectrum["leading_mode_field_power_fractions"]["Psi"]),
            "leading_mode_chi_power_fraction": (
                spectrum["leading_mode_field_power_fractions"]["chi"]),
            "zero_chi_control_10_cycle_norm_ratio": (
                zero_chi["maximum_phase_space_norm_ratio"]),
            "kinetic_rescaled_control_10_cycle_norm_ratio": (
                kinetic_rescaled["maximum_phase_space_norm_ratio"]),
        },
        "not_run_after_first_blocker": [
            "100_cycle_launch_endurance",
            "unrestricted_nonlinear_short_run",
            "native_noether_charge",
            "discrete_energy",
            "box_refinement",
        ],
        "first_failed_layer": (
            "LINEARIZED_COUPLED_PSI_CHI_STABILITY_AT_V36_B1"),
        "verdict": (
            "V4_002_V36_B1_LINEAR_STABILITY_OPEN" if not passed
            else "V4_002_V36_B1_PASS"),
        "claim_boundary": (
            "The exact rest solution and local second-order update survive, "
            "but the declared launch excites a timestep-independent coupled "
            "linear instability. This is not a nonlinear electron no-go and "
            "does not authorize an equation change or canonical v40.1 claim."),
    }
    output = FULL / "v4_002_stage_gate.json"
    output.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf-8")
    print(json.dumps(result, indent=2, allow_nan=False))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
