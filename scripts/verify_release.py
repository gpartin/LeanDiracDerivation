"""Authoritative verification entry point for LeanDiracDerivation."""

from __future__ import annotations

import re
import json
import os
import sys
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
LEAN_DIR = ROOT / "LeanDirac"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def fail(message: str) -> None:
    print(f"[FAIL] {message}", flush=True)
    raise SystemExit(1)


def check(condition: bool, message: str) -> None:
    if not condition:
        fail(message)
    print(f"[PASS] {message}", flush=True)


def run(command: list[str], timeout: int = 1800, allow_info: bool = False) -> str:
    if command[0] == "lake" and os.environ.get("C19_PACKAGES"):
        command.insert(1, "--packages=" + os.environ["C19_PACKAGES"])
    print("+", " ".join(command), flush=True)
    completed = subprocess.run(
        command,
        cwd=ROOT,
        check=False,
        text=True,
        encoding="utf-8",
        errors="replace",
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=timeout,
    )
    safe_stdout = completed.stdout.encode("ascii", errors="replace").decode("ascii")
    print(safe_stdout, end="", flush=True)
    if completed.returncode != 0:
        fail(f"command exited with code {completed.returncode}: {' '.join(command)}")
    if re.search(r"(?im)^.*warning:", completed.stdout):
        fail(f"command emitted a warning: {' '.join(command)}")
    if not allow_info and re.search(r"(?im)^.*(?:info:|Try this:)", completed.stdout):
        fail(f"command emitted compiler information: {' '.join(command)}")
    return completed.stdout


def production_files() -> list[Path]:
    return sorted(LEAN_DIR.glob("*.lean")) + [ROOT / "LeanDirac.lean"]


def check_structure() -> None:
    required = {
        "EqualMetricReferenceDirac.lean",
        "SubstrateAction.lean",
        "SubstrateActionVariation.lean",
        "TransverseActionCompatibility.lean",
        "NormalizationClassification.lean",
        "SubstrateActionFreeDirac.lean",
        "CompleteDiracDerivation.lean",
    }
    present = {path.name for path in LEAN_DIR.glob("*.lean")}
    check(required <= present, "descriptive production handoffs are present")

    forbidden_paths = [
        ROOT / "Challenge.lean",
        ROOT / "Solution.lean",
        ROOT / "comparator.json",
        ROOT / "formalization.yaml",
        ROOT / "experiments",
        ROOT / "project",
    ]
    check(
        not any(path.exists() for path in forbidden_paths),
        "obsolete challenge and release-history artifacts are absent",
    )
    check(not list(LEAN_DIR.glob("V[0-9]*.lean")), "production modules are not release-numbered")
    check(
        not list((ROOT / "scripts").glob("verify_v*_research.py")),
        "per-release verifiers are absent",
    )


def check_source_hygiene() -> None:
    diagnostics = re.compile(
        r"(?m)^\s*#(?:print|check|eval|reduce|synth|guard|lint)\b"
    )
    forbidden_declaration = re.compile(
        r"(?m)^\s*(?:axiom|constant|opaque|unsafe|partial)\b"
    )
    unfinished = re.compile(r"\b(?:sorry|admit)\b")
    forbidden_option_api = re.compile(
        r"\b(?:set_option|nolint|native_decide|withOptions|modifyOptions|"
        r"withRecDepth|withCurrHeartbeats|maxRecDepth|maxHeartbeats|"
        r"maxSynthPendingDepth)\b"
    )
    exact_header = (
        "/-\n"
        "Copyright (c) 2026 G. D. Partin. All rights reserved.\n"
        "Released under MIT license as described in the file LICENSE.\n"
        "Authors: G. D. Partin\n"
        "-/"
    )

    for path in production_files():
        text = path.read_text(encoding="utf-8").replace("\r\n", "\n")
        check(text.startswith(exact_header), f"standard file header in {path.relative_to(ROOT)}")
        check(re.search(r"(?m)^module\s*$", text) is not None, f"module header in {path.relative_to(ROOT)}")
        check(
            re.search(r"(?m)^public import ", text) is not None,
            f"public imports in {path.relative_to(ROOT)}",
        )
        check(not diagnostics.search(text), f"no diagnostics in {path.relative_to(ROOT)}")
        check(
            not forbidden_declaration.search(text),
            f"no forbidden declarations in {path.relative_to(ROOT)}",
        )
        if path.name != "EnvironmentAudit.lean":
            check(
                not unfinished.search(text),
                f"no unfinished proof tokens in {path.relative_to(ROOT)}",
            )
        check(
            not forbidden_option_api.search(text),
            f"no forbidden option override in {path.relative_to(ROOT)}",
        )
        check(
            re.search(r"(?m)^public import Mathlib\s*$", text) is None,
            f"no broad Mathlib import in {path.relative_to(ROOT)}",
        )
        check(
            len(text.splitlines()) < 10000,
            f"source size is below the library limit in {path.relative_to(ROOT)}",
        )

    active_text_paths = production_files() + [
        ROOT / "README.md",
        ROOT / "docs" / "CLAIMS.md",
        ROOT / "docs" / "FRAMEWORK.md",
        ROOT / "docs" / "PROOF_CHAIN.md",
    ]
    active_text = "\n".join(path.read_text(encoding="utf-8") for path in active_text_paths)
    stale_release = re.compile(r"\bV(?:2|3(?:\.[0-9x]+|[2-7]))\b", re.IGNORECASE)
    check(not stale_release.search(active_text), "active proof surface has no internal release labels")


def check_required_declarations() -> None:
    # Locate the actual pinned Lake package, including workspace path overrides.
    paths = run(["lake", "env", sys.executable, "-c",
                 "import os; print(os.environ['LEAN_PATH'])"])
    roots = [Path(p).resolve().parents[3] for p in paths.strip().splitlines()[-1].split(os.pathsep)
             if Path(p).parts[-4:] == (".lake", "build", "lib", "lean")
             and (Path(p).resolve().parents[3] / "C19Core/Action.lean").is_file()]
    check(len(roots) == 1, "exactly one C19Core source")
    core = roots[0]
    lock = json.loads((ROOT / "lake-manifest.json").read_text(encoding="utf8"))
    pin = next(pkg["rev"] for pkg in lock["packages"] if pkg["name"] == "C19Core")
    check(run(["git", "-C", str(core), "rev-parse", "HEAD"]).strip() == pin,
          "C19Core revision matches the manifest")
    check(not run(["git", "-C", str(core), "status", "--porcelain"]).strip(),
          "no local C19Core overrides")
    for local, shared in [("SubstrateAction", "Action"), ("SubstrateActionVariation", "Variation")]:
        check(f"public import C19Core.{shared}" in (LEAN_DIR / (local + ".lean")).read_text(encoding="utf8"),
              f"{local} exports shared declarations")
    expectations = {
        core / "C19Core/Action.lean": [
            "def substrateLagrangian",
            "def normalizedSubstrateC19Lagrangian",
            "structure SubstrateActionCertificate",
            "theorem substrate_action",
        ],
        core / "C19Core/Variation.lean": [
            "def substratePotentialFirstVariation",
            "theorem substrate_potential_hasDerivAt",
            "theorem substrate_action_variation",
        ],
        LEAN_DIR / "TransverseActionCompatibility.lean": [
            "structure TransverseActionCompatibilityCertificate",
            "theorem substrate_transverse_action_compatibility",
        ],
        LEAN_DIR / "SubstrateActionFreeDirac.lean": [
            "def SubstrateActionModeToFreeDirac",
            "theorem substrate_action_mode_to_free_dirac",
        ],
        LEAN_DIR / "CompleteDiracDerivation.lean": [
            "structure CompleteDiracDerivationCertificate",
            "theorem complete_dirac_derivation",
        ],
        LEAN_DIR / "NormalizationClassification.lean": [
            "structure KineticMetricClassificationCertificate",
            "theorem equal_inherited_metric_forces_B_one",
            "structure ReferenceRadialResponseCertificate",
            "theorem reference_radial_response",
        ],
    }
    for path, fragments in expectations.items():
        text = path.read_text(encoding="utf-8")
        for fragment in fragments:
            check(fragment in text, f"{path.name} declares {fragment}")


def check_axiom_output(output: str) -> None:
    required = [
        "LeanDirac.substrate_action_mode_to_free_dirac",
        "LeanDirac.complete_dirac_derivation",
        "LeanDirac.TauCetiComparison.finite_native_fields",
        "LeanDirac.TauCetiComparison.positive_slash",
        "LeanDirac.TauCetiComparison.two_native_copies_shell",
        "LeanDirac.TauCetiComparison.both_native_hamiltonians",
        "LeanDirac.TauCetiComparison.moving_native_witness",
        "LeanDirac.Zitterbewegung.periodic_rest_action",
        "LeanDirac.Zitterbewegung.trajectory_derivative",
        "LeanDirac.Zitterbewegung.velocity_cross_term",
        "LeanDirac.Zitterbewegung.position_derivative",
        "LeanDirac.Zitterbewegung.frequency_and_amplitude",
        "LeanDirac.PhaseHarmony.positive_readout_is_tangent_eigenstate",
        "LeanDirac.PhaseHarmony.current_of_tangent_eigenstate",
        "LeanDirac.PhaseHarmony.positive_readout_current_is_group_velocity",
        "LeanDirac.PhaseHarmony.plane_phase_accumulates_clock",
        "LeanDirac.PhaseHarmony.transport_phase_rate_eq_mass_sq_div_energy",
        "LeanDirac.PhaseHarmony.transport_clock_ratio_eq_mass_div_energy",
        "LeanDirac.PhaseHarmony.transport_energy_clock_reciprocity",
        "LeanDirac.PhaseHarmony.directional_phase_velocity_keeps_phase_fixed",
        "LeanDirac.PhaseHarmony.directional_group_phase_reciprocity",
        "LeanDirac.PhaseHarmony.transport_clock_ratio_square",
        "LeanDirac.PhaseHarmony.transport_clock_ratio_sqrt",
        "LeanDirac.PhaseHarmony.transport_clock_ratio_at_rest",
        "LeanDirac.PhaseHarmony.three_four_five_clock_control",
        "LeanDirac.PhaseHarmony.momentum_magnitude_square",
        "LeanDirac.PhaseHarmony.momentum_magnitude_positive",
        "LeanDirac.PhaseHarmony.momentum_direction_unit",
        "LeanDirac.PhaseHarmony.longitudinal_current_is_operator_expectation",
        "LeanDirac.PhaseHarmony.longitudinal_operator_is_spatial_hamiltonian",
        "LeanDirac.PhaseHarmony.longitudinal_operator_square",
        "LeanDirac.PhaseHarmony.real_pair_real_smul",
        "LeanDirac.PhaseHarmony.longitudinal_second_moment",
        "LeanDirac.PhaseHarmony.longitudinal_mean_on_positive_eigenstate",
        "LeanDirac.PhaseHarmony.longitudinal_variance_is_clock_square",
        "LeanDirac.PhaseHarmony.normalized_longitudinal_rms_is_clock_ratio",
        "LeanDirac.PhaseHarmony.longitudinal_clock_pythagorean",
        "LeanDirac.PhaseHarmony.normalized_native_readout_rms_is_clock",
        "LeanDirac.FiniteStepPacketRecovery.finite_addchar_sum_orthogonality",
        "LeanDirac.FiniteStepPacketRecovery.normalized_finite_fourier_basis_orthonormal",
        "LeanDirac.FiniteStepPacketRecovery.character_value_is_momentum_phase",
        "LeanDirac.FiniteStepPacketRecovery.normalized_finite_fourier_basis_translation_phase",
        "LeanDirac.FiniteStepPacketRecovery.star_scalar_spatial_synthesis",
        "LeanDirac.FiniteStepPacketRecovery.scalar_spatial_synthesis_inner",
        "LeanDirac.FiniteStepPacketRecovery.scalar_spatial_synthesis_parseval",
        "LeanDirac.FiniteStepPacketRecovery.scalar_spatial_synthesis_real_pair",
        "LeanDirac.FiniteStepPacketRecovery.cell4_spatial_synthesis_real_pair",
        "LeanDirac.FiniteStepPacketRecovery.cell4_spatial_synthesis_parseval",
        "LeanDirac.FiniteStepPacketRecovery.standard_c19_velocity_spatial_synthesis",
        "LeanDirac.FiniteStepPacketRecovery.cell4_spatial_synthesis_current_parseval",
        "LeanDirac.FiniteStepPacketRecovery.complex_unit_phase_power_error",
        "LeanDirac.FiniteStepPacketRecovery.continuum_step_phase_norm",
        "LeanDirac.FiniteStepPacketRecovery.native_root_eq_oscillation",
        "LeanDirac.FiniteStepPacketRecovery.native_angular_gap",
        "LeanDirac.FiniteStepPacketRecovery.native_root_step_error",
        "LeanDirac.FiniteStepPacketRecovery.native_mode_recurrence",
        "LeanDirac.FiniteStepPacketRecovery.native_phase_finite_step_error",
        "LeanDirac.FiniteStepPacketRecovery.native_mode_component_error",
        "LeanDirac.FiniteStepPacketRecovery.finite_packet_pointwise_error",
        "LeanDirac.FiniteStepPacketRecovery.periodic_packet_pointwise_error",
        "LeanDirac.FiniteStepPacketRecovery.mode_amplitude_density",
        "LeanDirac.FiniteStepPacketRecovery.framed_tangent_density_preserved",
        "LeanDirac.FiniteStepPacketRecovery.framed_tangent_current_preserved",
        "LeanDirac.FiniteStepPacketRecovery.framed_current_is_velocity_moment",
        "LeanDirac.FiniteStepPacketRecovery.framed_tangent_nonzero_current",
        "LeanDirac.FiniteStepPacketRecovery.character_packet_current_preserved",
        "LeanDirac.FiniteStepPacketRecovery.periodic_native_scalar_packet_position",
        "LeanDirac.FiniteStepPacketRecovery.periodic_amplitudes_follow_recurrence",
        "LeanDirac.FiniteStepPacketRecovery.amplitude_density_preserved",
        "LeanDirac.FiniteStepPacketRecovery.tangent_readout_density_preserved",
        "LeanDirac.FiniteStepPacketRecovery.tangent_readout_current_preserved",
        "LeanDirac.FiniteStepPacketRecovery.tangent_readout_nonzero_current",
        "LeanDirac.Zitterbewegung.mass_times_period",
        "LeanDirac.Zitterbewegung.period_pos",
        "LeanDirac.Zitterbewegung.period_eq_two_pi_over_gap",
        "LeanDirac.Zitterbewegung.one_cycle_negates",
        "LeanDirac.Zitterbewegung.two_cycles_return",
        "LeanDirac.Zitterbewegung.observables_return",
        "LeanDirac.Zitterbewegung.half_cycle_not_return",
        "LeanDirac.Zitterbewegung.both_copy_two_pi_endpoints",
        "LeanDirac.Zitterbewegung.both_copy_four_pi_endpoints",
        "LeanDirac.Zitterbewegung.one_cycle_not_state_return",
        "LeanDirac.Zitterbewegung.same_spatial_spin_on_rest_branches",
    ]
    for declaration in required:
        check(declaration in output, f"audit reports {declaration}")

    axiom_lists = list(re.finditer(r"depends on axioms:\s*\[([^\]]*)\]", output))
    check(bool(axiom_lists), "audit emits theorem axiom lists")
    for match in axiom_lists:
        names = {part.strip() for part in match.group(1).split(",") if part.strip()}
        unexpected = names - ALLOWED_AXIOMS
        check(not unexpected, f"axiom list uses only standard foundations: {sorted(names)}")

    check(
        "LEAN_DIRAC_ENVIRONMENT_AUDIT_PASS" in output,
        "compiled environment audit passes",
    )


def main() -> int:
    check_structure()
    check_source_hygiene()
    check_required_declarations()
    run(["lake", "build", "LeanDirac", "LeanDirac.EnvironmentAudit"])
    audit_output = run(
        ["lake", "env", "lean", "LeanDiracAudit.lean"], allow_info=True
    )
    check_axiom_output(audit_output)
    print("LEAN_DIRAC_VERIFICATION_PASS", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
