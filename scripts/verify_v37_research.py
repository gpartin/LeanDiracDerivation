"""Strict local verifier for the V3.7 shared Einstein-action upgrade."""

from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
STAGES = [
    "V37NativeAction",
    "V37NativeVariation",
    "V37SharedEinsteinAction",
    "V37ActionDifference",
    "V37TransverseActionCompatibility",
    "V37FreeDiracInheritance",
    "V37CompleteSharedAction",
]

REQUIRED_DECLARATIONS = {
    "V37NativeAction": (
        "v37RadialWell",
        "v37ChiSpringBond",
        "v37ResearchC19Lagrangian",
        "v37_native_action",
    ),
    "V37NativeVariation": (
        "v37RadialWellFirstVariation",
        "v37SitePotentialFirstVariation",
        "v37ChiSpringBondFirstVariation",
        "v37PotentialFirstVariation",
        "v37_potential_hasDerivAt",
        "v37_native_variation",
    ),
    "V37SharedEinsteinAction": (
        "v37_shared_einstein_action",
        "V37NativeActionCertificate",
    ),
    "V37ActionDifference": (
        "v37_radial_well_differs_from_v36_at_twenty",
        "v37_spring_witness_has_positive_energy",
        "v37_full_potential_differs_from_v36_on_single_site",
        "v37_action_difference",
    ),
    "V37TransverseActionCompatibility": (
        "v37_uniform_axial_vacuum_potential_zero",
        "v37_uniform_axial_vacuum_is_global_minimum",
        "v37_uniform_transverse_potential_first_variation_eq_v36",
        "v37_uniform_transverse_site_potential_eq_v36",
        "v37_uniform_transverse_chi_spring_zero",
        "periodic_v37_research_lagrangian_eq_v36",
        "v37_transverse_action_compatibility",
    ),
    "V37FreeDiracInheritance": (
        "v37PotentialFirstVariation",
        "periodicV37ResearchLagrangianTangentQuotient",
        "periodic_v37_research_tangent_quotient_eq_v36",
        "periodic_v37_research_tangent_tends_to_modal",
        "v37_live_research_action_mode_to_free_dirac",
        "v37_free_dirac_inheritance",
    ),
    "V37CompleteSharedAction": (
        "v37_complete_shared_einstein_action",
        "V37CompleteSharedActionCertificate",
    ),
}


def fail(message: str) -> None:
    print(f"[FAIL] {message}")
    raise SystemExit(1)


for name in STAGES:
    path = ROOT / "LeanDirac" / f"{name}.lean"
    if not path.is_file():
        fail(f"missing stage: {path}")
    source = path.read_text(encoding="utf-8")
    if re.search(r"\b(sorry|admit)\b", source):
        fail(f"unfinished proof marker in {path.name}")
    if re.search(r"(?m)^\s*(axiom|constant|opaque)\s+", source):
        fail(f"new axiom or opaque declaration in {path.name}")
    for declaration in REQUIRED_DECLARATIONS[name]:
        if declaration not in source:
            fail(f"{path.name} omits required declaration: {declaration}")

native_action_path = ROOT / "LeanDirac" / "V37NativeAction.lean"
native_action = native_action_path.read_text(encoding="utf-8")
if "import LeanDirac.NativeAction" not in native_action:
    fail("V37NativeAction.lean is not rooted directly in NativeAction")
for forbidden_import in ("V36", "V37", "DiracOperator", "FirstPrinciplesFreeDirac"):
    if re.search(rf"(?m)^import .*{forbidden_import}", native_action):
        fail(f"V37 native action has a downstream import: {forbidden_import}")
for required in (
    "(rhoChi - chi0Value^2)^6 / (4 * chi0Value^8)",
    "edge.weight / 2 * density",
    "exteriorAreaBond chi0Value state (bond edge)",
    "chiKineticNormalization",
):
    if required not in native_action:
        fail(f"V37 action root omits locked action fragment: {required}")

native_variation = (ROOT / "LeanDirac" / "V37NativeVariation.lean").read_text(
    encoding="utf-8"
)
for required_import in (
    "import LeanDirac.V37NativeAction",
    "import LeanDirac.NativeVariation",
):
    if required_import not in native_variation:
        fail(f"V37 native variation omits upstream import: {required_import}")
for forbidden_import in ("V36", "DiracOperator", "FirstPrinciplesFreeDirac"):
    if re.search(rf"(?m)^import .*{forbidden_import}", native_variation):
        fail(f"V37 native variation has a downstream import: {forbidden_import}")

difference = (ROOT / "LeanDirac" / "V37ActionDifference.lean").read_text(
    encoding="utf-8"
)
for required in (
    "v37_radial_well_differs_from_v36_at_twenty",
    "v37_spring_witness_has_positive_energy",
    "v37_full_potential_differs_from_v36_on_single_site",
):
    if required not in difference:
        fail(f"nonlinear-difference control omits: {required}")

plan = (ROOT / "docs" / "V37_SHARED_EINSTEIN_ACTION_UPGRADE_PLAN.md").read_text(
    encoding="utf-8"
)
for required in (
    "Requested finish line",
    "Required pass gates",
    "Disallowed live mechanisms",
    "Planned live mechanisms",
    "Claim boundary",
    "Seven meaningful handoffs",
):
    if required not in plan:
        fail(f"plan omits required section: {required}")

release_files = {
    "README.md": (
        "V3.7",
        "v37_live_research_action_mode_to_free_dirac",
        "python scripts/verify_release.py",
    ),
    "docs/REPRODUCIBILITY.md": (
        "V37_RELEASE_VERIFICATION_PASS",
        "python scripts/verify_release.py",
    ),
    "docs/PROOF_CHAIN.md": ("V3.6", "V3.7"),
    "docs/CLAIMS.md": ("V3.7", "restricted transverse family"),
    "CITATION.cff": ("3.7.0-research",),
    ".zenodo.json": ("V3.7",),
}
for relative_path, required_fragments in release_files.items():
    source = (ROOT / relative_path).read_text(encoding="utf-8")
    for required in required_fragments:
        if required not in source:
            fail(f"{relative_path} omits release marker: {required}")

commands = [
    ["lake", "-Kjobs=2", "build", "LeanDirac"],
    ["lake", "-Kjobs=2", "build", "LeanDiracAudit"],
]
for command in commands:
    print("[RUN] " + " ".join(command))
    result = subprocess.run(command, cwd=ROOT)
    if result.returncode != 0:
        fail("verification command failed: " + " ".join(command))

axiom_command = [
    "lake",
    "env",
    "lean",
    "LeanDirac/V37CompleteSharedAction.lean",
]
print("[RUN] " + " ".join(axiom_command))
axiom_result = subprocess.run(
    axiom_command, cwd=ROOT, text=True, capture_output=True
)
print(axiom_result.stdout, end="")
print(axiom_result.stderr, end="", file=sys.stderr)
if axiom_result.returncode != 0:
    fail("cumulative axiom audit failed to compile")
combined = axiom_result.stdout + axiom_result.stderr
if "sorryAx" in combined:
    fail("cumulative theorem depends on sorryAx")
for expected in ("propext", "Classical.choice", "Quot.sound"):
    if expected not in combined:
        fail(f"axiom audit omitted expected standard axiom: {expected}")
for theorem_name in (
    "v37_complete_shared_einstein_action",
    "v37_live_research_action_mode_to_free_dirac",
):
    if theorem_name not in combined:
        fail(f"axiom audit did not print theorem: {theorem_name}")

print("[PASS] V3.7 shared Einstein-action compatibility verification")
sys.exit(0)
