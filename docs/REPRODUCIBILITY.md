# Reproducibility

## Requirements

- Git
- `elan`
- Python 3

The exact Lean and Mathlib revisions are pinned by `lean-toolchain` and
`lake-manifest.json`.

## Clean reproduction

```bash
git clone https://github.com/gpartin/LeanDiracDerivation.git
cd LeanDiracDerivation
python scripts/verify_release.py
```

`scripts/verify_release.py` is the only authoritative current release command.
It delegates to the V3.6 verifier, which:

1. checks all seven V3.6 handoff modules and the revised foundation/action;
2. checks the direct live-action theorem and current release metadata;
3. builds the complete `LeanDirac` facade;
4. builds `LeanDiracAudit`, whose compiler-environment audit examines every
   declaration in every imported production module;
5. rejects `sorryAx`, custom axioms, and nonstandard axiom dependencies; and
6. confirms that the cumulative V3.6 theorem and direct live-action theorem
   use only `propext`, `Classical.choice`, and `Quot.sound`.

Expected final markers:

```text
[PASS] V3.6 geometrically normalized action verification
V36_RELEASE_VERIFICATION_PASS
```

## Historical verifiers

The `verify_v32_research.py` through `verify_v35_research.py` scripts preserve
the release seals used by those versions. They intentionally reject changes to
the then-sealed foundation and native action. V3.6 deliberately revises those
files, so historical verifiers are evidence for their tagged releases, not
valid gates for the current V3.6 tree.

## Production and challenge surfaces

`import LeanDirac` is the production facade. `Challenge.lean` is a preserved
V2 external-submission challenge and intentionally contains theorem holes;
`Solution.lean` supplies its answers. Neither is imported by `LeanDirac` or
`LeanDiracAudit`. See `HISTORICAL_SUBMISSION_ARTIFACTS.md` for the complete
classification.

## V4 branch integration verification

On `feature/v4-coherent-chain`, run:

```bash
python scripts/verify_v4_v36_integration.py
```

This first runs the complete V3.6 release verifier, then the V4 localized-rest
axiom audit, and finally a full repository build. It also rejects stale
action-dependent V4 pass labels after the live normalization change. The
expected final marker is:

```text
V4_V36_INTEGRATION_VERIFICATION_PASS
```

### V4-002 V3.6 stability revalidation

The current V4-002 evidence is intentionally an OPEN gate. From
`experiments/v4_localized_electron`, run:

```bash
python v36_b1_stage_gate.py
```

The script reproduces `V4_002_V36_B1_LINEAR_STABILITY_OPEN` and exits nonzero
because the acceptance gate fails. To regenerate the two exact DEL caches
before replaying the recorded tests:

```bash
python v4_rebuild_moving_tangent.py --normalization v36-b1 --dt 0.00390625 --rest-cache v4_moving_rest_seed.npz --output v4_002_exact_v36_b1/tangent_blocks.npz
python v4_rebuild_moving_tangent.py --normalization v36-b1 --dt 0.001953125 --rest-cache v4_moving_rest_seed.npz --output v4_002_exact_v36_b1_dt_half/tangent_blocks.npz
```

The full protocol and RCA are in `V4_002_V36_B1_PREFLIGHT.md` and
`V4_002_V36_B1_RCA.md`. Historical `B=1197` artifacts are separate controls.
