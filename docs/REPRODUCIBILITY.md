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
It delegates to the V3.7 verifier, which:

1. checks all seven V3.7 proof modules and their required declarations;
2. verifies that the V3.7 action root imports only the upstream native-action
   vocabulary and contains the locked radial, wedge-area, spring, and kinetic
   fragments;
3. verifies the first variation derived directly from every V3.7 potential
   term, then checks both the nonlinear-difference controls and the exact
   restricted action/first-variation compatibility bridge;
4. checks the direct V3.7 action-named theorem and current release metadata;
5. builds the complete `LeanDirac` facade;
6. builds `LeanDiracAudit`, whose compiler-environment audit examines every
   declaration in every imported production module;
7. rejects `sorryAx`, custom axioms, and nonstandard axiom dependencies; and
8. confirms that the cumulative V3.7 theorem and direct live-action theorem
   use only `propext`, `Classical.choice`, and `Quot.sound`.

Expected final markers:

```text
[PASS] V3.7 shared Einstein-action compatibility verification
V37_RELEASE_VERIFICATION_PASS
```

## Historical verifiers

The `verify_v32_research.py` through `verify_v35_research.py` scripts preserve
the release seals used by those versions. `verify_v36_research.py` preserves
the V3.6 seal. Historical verifiers are evidence for their tagged releases,
not valid gates for the current V3.7 tree.

## Production and challenge surfaces

`import LeanDirac` is the production facade. `Challenge.lean` is a preserved
V2 external-submission challenge and intentionally contains theorem holes;
`Solution.lean` supplies its answers. Neither is imported by `LeanDirac` or
`LeanDiracAudit`. See `HISTORICAL_SUBMISSION_ARTIFACTS.md` for the complete
classification.
