# Reproducibility

## Requirements

- Git
- Python 3
- `elan`

The exact Lean toolchain and Mathlib revision are pinned by `lean-toolchain`
and `lake-manifest.json`.

## One-command verification

```bash
git clone https://github.com/gpartin/LeanDiracDerivation.git
cd LeanDiracDerivation
python scripts/verify_release.py
```

The verifier:

1. validates the repository structure and descriptive module names;
2. rejects stale internal version labels and unrelated framework names;
3. rejects `sorry`, `admit`, custom axioms, opaque proof substitutes, unsafe
   declarations, and diagnostic commands in production modules;
4. checks the expected action, first-variation, compatibility, and final
   theorem declarations;
5. runs `lake build LeanDirac`;
6. runs `lake build LeanDiracAudit`;
7. checks the audit output for the complete theorem and direct action theorem;
8. permits only `propext`, `Classical.choice`, and `Quot.sound` in the final
   theorem dependencies.

Expected final marker:

```text
LEAN_DIRAC_VERIFICATION_PASS
```

## Production and audit surfaces

`import LeanDirac` is the production facade. `LeanDiracAudit.lean` is a local
verification target containing compiler diagnostics; it is deliberately
separate from the production modules intended for library ingestion.
