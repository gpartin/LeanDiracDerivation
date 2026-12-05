# LeanPool readiness

The proposed library contribution should contain only the self-contained Lean
modules and the project metadata required by LeanPool. Local audit drivers,
repository verification scripts, prose, and GitHub-specific files are not part of
the library payload.

## Local compliance gates

- no `sorry` or `admit` in production modules;
- no custom `axiom`, `constant`, `opaque`, `unsafe`, or `partial`
  declarations;
- no `#print`, `#check`, `#eval`, or related diagnostic commands in production
  modules;
- no warnings under the pinned toolchain;
- final theorem dependencies limited to standard Lean foundations;
- descriptive module names with no internal release directories;
- explicit free-linearized claim boundary;
- no challenge placeholders or unrelated experiment artifacts.

## Proposed review surface

The primary theorem for reviewers is `complete_dirac_derivation`. Reviewers
who want the narrowest action-to-equation statement should inspect
`substrate_action_mode_to_free_dirac` and its dependencies beginning with
`SubstrateAction.lean` and `SubstrateActionVariation.lean`.

The public repository may contain more documentation than a LeanPool content
PR. The LeanPool PR must follow LeanPool's current path and metadata rules at
submission time.
