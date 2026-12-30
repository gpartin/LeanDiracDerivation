# Free Dirac comparator review (candidate, not an external submission)

This review-only branch is derived from owner source commit
[6658231bc769bf31956f6f0f41c3eba37e3aa76e](https://github.com/gpartin/LeanDiracDerivation/tree/6658231bc769bf31956f6f0f41c3eba37e3aa76e).
The target is `LeanDirac.substrate_action_mode_to_free_dirac` in
`LeanDirac/SubstrateActionFreeDirac.lean`. The C19Core dependency is pinned to
`08d4e14fc0b26857a08f631224cb58794a5abeae`, Mathlib to
`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, and Lean to 4.36.0.
The pinned target source SHA256 is
`064a0fa732cc9bf51e5293393380eb3eea22a1b5485ba411f8d63cc68a84d99d`.

## Separate scopes
- Root Challenge/Solution: owner-dependent exact restatement of ten conjuncts
  with a separately named tangent quotient. The challenge imports prerequisite
  owner definitions and the solution invokes the existing proof. Mechanical
  equality/axiom checking here is not independent semantic reproduction.
- `review/mathlib-only/`: separate package, no owner imports. Explicit stencil,
  fourth-order remainder, symmetric tangent quotient of the stipulated reduced
  action, native/comparison generator split, and injective standard Dirac-chart
  intertwining. The reduced sector is stipulated, NOT independently derived
  from the full native action. Standard spin matrices are prescribed, not
  independently derived from cubical geometry. The solution adapts MIT-licensed
  owner proof code with attribution; this is AI-assisted.
- Neither scope proves that the proposed physical model describes nature,
  arbitrary nonlinear evolution or complete interacting relativistic physics.
  Novelty and the action-to-reduction bridge still need independent review.

## Verification
The Mathlib-only challenge and solution separately elaborated locally with
Lean 4.36.0 and the pinned Mathlib cache. The challenge has four intentional
sorry placeholders; the solution had only a deprecation warning.
Local elaboration is not official comparator acceptance. The hosted workflow
runs the official comparator bundled in Lean 4.36.0 with paranoid checking,
separately for each scope, using read-only workflow permissions and a pinned
bubblewrap bootstrap drawn from the successful KG preflight pipeline. It
does not dispatch a Palomar registration or contact a reviewer.
