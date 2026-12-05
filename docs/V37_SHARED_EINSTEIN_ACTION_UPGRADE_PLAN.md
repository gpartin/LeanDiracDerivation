# V3.7 shared Einstein-action upgrade plan

Date: 2026-12-05

Status: PASS -- implemented, red-teamed twice, and release-verified

## Requested finish line

Upgrade the cumulative LeanDirac derivation from the V3.6 geometrically
normalized action to the finalized V3.7 action used as the root of the
LeanEinstein derivation. Determine by machine-checked proof and a clean build
whether the established free linearized Dirac result survives. Preserve V3.6
as historical evidence and do not weaken an inherited theorem to obtain a
pass.

## Exact action delta under test

V3.7 retains the two complex C3 fields, equal kinetic weights, `chi0 = 19`,
`kappa = 19`, the directed C19 wedge-area term, and the synchronous centered
equations. Relative to V3.6 it makes exactly two nonlinear changes:

1. the chi radial term becomes
   `(rhoChi - chi0^2)^6 / (4 * chi0^8)`;
2. the potential gains the directed C19 chi spring
   `sum_e weight_e * ||chi_target - chi_source||^2 / 2`.

These definitions must match `LeanEinstein.V37Substrate.action` term by term.

## Required pass gates

1. **Baseline gate.** Unmodified V3.6 main passes its authoritative release
   verifier in the clean V3.7 worktree.
2. **Action lock gate.** Lean defines the exact V3.7 kinetic, radial, onsite,
   wedge-area, chi-spring, potential, Lagrangian, and Hamiltonian terms and
   proves the selected constants and equal kinetic normalization.
3. **No hidden insertion gate.** The V3.7 action uses only the existing two
   native fields and C19 geometry. No Dirac matrix, spinor, projector, target
   dispersion, fitted coefficient, or external source may enter its
   definition.
4. **Transverse-sector gate.** On the same finite-periodic transverse mode
   family used by the cumulative derivation, Lean proves that the V3.7 action
   value agrees with V3.6 for every perturbation amplitude. In particular,
   the new radial term and chi spring vanish because chi is the unchanged
   uniform vacuum on this restricted family.
5. **Dirac inheritance gate.** The V3.7 action-named tangent quotient reaches
   the existing finite-periodic native generator, continuum defect bound,
   Clifford factorization, and covariant free Dirac residual without adding
   assumptions.
6. **Nonlinear-scope gate.** Lean records that V3.7 is not globally identical
   to V3.6, so transverse-sector inheritance cannot be misreported as full
   nonlinear equivalence.
7. **Cumulative audit gate.** The cumulative V3.7 certificate and its direct
   action-to-Dirac theorem compile without `sorry`, `admit`, new axioms, or
   opaque declarations. The complete project, environment audit, and strict
   V3.7 verifier pass from the pinned toolchain.

## Disallowed live mechanisms

- changing or deleting the V3.6 historical action or certificates;
- assuming the V3.7-to-V3.6 transverse equality instead of proving it;
- inserting the Dirac equation, Clifford matrices, a spinor register, a
  transverse projector, a fitted mass, or an observed electron property into
  the V3.7 action;
- changing `chi0`, the C19 weights, the equal kinetic metric, or the finalized
  V3.7 coefficients to repair a proof;
- replacing a failed theorem with a weaker statement merely to pass;
- claiming a localized physical electron, transport, charge, magnetic
  moment, SI/MeV calibration, interacting QED, or Einstein closure.

## Planned live mechanisms

- reuse the existing native `State`, `Velocity`, `density`, wedge-area, and
  C19 directed-bond definitions;
- add only the finalized V3.7 radial well and chi-spring energy;
- evaluate the exact V3.7 action on the already-derived uniform-vacuum
  transverse mode family;
- use exact algebraic equality on that family to inherit the existing
  finite-lattice and continuum free-Dirac chain;
- keep all nonlinear differences visible in separate theorems and release
  documentation.

## Seven meaningful handoffs

1. `V37NativeAction`: exact native action, term-level locks, and positivity,
   upstream of every Dirac construction.
2. `V37NativeVariation`: derive the first variation of every changed V3.7
   potential term directly from the action.
3. `V37SharedEinsteinAction`: connect the new action root and variation to the cumulative
   V3.6 proof history without changing historical definitions.
4. `V37ActionDifference`: positivity and concrete witnesses that V3.7 is not
   globally V3.6.
5. `V37TransverseActionCompatibility`: exact action and first-variation
   equality on the free transverse periodic family.
6. `V37FreeDiracInheritance`: the V3.7 action-and-variation-named free Dirac
   theorem.
7. `V37CompleteSharedAction`: cumulative certificate, scope, and axiom audit,
   followed by the release verifier and synchronized documentation.

## Claim boundary

A pass will establish that the finalized V3.7 Einstein-root action has the
same already-proved free transverse linearized Dirac sector as V3.6 under the
declared finite-periodic mode construction and continuum limit. It will also
establish that the two actions differ outside that sector. It will not prove
that V3.7 has a nonlinear localized electron, transports such an object,
derives an electron's physical mass or charge, or satisfies Einstein's field
equation.
