# Proof chain

The production import is `LeanDirac`. The repository contains one chain,
organized by meaningful mathematical handoffs.

| Handoff | Representative modules | Machine-checked result |
|---|---|---|
| Substrate definition | `Foundation`, `C19Geometry`, `ExteriorArea`, `SubstrateAction` | Two complex `C3` fields, directed C19 geometry, fixed constants, declared action, and nonnegative Hamiltonian |
| Variational dynamics | `NativeVariation`, `SubstrateActionVariation` | Directional first variation of every substrate-potential term |
| Vacuum and tangent | `UniformVacuumTangent`, `FinitePeriodicTangent`, `TransverseActionCompatibility` | Exact vacuum, finite-periodic transverse tangent, and exact restricted action/variation bridge |
| Four-component readout | `NativeCubicalCompression`, `ReadoutCharacterization` | Lossless phase-space readout and scoped uniqueness from the intertwining requirements |
| Clifford factorization | `CubicalClifford`, `NativeC19CliffordRoot`, `FlavorClassification` | Cubical first-order square root and exactly two exhaustive rank-four copies |
| Free Dirac equation | `FirstPrinciplesFreeDirac`, `CompleteFreeDirac`, `SubstrateActionFreeDirac` | Direct action-to-free-Dirac theorem with explicit finite-C19 remainder |
| Time and position space | `UniformVacuumDiscreteTime`, `UniformVacuumVerletTime`, `PositionSpaceFreeDirac` | Centered-time identities, controlled temporal defect, and position-space equation |
| Lorentz and spin | `LorentzSpin`, `FiniteLorentz`, `IrreducibleParticle` | Cubical Lorentz algebra, spin-one-half spectrum, finite rotations, double-cover sign, and scoped Pauli--Lubanski results |
| Spectrum and free particles | `GlobalSpectrum`, `SpectralProjectors`, `CopyClassification`, `NonrelativisticLimit` | Global C19 spectrum, projectors, copy/artifact audit, and low-momentum energy reduction |
| Free spinors | `SpinorBasis`, `ProjectedSpinors`, `SpinSums`, `Helicity`, `GordonIdentity`, `FreePropagator` | Free-spinor basis, branch states, spin sums, helicity, forward Gordon identity, and resolvent |
| Covariant observables | `CovariantSpinors`, `CovariantSpinSums`, `NonforwardGordon`, `PropagatorResidues`, `CompleteBilinears`, `MovingSpinInvariant` | Covariant branch formulas and scoped free-observable identities |
| Final certificate | `CompleteDiracDerivation` | One theorem packages the complete production chain |

## Direct route from the action

```text
complex C3 fields and directed C19 geometry
  -> substrate action and Hamiltonian
  -> derived first variation
  -> exact uniform vacuum
  -> finite-periodic transverse tangent
  -> four-component phase-space readout
  -> cubical Clifford factorization
  -> free Dirac equation plus explicit lattice/time remainders
  -> scoped Lorentz, spin, spectral, and free-spinor consequences
```

The final theorem is `complete_dirac_derivation`. The narrower theorem
`substrate_action_mode_to_free_dirac` names the substrate first variation and
substrate-action tangent quotient directly in its statement.

## Auxiliary tangent lemma

`NativeAction` defines a compact equal-metric reference expression that
isolates the transverse quadratic tangent used by the cubical factorization.
The current substrate action is the only production action. Lean proves that
its restriction to the selected uniform-vacuum transverse family equals the
reference expression for every perturbation amplitude, for arbitrary first-
variation directions, and for the finite-periodic tangent quotient. No
comparison between repository releases is part of the theorem.

## Claim boundary

The endpoint is a free linearized tangent theorem. It is not a nonlinear
localized-electron or interacting-particle theorem. See `CLAIMS.md`.
