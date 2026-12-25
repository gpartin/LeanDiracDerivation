# Localized electron motion gate

Status: **OPEN**. This is research on the complete V3.7 Ψ–χ action imported
through C19Core at `256162ba4119650411258c4776638458ad21a481`, on the
LeanDiracDerivation source branch based on `3dea633b9ffa47e35a7635211b951ea493977ada`.
The existing free Dirac tangent and packet-current theorems do not establish
a self-bound electron.

## First action-level result

`LeanDirac/StaticElectronObstruction.lean` proves that on any finite lattice
with nonnegative directed bond weights, a static critical point of the **full**
substrate potential has Ψ identically zero. Scale Ψ in its own direction.
The exact first variation is the sum of the nonnegative onsite terms
`|χ|²|Ψ|² + |Ψ|⁴` and twice the exterior-area energy; the χ spring has zero
variation in that direction. Thus a nonzero motionless matter pattern cannot
be an equilibrium of this action. The theorem includes all χ orientations
and all finite amplitudes. It does not rule out a phase-rotating or traveling
state.

## Next result: exact turning-profile balance

`LeanDirac/ElectronRotatingProfile.lean` now derives the native centered
second difference for a proposed pair of global phase turns. The Ψ and χ
turns have independent real and imaginary phase components. Unit phase
factors preserve each field's density at every site. The module writes the
weak centered balance using the first variation of the **complete V3.7
potential** and proves its exact two-rate profile form for every Ψ and χ
direction. The separate equivalence of that weak balance to stationarity of
the two-step discrete action is not yet in this module.
The proof retains the sixth-power χ well, all directed exterior-area bonds,
and the χ spring.

The complete potential is now proved invariant under independent unit
global phase turns of Ψ and χ, and its first variation transforms with
those turns. This establishes a potential-level symmetry needed for repeating
profiles. The weak centered balance is covariant too: **if** one complete
turning Ψ–χ profile solves it, the same orbit solves it at every subsequent
layer. This is conditional on a base profile; none has been constructed.

Every site's Ψ density is fixed along a global phase orbit, so its native
matter charge-center numerator is fixed as well. Thus a global turn can
describe a resting carrier but cannot by itself prove electron transport.
A moving carrier requires a freely evolving spatially varying phase and/or
shape deformation. Translation must be a consequence of the equations.

Two exact virial identities follow. For Ψ, the turning inertia balances
`Σ (|χ|²|Ψ|² + |Ψ|⁴) + 2 U_area`. A nonzero matter profile therefore requires
a nontrivial matter turn; the static case cannot hide in χ's response. For χ,
turning inertia balances the signed sixth-power restoring contribution,
the local Ψ–χ coupling, `2 U_area`, and `2 U_chi_spring`. The restoring
contribution may have either sign, so the χ identity alone gives no
existence or stability claim.

These are **necessary profile equations**, not a solved profile. Conditional
orbit persistence is now proved in the weak centered formulation. Its
equivalence to stationarity of the two-step discrete action, a finite-excess-
energy tail, localized carrier, and motion remain open.

## Existing charge results and the remaining scope

The same V3.7 core pin is used in `LeanGaugeDerivation`. Its
`LeanGauge/Noether.lean` proves the exact local continuity law and total Ψ
phase-charge conservation for the full three-component field, live χ, and
the native centered update on a finite lattice. This is the existing native
charge proof; do not re-prove it as an electron-motion step. Its total-charge
theorem assumes a finite site type. A fading tail on the infinite lattice
still needs a summability and vanishing-boundary-flux extension before that
total-charge result applies directly to the electron candidate.

`LeanNoetherDerivation` proves separate Ψ/χ global phase symmetry and a
common-phase Noether theorem for differentiable Euler--Lagrange trajectories.
It also proves a generic finite-site flux balance, which does not by itself
identify the charge update with the full native centered equations. Its
C19Core pin `08d4e14` is later than this branch's `256162b`; that revision
adds background and coarse-graining proofs without changing the action.
A general χ charge conservation theorem for the V3.7 centered update was
not found in these repositories. `LeanGaugeDerivation` depends on
`LeanDiracDerivation`, so importing it into this repo would create a cycle;
move the established Ψ charge theorem upstream or use a separate integration
proof, while preserving the existing proof as the source.

## Required proof chain

1. Derive the exact nonlinear Ψ–χ profile equations for a freely rotating
   state from the two native centered equations. The one-layer weak balance
   and both virial identities are now proved, as is conditional persistence
   at every layer under unit phase turns. Next, connect the weak balance to
   the two-step discrete action. No prescribed
   track, held background, or imported Dirac dynamics may supply a missing
   force.
2. Prove an admissible nonzero profile exists with finite **excess** energy
   relative to its freely evolving reference, a tail that fades without an
   artificial cutoff, and a conserved native matter charge. Use the existing
   finite-site Ψ charge theorem and extend it to this actual tail if needed;
   derive a χ counterpart only if its phase is part of the candidate. Establish
   that its spin readout identifies the same pattern throughout its orbit.
3. Prove a freely evolving family with nonzero displacement of its charge
   center while excess energy remains localized. The center must be read
   from the native fields. Translation of an initial profile is a target
   property, never an imposed update.
4. Compare that moving native family with the already proved Dirac transport
   and current, retaining finite-spacing and time-step errors. Only then
   assess the physical-electron claim.

The immediate open mathematical obligation remains item 1: establish the
discrete-action stationarity link. Then solve for a nonzero localized profile
and apply the existing native Ψ charge result to that profile. The present results do not
establish localized electron existence, stability, or motion.
