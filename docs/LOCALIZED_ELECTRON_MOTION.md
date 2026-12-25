# Localized electron motion gate

Status: **OPEN**. This is research on the complete V3.7 Ψ–χ action imported
through C19Core at `64cb9438989a54ba816eacbd1bc32e75e29d9a39`, on the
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
direction. `LeanDirac/ElectronDiscreteAction.lean` proves that this weak balance
is exactly stationarity of the complete two-link discrete action under every
middle-state variation, for a nonzero timestep.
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
finite-excess-energy tail, localized carrier, and motion remain open. The
discrete-action proof also shows that any nonzero rotating matter profile
needs an occupied site where χ density is below the matter turning coefficient.

`ElectronBindingWitness.lean` proves a strict onsite potential ratio below
the vacuum quadratic threshold at an exact rational trial density and χ
magnitude. This gives a first-principles bulk binding candidate. It does not
include the χ spring or exterior-area costs at the boundary and therefore
does not establish a finite-energy localized solution.

## Existing charge results and the remaining scope

`C19Core/MatterCharge.lean` now owns the exact local continuity law and total
Ψ phase-charge conservation for the full three-component field, live χ, and
the native centered update on a finite lattice. The theorem was moved from
`LeanGaugeDerivation` without changing its declaration name or statement.
`ElectronMotionCharge.lean` also derives the exact first-moment and
charge-center update from that continuity law. For nonzero conserved total
matter charge, center displacement equals the weighted native bond flux
divided by that charge. This is a movement criterion, not a moving-electron
construction.

`ElectronRotatingProfile.lean` imports and applies that theorem to a native
centered step. Its total-charge theorem assumes a finite site type. A fading
tail on the infinite lattice still needs summability and vanishing boundary
flux before the result applies directly to the electron candidate.

`LeanNoetherDerivation` proves separate Ψ/χ global phase symmetry and a
common-phase Noether theorem for differentiable Euler--Lagrange trajectories.
It also proves a generic finite-site flux balance, which does not by itself
identify the charge update with the full native centered equations. Its
C19Core pin `08d4e14` predates the charge migration. A general χ charge
conservation theorem for the V3.7 centered update was not found in these
repositories. The Ψ proof is now available without importing Gauge into
Dirac or creating a dependency cycle.

## Required proof chain

1. **Complete:** derive the exact nonlinear Ψ–χ profile equations for a freely
   rotating state from the two native centered equations and prove their
   equivalence to stationarity of the complete two-step discrete action. Both
   virial identities and conditional persistence at every layer under unit
   phase turns are also proved. No prescribed track, held background, or
   imported Dirac dynamics supplies a missing force.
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

The immediate open mathematical obligation is item 2: solve for a nonzero
localized profile with a fading tail and apply the native Ψ charge theorem to
it. The present results do not establish localized electron existence,
stability, or motion.

## RCA: localized moving profile is not yet constructed

Issue: No nonzero finite-excess-energy Ψ–χ profile with a fading tail has
been constructed from the full V3.7 action, and no such state is proved to
move freely.

Why it matters: Without an actual localized state, the charge-center law
cannot establish native electron movement or identify it with Dirac transport.

Symptoms: The action and centered turning equations agree, but their orbit
theorem assumes a base solution. A global phase turn fixes every site's Ψ
density. The charge-center theorem is conditional on a native update and
nonzero total charge.

Expected symptoms: A freely evolving localized state would satisfy both
field equations with summable excess energy and charge, a fading tail, and
nonzero native charge-center displacement.

Root cause: The current theorems give necessary stationarity and transport
identities; they do not prove the nonlinear binding and infinite-lattice
existence needed to supply a localized base state. This is a proof gap, not
evidence that the action forbids one.

Corrective action: From the exact action, test a strict charge-constrained
binding inequality against delocalized states. If it holds, prove compactness
up to translations, construct the coupled Ψ–χ profile and its tail, then
apply the native charge-center law to a freely evolving moving branch.
If the inequality fails, record the counterexample and reassess the action
without fitting a carrier force or changing the Dirac target.
