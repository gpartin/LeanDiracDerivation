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

The same V3.7 core pin is used in `LeanBellDerivation`. There,
`LeanBellDerivation/Current.lean` proves the exact local continuity law for
the full three-component Ψ phase charge with live χ, and
`LeanBellDerivation/PacketCharge.lean` proves total-charge conservation on
the infinite lattice for finite-support initial Ψ packets at every finite
update. These are already native centered-update results. Do not re-prove
generic Ψ conservation as a new electron-motion step. The localized electron
candidate may have a noncompact fading tail, so the packet theorem needs a
summability/vanishing-boundary-flux extension before it applies directly.

`LeanNoetherDerivation` proves separate Ψ/χ global phase symmetry of its
V40.5 action and a common-phase Noether theorem for differentiable
Euler--Lagrange trajectories. Its C19Core pin is `08d4e14`, whereas this
branch and Bell use `256162b`. That continuous-time theorem is not by itself
an exact centered-update charge theorem for this branch. A general χ charge
conservation theorem for the V3.7 centered update was not found in those
repositories. The Bell dependency chain also runs through Pauli back to
LeanDiracDerivation, so importing Bell into this repo would create a cycle;
reuse its result through a suitable upstream/core bridge or a separate
integration proof.

## Required proof chain

1. Derive the exact nonlinear Ψ–χ profile equations for a freely rotating
   state from the two native centered equations. The one-layer weak balance
   and both virial identities are now proved, as is conditional persistence
   at every layer under unit phase turns. Next, connect the weak balance to
   the two-step discrete action, reuse the existing Ψ phase-charge theorem,
   derive the χ counterpart if needed, and extend charge conservation to
   the proposed fading tail. No prescribed
   track, held background, or imported Dirac dynamics may supply a missing
   force.
2. Prove an admissible nonzero profile exists with finite **excess** energy
   relative to its freely evolving reference, a tail that fades without an
   artificial cutoff, and a conserved native matter charge. Establish that
   its spin readout identifies the same pattern throughout its orbit.
3. Prove a freely evolving family with nonzero displacement of its charge
   center while excess energy remains localized. The center must be read
   from the native fields. Translation of an initial profile is a target
   property, never an imposed update.
4. Compare that moving native family with the already proved Dirac transport
   and current, retaining finite-spacing and time-step errors. Only then
   assess the physical-electron claim.

The immediate open mathematical obligation remains item 1: establish the
discrete-action stationarity link and adapt the already-proved Ψ charge to
the candidate tail, with a χ-charge theorem if the profile uses χ phase.
Then solve for a nonzero localized profile. The present results do not
establish localized electron existence, stability, or motion.
