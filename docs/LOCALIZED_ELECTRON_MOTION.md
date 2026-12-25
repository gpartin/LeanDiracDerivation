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

## Required proof chain

1. Derive the exact nonlinear Ψ–χ profile equations for a freely rotating
   state from the two native centered equations. Keep both independent phase
   charges and the χ response. No prescribed track, held background, or
   imported Dirac dynamics may supply a missing force.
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

The immediate open mathematical obligation is item 1. The present result
closes only the static alternative and must not be presented as a localized
electron existence, stability, or motion proof.
