# Claims and boundaries

## Established by Lean

- The declared substrate action has `chi0 = 19`, `kappa = 19`, equal kinetic
  weight `B = 1`, and a nonnegative Hamiltonian under nonnegative C19 weights.
- Under the explicitly stated common inherited Euclidean cubical metric, the
  relative kinetic weight is uniquely `B = 1`; a common cubical rotation alone
  does not choose `B`.
- Every term used in the substrate potential has a proved directional first
  variation.
- The uniform axial vacuum has zero substrate potential and is a global
  minimum under the stated positivity assumptions.
- The selected finite-periodic transverse family has the exact tangent used by
  the cubical factorization; the action and first-variation bridge is proved,
  not assumed.
- A four-complex-component readout intertwines the native tangent generator
  with a cubical first-order Hamiltonian.
- The cubical operators satisfy the required Clifford identities and yield two
  exhaustive rank-four copies.
- The low-momentum continuum operator is the free Dirac operator with native
  mass `m = chi0 = 19`; the finite C19 spatial defect is explicitly bounded.
- Centered-time and position-space forms carry explicit defect or remainder
  statements rather than being asserted as exact continuum dynamics at finite
  spacing.
- Downstream theorems establish scoped Lorentz, spin-one-half, spectral,
  free-spinor, bilinear, helicity, Gordon, and propagator identities.
- The restored free-sector zitterbewegung calculation uses the current native
  rest-mode spectral readout: coherent positive/negative-energy evolution has
  density one and axial current `sqrt(12) cos(38 t)`; either pure branch has
  zero current. Its integrated readout has amplitude `sqrt(12)/38`, half the
  native reduced Compton length. It is an expectation-value result, not a
  measured or localized electron trajectory. The earlier historical proof
  used a superseded action, and the old projective spin-cycle result is not
  reinstated by this module.

## Interpretation

The derivation shows that a free Dirac sector is present in the linearized
transverse dynamics of the declared lattice action. It is stronger than a
post-hoc check that chosen matrices satisfy the Dirac algebra because the
action, tangent, readout, factorization, and final residual are connected by
compiled theorems.

The result is conditional on the declared substrate action and the selected
uniform-vacuum transverse sector. It does not establish that the action is the
unique possible microscopic model.

The values `38/63`, `38`, and `722` in `NormalizationClassification` compare
candidate radial-frequency formulas for the retained quartic reference
action. They are not radial-frequency claims for the current sixth-power
substrate action.

## Not established

- a nonlinear, localized, indivisible physical electron;
- source-free electron transport or nonlinear stability;
- electric charge, electromagnetic interaction, exchange statistics, or
  exclusion;
- magnetic response, an anomalous magnetic moment, or `g = 2`;
- an SI unit anchor or a prediction of `0.511 MeV`;
- selection of one of the two cubical copies;
- exact continuum Lorentz invariance at finite lattice spacing;
- fixed-physical-scale, finite-time convergence of arbitrary lattice
  solutions to continuum Dirac solutions;
- experimental confirmation.

The phrase "electron" should therefore be reserved for a future state that
passes the missing nonlinear, interaction, quantization, and calibration
gates. The present endpoint is the free linearized Dirac result.

## Positive spectral tails

[SpectralTails](../LeanDirac/SpectralTails.lean) compares the continuous-time positive transverse C19 generator at mass 19 with its positive free Dirac counterpart. It checks the native generator and comparison eigenvector and bounds the frequency error by 40 r⁴/38 for components bounded by r ≤ 1/2. The component error adds the initial amplitude difference to the phase budget.

For the series result each fixed mode enters the long-wave regime under refinement. Both sets of readout amplitudes must admit a common summable majorant. The proof derives the component match from fixed two-channel input coefficients. Dominated convergence then controls the whole series for any bounded sequence of observation times and any common spatial phases. The comparison uses corresponding shrinking native momenta. It does not prove convergence for every square-integrable datum at fixed nonzero physical momentum, for the centered time step, or for nonlinear backgrounds.


## Recovered historical finite packets and free transport identities

[FiniteStepPacketRecovery](../LeanDirac/FiniteStepPacketRecovery.lean) recovers
the historical finite coherent packet result on the current tangent action:
actual stable native characteristic amplitudes obey the committed recurrence,
and finite-mode phase errors retain the separate temporal angular-frequency
mismatch, the spatial long-wave bound, and the initial readout difference.
The same phase multiplier conserves the integrated tangent-chart density and
current; abstract finite orthonormal character frames remain mathematical
comparisons, not a claim that every finite group realizes the native lattice.
The result is for prepared free modes, not general nonlinear dynamics or exact
finite-spacing Dirac evolution.

[PhaseHarmonyAndVelocityVariance](../LeanDirac/PhaseHarmonyAndVelocityVariance.lean)
recovers the plane phase rate along the current-derived free tangent transport:
E minus k dot v equals 19 squared divided by E (the Hamiltonian momentum is
p = c k). The dimensionless rate relative to the rest phase is 19/E and is the
special-relativistic square-root speed factor in this continuum chart. For
any nonzero positive-energy eigenspinor with nonzero momentum, the same
Hamiltonian-derived longitudinal velocity expectation has variance equal to
c squared times this phase-rate ratio squared, and its normalized RMS is the
same ratio. This is an operator expectation, not a classical trajectory or
an independent physical clock observation.

[ZitterProjectiveCycle](../LeanDirac/ZitterProjectiveCycle.lean) recovers the
coherent rest two-branch projective sign/return at the beat period: one cycle
negates the spinor, two return it, while density, current and integrated
position readout repeat after one. It compares the two cubical copies'
2-pi and 4-pi endpoint signs and distinguishes spatial spin from the time
Hamiltonian. This does not identify the generators, establish a localized
physical electron, predict its spin origin, or make an SI-period claim.

The original proof checkpoints are immutable historical source references:
DIRAC-019/020 [5cc58423](https://github.com/gpartin/LeanDiracDerivation/tree/5cc58423edf7697a9a60df6aac32bb28f9508427),
DIRAC-023 [c4b7a9c](https://github.com/gpartin/LeanDiracDerivation/tree/c4b7a9c4b46dbf0ab0f199cc02bdef2f5e3bcf36),
DIRAC-024 [45e9d4c](https://github.com/gpartin/LeanDiracDerivation/tree/45e9d4cfc86c7697a433573d3f8b672a9abe4793), and
DIRAC-025 [54ce792](https://github.com/gpartin/LeanDiracDerivation/tree/54ce7925832a1596adbbff6e1b65ac613c9dca96).
The recovery uses the current action proofs, not the old action implementation.
