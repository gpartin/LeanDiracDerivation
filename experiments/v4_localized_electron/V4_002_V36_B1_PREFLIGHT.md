# V4-002 V3.6 B=1 Revalidation Preflight

## Classification

This is a deterministic revalidation of the existing V4-002 research gate.
It is not a discovery search, parameter sweep, canonical v40.1 experiment, or
strict LFM-electron promotion. The named framework is the V3.6 research action
with `B = 1` and `kappa = 19`, plus the already-declared V4 frame extension.

## Requested finish line

Determine whether the same V4-002 launch family remains bounded and passes
the existing conservation, timestep, nonlinear, and box checks after replacing
the historical normalization `(B,kappa)=(1197,1/63)` with the V3.6 live pair
`(1,19)`. A result must be reported as PASS or OPEN without changing the action
or acceptance thresholds in response to the outcome.

## Required pass gates

1. The runtime configuration is exactly `B=1`, `kappa=19`, frame scale `1`,
   spacetime scale `6/19^2`, unit matched-frame scales, and zero optional terms.
2. The exact localized rest seed remains a DEL solution.
3. Every tangent cache agrees with direct differentiation of that action.
4. Both cubical copies, both signs, three axes, and the held diagonal remain
   between the predeclared phase-space bounds for 100 internal cycles.
5. Halving the timestep gives the existing second-order leakage behavior.
6. The unrestricted short nonlinear run converges.
7. Full-state Noether charge and local continuity pass the existing bounds.
8. The discrete-energy diagnostic passes the existing bounds.
9. Side-5/7/9 box checks pass the existing bounds.

## Disallowed live mechanisms

- the historical `B=1197` or `kappa=1/63` values;
- a Dirac force, runtime projector, state reset, receiver preload, or clipping;
- a fitted action coefficient, fitted velocity, or measured electron input;
- changing a threshold after seeing the result;
- promoting this scoped stability result to a localized or physical electron.

## Planned live mechanisms

- the existing complex `C3` Psi and complex `C3` chi state;
- the existing C19 geometry and reciprocal discrete action;
- the V3.6 equal-grade kinetic normalization;
- the existing V4 rest-null face-frame and matched-frame extension;
- the original V4-002 packet family and independent Dirac comparator.

## Prior-art check

- Reuse: `v4_002_exact_1197/` as the immutable historical control and source
  of the original thresholds and case family.
- Reuse: `V4_002_B_FRAME_RCA.md` for the old failure and repair history.
- Reuse: `V4_V36_INTEGRATION_AUDIT.md` for the normalization mismatch that
  requires this run.
- Reuse: the exact Lean theorem `exact_v36_localized_rest_seed` as the analytic
  rest-existence prerequisite.
- Do not repeat: the old gate aggregator against old caches, because it can
  only reproduce the `B=1197` pass.
- Separate authority: the repository-wide v40.1 electron System of Record and
  its current excitation work are not modified or promoted by this V3.6 run.

The registry searches for localized stability, kinetic normalization,
carrier perturbation, and moving preparation contain no indexed experiment
that answers the narrow question of rerunning this exact V4-002 family after
the V3.6 normalization change.

## Mechanism-composition audit

- `SOLVED_PARTS_REUSED`: exact rest seed, C19 launch geometry, two cubical
  copies, reciprocal DEL update, Noether diagnostic, and historical thresholds.
- `MISSING_IMPORTS`: fresh B=1 tangent caches and every action-dependent B=1
  numerical artifact.
- `UNTESTED_INTERSECTION`: the historical V4 rest/launch family evolved under
  the V3.6 equal-grade normalization.
- `DO_NOT_REPEAT`: old-cache aggregation, arbitrary full-spectrum stability as
  a mandatory carrier gate, and any B scan selected by numerical performance.
- `WHY_NOT_ALREADY_ANSWERED`: Lean proves exact rest at B=1, while the existing
  endurance evidence was generated only at B=1197.

## Available-representation audit

The run retains full complex `C3` Psi, full complex `C3` chi, density, global
phase, Noether charge/current, real/imaginary frames, `Psi dot Psi`,
`-i Psi* cross Psi`, component correlations, both C19 cubical copies, unsummed
C19 paths, and live chi surroundings. Readouts do not feed back except through
the already-declared reciprocal action. No new register is introduced.

## Analytic admissibility and code decision

The exact Lean rest theorem and the pre-existing finite gate define a fixed
finite calculation. No root search, parameter sweep, or action selection is
authorized. Code decision: regenerate and audit the fixed B=1 evidence. A
failure triggers RCA of the first failed layer; it does not authorize equation
changes in this run.

## Claim boundary

A PASS would establish scoped rest/launch stability for the declared V3.6/V4
research action. It would not prove transport, a cell crossing, repeatable
motion, an electron, or canonical v40.1 closure. An OPEN result is a failure of
this declared preparation and action at the first measured layer, not a global
no-go theorem.
