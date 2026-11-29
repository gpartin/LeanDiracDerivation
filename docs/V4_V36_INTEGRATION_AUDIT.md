# V4 integration audit against V3.6

## Decision

The V4 coherent research line now builds downstream of the cumulative V3.6
action and proof layout. The live normalization is `B = 1` and `kappa = 19`.
The historical `B = 1197` numerical artifacts are retained as controls; they
are not current V3.6 gate passes.

## Machine-checked result

The exact localized rest construction was generalized from `B > 1` to
`B >= 1` under its already-required positive radius, positive time step, and
centered-step stability condition. Lean now proves the direct specialization

`LeanDirac.V4.exact_v36_localized_rest_seed`.

This theorem advances both native fields with the action-derived centered
update on every periodic C19 box of side at least three. It proves zero local
imbalance and nontrivial phase advance. It introduces no new action term,
runtime support, fitted trajectory, or Dirac-shaped force.

The old localized update support had duplicated names from the modern
`NativeVariation` chain. Its declarations are now isolated under
`LeanDirac.LocalizedDynamics`, so the V3.6 and V4 theorem surfaces can be
loaded together without collisions. This is a namespace/integration repair,
not a change to the equations.

## Gate reclassification

| Gate | V3.6-integrated status | Reason |
|---|---|---|
| V4-001 | PASS | Exact Lean theorem specialized to live `B = 1` |
| V4-002 | OPEN: LINEAR STABILITY FAIL | Fresh `B = 1` exact-action caches show 10-cycle norm growth above 111 at both timesteps; the dominant coupled mode has converged growth rate about 1.49 |
| V4-003 | BLOCKED BY V4-002 STABILITY | Existing readout scales live `chi` by the old normalization and the current carrier is unstable |
| V4-004 | ALGEBRAIC LEMMA PASSES; INTEGRATED GATE BLOCKED | Spin theorem compiles, but the same-carrier/readout evidence depends on V4-003 |
| V4-005 | ANALYTIC CURRENT LEMMA PASSES; INTEGRATED GATE BLOCKED | Packet-current identity compiles, but localized numerical evidence depends on V4-002/003 |
| V4-006--010 | BLOCKED | A coherent V3.6 moving-carrier chain has not reached these gates |

The 2026-11-29 revalidation uses fresh action derivatives at `dt=1/256` and
`dt=1/512`. Both caches match direct JVPs below `3.51e-16`. One-step leakage
falls by a factor `0.24990`, but the 10-cycle norm ratios are `111.6725` and
`111.1087`. Full-state growth rates are `1.49288` and `1.49215`, with the
leading mode approximately 75% `chi`. Zero-`chi` and kinetic-coordinate
rescaled launches do not repair it. See `V4_002_V36_B1_RCA.md`.

## Claim boundary

The integration proves that V3.6 admits the exact fixed-center localized rest
seed and preserves the independent free Lorentz/spin and packet-current
theorems. It does not prove nonlinear stability, a V3.6 localized
four-component readout, cell crossing, repeatable transport, or a physical
electron. No historical numerical pass is silently promoted across the
normalization change.
