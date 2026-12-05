# V3.7 Hostile Red Team 1: Technical Derivation

Date: 2026-12-05

## Finding 1: action/root dependency inversion

Risk: defining the V3.7 action in a module that imported the completed V3.6
Dirac chain would make the presentation circular even if the definitions did
not use the imported theorems.

Repair: the action was moved to `V37NativeAction.lean`, whose only project
import is `LeanDirac.NativeAction`. The cumulative V3.6 connection is made in
the next module. The strict verifier rejects downstream imports in the action
root.

Status: FIXED.

## Finding 2: restricted equality could be misreported as global equality

Risk: because the new terms vanish on the Dirac transverse family, a reader
could incorrectly conclude that V3.7 and V3.6 are the same nonlinear theory.

Repair: `V37ActionDifference.lean` supplies independent witnesses for both
changed mechanisms. The radial potentials differ at an explicit state. The
new spring is positive on an explicit two-site `chi` state for which the old
wedge-area term is zero. The radial witness is also lifted to an explicit
inequality between the complete V3.7 and V3.6 potentials on a finite one-site,
zero-bond model.

Status: FIXED.

## Finding 3: merely packaging old and new certificates

Risk: placing a V3.7 action certificate next to the V3.6 Dirac theorem would
not prove compatibility.

Repair: Lean proves exact finite-amplitude equality of the restricted
Lagrangians. A tangent quotient is defined directly from the V3.7 action,
proved exactly equal to the V3.6 quotient, and proved to reach the same modal
limit. The hostile review then found that several intermediate clauses still
named V3.6's first-variation expression. `V37NativeVariation.lean` now derives
the V3.7 variation from the changed action, and Lean proves exact equality on
the transverse base family for arbitrary test directions. The direct theorem
now names the V3.7 variation and V3.7 quotient while retaining every original
free-Dirac conclusion.

Status: FIXED.

## Finding 4: nonlinear overclaim

Risk: the compatibility theorem does not derive the complete nonlinear V3.7
Euler--Lagrange system, a localized electron, transport, or Einstein closure.

Repair: all current documentation names the result as restricted transverse
compatibility and lists these items as open.

Status: FIXED.

No critical or high technical issue remains inside the declared V3.7 finish
line.
