# V3.7 Research Release Notes

V3.7 tests the cumulative LeanDirac derivation against the finalized action
root used by the LeanEinstein V3.7 research line. It preserves the native
complex `C^3` `Psi` and `chi` fields, directed C19 geometry, wedge-area
coupling, `chi0 = 19`, `B = 1`, and `kappa = 19`. It changes two nonlinear
terms: the `chi` radial energy becomes the normalized sixth-power well, and a
direct directed-C19 `chi` spring is added.

The action is defined in `V37NativeAction.lean` before any Dirac, Clifford,
spinor, or cumulative completion import. `V37ActionDifference.lean` proves
that it is not merely V3.6 under a new name. On the exact uniform-vacuum
transverse family used by the Dirac chain, however, the new radial term and
spring vanish. Lean first proves that the same uniform axial state remains an
exact zero-energy global minimum, then proves equality of the complete
restricted V3.7 and V3.6 Lagrangians for every amplitude.

`V37FreeDiracInheritance.lean` defines the symmetric tangent quotient directly
from `v37ResearchC19Lagrangian`, proves exact equality with the V3.6 quotient,
and proves convergence to the same modal Lagrangian. Before that bridge,
`V37NativeVariation.lean` derives the complete V3.7 potential first variation,
and the compatibility stage proves its equality with V3.6 on the transverse
base family for arbitrary test directions. The direct theorem names these
V3.7 variation expressions throughout. The cumulative theorem
`v37_complete_shared_einstein_action` therefore records that the already
proved free transverse linearized Dirac sector survives the action upgrade.

This release does not show that the two nonlinear theories are equivalent. It
does not prove a localized electron, nonlinear electron transport,
electromagnetic coupling, physical mass calibration, or Einstein closure.
