# Declared substrate framework

The derivation begins with a discrete action. It does not begin with a Dirac
field, gamma matrices, a spinor transformation law, a projector, or a measured
particle mass.

## Fields and geometry

At each periodic cubic-lattice site `i`:

\[
\Psi_i\in\mathbb C^3,\qquad \chi_i\in\mathbb C^3.
\]

Define the local densities and wedge field

\[
\rho_{\Psi,i}=\Psi_i^\dagger\Psi_i,\qquad
\rho_{\chi,i}=\chi_i^\dagger\chi_i,\qquad
W_i=\chi_i\wedge\Psi_i.
\]

C19 uses six face neighbors with relative weight `2` and twelve edge
neighbors with relative weight `1`. The declared constants are

\[
\chi_0=19,\qquad B=1,\qquad \kappa=\frac{\chi_0}{B}=19.
\]

The equal kinetic weight is tied to a common Euclidean cubical Clifford metric
for vector and bivector grades. Lean proves the coordinate map between those
grades is invertible and norm preserving. The two physical fields remain
distinct complex `C3` arrays.

## Action

\[
L=T-U,
\]

\[
T=\frac12\sum_i\|\dot\Psi_i\|^2+
  \frac12\sum_i\|\dot\chi_i\|^2,
\]

\[
U_{\rm local}=\sum_i\left[
\frac{(\rho_{\chi,i}-\chi_0^2)^6}{4\chi_0^8}+
\frac12\rho_{\chi,i}\rho_{\Psi,i}+
\frac14\rho_{\Psi,i}^2\right],
\]

\[
U_{\rm area}=\sum_{(i,n)\in C19}
\frac{w_n}{2\chi_0^2}\|W_{i+n}-W_i\|^2,
\]

\[
U_{\chi\text{-spring}}=\sum_{(i,n)\in C19}
\frac{w_n}{2}\|\chi_{i+n}-\chi_i\|^2,
\qquad
U=U_{\rm local}+U_{\rm area}+U_{\chi\text{-spring}}.
\]

The C19 incidences are directed. `C19Core.Action` defines these terms;
`SubstrateAction.lean` imports that action before any Dirac or spinor
completion theorem. LeanDirac does not define a second production action.

This action differs globally from the compact quartic reference action in
`NativeAction.lean`: the current radial well has sixth power and the current
action includes the direct chi spring. The reference expression remains in
the repository because its transverse tangent was independently audited; it
is not a second production action or a claim of globally identical dynamics.

## From the action to the free sector

`SubstrateActionVariation.lean` differentiates every potential contribution.
On the finite-periodic uniform-vacuum transverse family used by the proof, the
substrate action and first variation agree exactly with the independently
audited equal-metric tangent construction. The associated symmetric tangent
quotients are equal before any continuum limit is taken.

That equality is a bridge for the selected free transverse family. It is not
a claim that the two full nonlinear actions, their radial sectors, or all
trajectories are identical.
The cubical first-order Dirac operator is a derived readout of the action's
tangent dynamics, not an added governing equation.
