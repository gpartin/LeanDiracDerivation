# Proof chain

The production import is `LeanDirac`. The repository contains one chain,
organized by meaningful mathematical handoffs.

| Handoff | Representative modules | Machine-checked result |
|---|---|---|
| Substrate definition | `Foundation`, `C19Geometry`, `ExteriorArea`, `SubstrateAction` | Two complex `C3` fields, directed C19 geometry, fixed constants, declared action, and nonnegative Hamiltonian |
| Normalization classification | `CubicalVectorBivectorIsometry`, `NormalizationClassification` | The common inherited cubical metric forces `B = 1`; C19-weighted and historical controls remain explicit, and quartic radial comparisons are reference-action scoped |
| Variational dynamics | `NativeVariation`, `SubstrateActionVariation` | Directional first variation of every substrate-potential term |
| Vacuum and tangent | `UniformVacuumTangent`, `FinitePeriodicTangent`, `TransverseActionCompatibility` | Exact vacuum, finite-periodic transverse tangent, and exact restricted action/variation bridge |
| Four-component readout | `NativeCubicalCompression`, `ReadoutCharacterization` | Lossless phase-space readout and scoped uniqueness from the intertwining requirements |
| Clifford factorization | `CubicalClifford`, `NativeC19CliffordRoot`, `FlavorClassification` | Cubical first-order square root and exactly two exhaustive rank-four copies |
| Free Dirac equation | `FirstPrinciplesFreeDirac`, `CompleteFreeDirac`, `SubstrateActionFreeDirac` | Direct action-to-free-Dirac theorem with explicit finite-C19 remainder |
| Time and position space | `UniformVacuumDiscreteTime`, `UniformVacuumVerletTime`, `PositionSpaceFreeDirac` | Centered-time identities, controlled temporal defect, and position-space equation |
| Lorentz and spin | `LorentzSpin`, `FiniteLorentz`, `IrreducibleParticle` | Cubical Lorentz algebra, spin-one-half spectrum, finite rotations, double-cover sign, and scoped Pauli--Lubanski results |
| Spectrum and free particles | `GlobalSpectrum`, `SpectralProjectors`, `CopyClassification`, `NonrelativisticLimit` | Global C19 spectrum, projectors, copy/artifact audit, and low-momentum energy reduction |
| Free spinors | `SpinorBasis`, `ProjectedSpinors`, `SpinSums`, `Helicity`, `GordonIdentity`, `FreePropagator` | Free-spinor basis, branch states, spin sums, helicity, forward Gordon identity, and resolvent |
| Covariant observables | `CovariantSpinors`, `CovariantSpinSums`, `NonforwardGordon`, `PropagatorResidues`, `CompleteBilinears`, `MovingSpinInvariant` | Covariant branch formulas and scoped free-observable identities |
| Final certificate | `CompleteDiracDerivation` | One theorem packages the complete production chain |

## Direct route from the action

```text
complex C3 fields and directed C19 geometry
  -> substrate action and Hamiltonian
  -> derived first variation
  -> exact uniform vacuum
  -> finite-periodic transverse tangent
  -> four-component phase-space readout
  -> cubical Clifford factorization
  -> free Dirac equation plus explicit lattice/time remainders
  -> scoped Lorentz, spin, spectral, and free-spinor consequences
```

The final theorem is `complete_dirac_derivation`. The narrower theorem
`substrate_action_mode_to_free_dirac` names the substrate first variation and
substrate-action tangent quotient directly in its statement.

## Auxiliary tangent lemma

`NativeAction` defines a compact quartic equal-metric reference expression
that isolates the transverse tangent used by the cubical factorization. The
current substrate action is the only production action, but it is a genuine
nonlinear extension: it replaces the radial well by a sixth-power law and
adds a direct C19 chi spring. Lean proves equality with the reference action
only on the selected uniform-vacuum transverse family, for every perturbation
amplitude, arbitrary first-variation directions, and the finite-periodic
tangent quotient. It does not prove equality of their full radial dynamics.

## Real coordinates for the free mode

Number the corners by the binary address xyz, with x the high bit.
Write f for the eight real amplitudes. The signed move

```text
(K f)(x,y,z) = (−1)^z f(x,1−y,1−z)
```

reverses its own sign on the second application. The proof checks its
commutation with all three signed flips and with parity. This gives a
complex structure compatible with the massive free symbol. The product of
three signed axis flips would instead exchange the two parity classes.

For the cyclic oriented planes P₀ = Γ₁Γ₂, P₁ = Γ₂Γ₀ and P₂ = Γ₀Γ₁,
put Tⱼ = −s Pⱼ. Then [T₀,T₁] = −2s² P₂. Requiring [T₀,T₁] = T₂
and excluding zero gives s = 1/2. Each Tⱼ then squares to −I/4.
Here I is the identity. This argument uses only real operators.

In the negative-flavor frame the forward map Φ is

```text
Φ f = (f₀ − i f₃, f₅ + i f₆, f₄ − i f₇, −f₁ − i f₂).
```

Its inverse takes the real part of the existing negative-flavor embedding.
Both inverse identities are proved. For real mass m and momentum (x,y,z)
in the native spatial convention, H = mβ + zΓ₀ − yΓ₁ − xΓ₂.
The intertwining identities ΦK = iΦ and ΦH = H_D Φ carry K f′ = H f
to i(Φf)′ = H_D(Φf), where H_D is the standard four-component Hamiltonian.
The trajectory theorem transports existence of the derivative at any
given time. It assumes no initial-value existence or convergence theorem.

## Which imaginary units are possible?

On the eight real corners, let K be the signed yz flip above and A the
xy flip with sign given by the output y bit. A real-linear map commutes
with **every** free Hamiltonian exactly when it has the unique form

    F = a Id + b A + c K + d AK.

Composition is Hamilton quaternion multiplication. The compatible maps
with F² = −Id are exactly a = 0 and b² + c² + d² = 1. Each preserves the
sum of the eight squared amplitudes. One constant orthogonal change of
frame carries each such choice to K for the whole family of free modes.
No point on this sphere is fixed by all frame symmetries. Specifying
the oriented entry (F e₀)₃ = −1 selects K. Here e₀ is the unit impulse
at corner zero. The entry is extra information.

### How to check the classification

1. [RealCubicalQuaternion](../LeanDirac/RealCubicalQuaternion.lean) isolates
   parity and the three signed flips by varying mass and momentum independently.
   A and K commute with all four operators and anticommute with each other.
2. [RealCommutantClassification](../LeanDirac/RealCommutantClassification.lean)
   generates every basis impulse from e₀ by applying the necessary flips in
   z, y, x order. Parity forces F e₀ to have only even corners. Read its
   entries at 0, 6, 3, 5 with signs +, −, −, − to recover a, b, c, d.
3. [QuaternionMultiplication](../LeanDirac/QuaternionMultiplication.lean)
   checks the full product and constructs both inverses by conjugation and
   division by a² + b² + c² + d² for nonzero F.
4. [ComplexStructureSphere](../LeanDirac/ComplexStructureSphere.lean)
   expands the square. Its vector part is 2a(b,c,d). A real scalar alone
   cannot square to −1. The scalar part then forces a unit vector.
   Anticommutation of two units is equivalent to perpendicular vectors.
5. [QuaternionSpinorEquivalence](../LeanDirac/QuaternionSpinorEquivalence.lean)
   splits the cube into the two parity blocks with generators e₀ and e₁.
   The same quaternion multiplies both entries on the left. The sum of
   their squared lengths is the sum of the eight squared amplitudes.
6. [OrientationCovariance](../LeanDirac/OrientationCovariance.lean) normalizes
   J + K to obtain UJ = KU, using A when J = −K. The map ΦU intertwines
   the derivative equations in both directions at each time. A varying
   frame would introduce a derivative term and lies outside this proof.
7. [ComplexStructureSelection](../LeanDirac/ComplexStructureSelection.lean)
   computes the center and the residual circle of isometries preserving K.
   Commuting with K restricts the sphere to ±K. An oriented entry fixes
   the sign. These are internal changes of coordinates on a free mode.
   This calculation does not derive a local gauge interaction or select a
   physical orientation from the nonlinear action.

## Claim boundary

The endpoint is a free linearized tangent theorem. It is not a nonlinear
localized-electron or interacting-particle theorem. See `CLAIMS.md`.
