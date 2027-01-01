## Shared C19 foundation

This branch targets Lean 4.37.0. Lake pins C19Core for the field types, geometry,
substrate action, differential, variation and stencil. The public LeanDirac
imports continue to work. The historical reference potential remains here.
Run `python scripts/verify_release.py` for the Dirac audit. Separately run
`lake build FieldBridge` and `lake env lean FieldBridgeAudit.lean` to check the
full action comparison, mode certificate and zero-current rest result moved
from [C19FieldSectors](https://github.com/gpartin/C19FieldSectors/blob/04d1a57326b30c368095cc8e95f18757ae48890e/LeanEinstein/Stage2/FreeDiracSector.lean).
Original license in licenses/C19FieldSectors.txt.

# LeanDiracDerivation

[Explore the research](https://emergentphysicslab.com/research/dirac-derivation) · [Support the lab monthly](https://emergentphysicslab.com/sponsor)

LeanDiracDerivation is a machine-checked Lean 4 proof chain from a declared
two-field cubic-lattice action to the free linearized Dirac equation and a
scoped family of free-particle consequences.

The repository has one production derivation. Module names describe
mathematical handoffs; they are not release directories or parallel versions.

## Main result

The entry point is `import LeanDirac`. The final certificate is:

```lean
LeanDirac.complete_dirac_derivation :
  LeanDirac.CompleteDiracDerivationCertificate
```

Its direct action-to-equation theorem is:

```lean
LeanDirac.substrate_action_mode_to_free_dirac :
  LeanDirac.SubstrateActionModeToFreeDirac
```

The theorem starts from the action defined in `LeanDirac/SubstrateAction.lean`,
uses the first variation derived in `LeanDirac/SubstrateActionVariation.lean`,
and reaches the covariant free Dirac residual with an explicit C19 spatial
remainder bound. No Dirac matrix, spinor equation, or measured electron mass
is an input to the substrate action.

The current substrate action is not the same full nonlinear action as the
retained quartic reference tangent: it uses a sixth-power radial well and a
direct C19 chi spring. Lean proves exact agreement only on the selected
uniform-vacuum transverse family used below. The repository also proves that
the common Euclidean cubical metric forces the relative kinetic weight
`B = 1`; it keeps the historical quartic radial-frequency comparison as an
explicitly scoped reference result rather than attributing it to the current
sixth-power radial law.

## What the chain establishes

- a complex `C3` matter-like field `Psi` and complex `C3` substrate field
  `chi` on directed C19 cubic geometry;
- the declared action, nonnegative Hamiltonian, and its derived first
  variation;
- the scoped uniqueness of `B = 1` under the common inherited cubical metric,
  alongside clearly labeled normalization controls;
- an exact uniform vacuum and a finite-periodic transverse tangent sector;
- a lossless four-component phase-space readout and cubical Clifford root;
- two exhaustive rank-four cubical copies, without selecting one by hand;
- the free linearized Dirac equation with native mass `m = chi0 = 19`, in
  lattice units, plus controlled finite-lattice and centered-time remainders;
- scoped Lorentz, spin-one-half, spectrum, projector, free-spinor, bilinear,
  helicity, Gordon-identity, and propagator consequences.

The value `19` is a native dimensionless scale fixed by the declared C19
framework. It is not a prediction of the electron mass in MeV.

## Eight real corners and a complex spinor

The [real cube construction](LeanDirac/RealCubicalIncidence.lean) starts
with one real amplitude at each of eight corners. Flip the last two bits
and change the sign when the original last bit was 1. This real linear
map K squares to minus the identity and commutes with each signed
transport and the mass grading. For the oriented plane generators, the
unit rotation bracket fixes the nonzero common scale to one half.

The [spinor equivalence](LeanDirac/RealToComplexSpinor.lean) pairs the
eight entries into four complex coordinates. It takes K to multiplication
by i and the real free Hamiltonian to the existing Dirac Hamiltonian.
The theorem `realCube_dirac_trajectory_iff` transports the derivative
in both directions, for real mass and momentum at a given time.

This is a real representation of the free mode. The orientation and
coordinate frame are explicit choices. The original two-field action
still uses complex fields. See the [proof chain](docs/PROOF_CHAIN.md).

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

See the [step-by-step proof chain](docs/PROOF_CHAIN.md#which-imaginary-units-are-possible).

## Claim boundary

This is a theorem about the free linearized transverse sector of the declared
action. It does not prove a nonlinear localized electron, interacting charge,
exchange statistics, magnetic response, `g = 2`, SI calibration, MeV mass,
nonlinear transport, or experimental validation. It also does not prove
finite-time convergence of arbitrary lattice solutions to continuum Dirac
solutions.

See [docs/CLAIMS.md](docs/CLAIMS.md) for the exact boundary and
[docs/PROOF_CHAIN.md](docs/PROOF_CHAIN.md) for the dependency map.

## Reproduce

Requirements: Git, Python 3, and `elan`.

```bash
git clone https://github.com/gpartin/LeanDiracDerivation.git
cd LeanDiracDerivation
python scripts/verify_release.py
```

Lean and Mathlib revisions are pinned by `lean-toolchain` and
`lake-manifest.json`. The verifier builds the production facade and the
separate compiled-environment audit, rejects unfinished proofs and forbidden
declarations, and checks the final theorem's axiom dependencies.

## Project process

The project is human-directed and AI-assisted. AI agents were used to write
and refactor Lean code, documentation, and verification tooling. The
repository owner directed the mathematical program and reviewed the submitted
artifacts. Independent expert physics review remains welcome.

## Published research paper

- Revised edition 3.0.0: [PDF](paper/Lean_LFM_to_Dirac_Derivation_V3_Preprint.pdf) | [LaTeX source](paper/Lean_LFM_to_Dirac_Derivation_V3_Preprint.tex) | [Zenodo concept DOI: 10.5281/zenodo.24444103](https://doi.org/10.5281/zenodo.24444103). [Version-specific Zenodo DOI: 10.5281/zenodo.25644359](https://doi.org/10.5281/zenodo.25644359). See [edition scope and license](paper/README.md). The previous paper below remains an immutable historical citation.

- G. D. Partin, *A Lean Verified Derivation of the Free Linearized Dirac Equation from a Two Field C19 Lattice Action* (2026), historical second-release preprint: [PDF](paper/Lean_LFM_to_Dirac_Derivation_V2_Preprint.pdf) | [Zenodo DOI: 10.5281/zenodo.24444104](https://doi.org/10.5281/zenodo.24444104).
- The archived paper predates newer Lean modules; see [paper scope and license](paper/README.md) and cite the actual code revision used as well.

## License and citation

Lean source is available under the MIT license. See `LICENSE`, `LICENSING.md`,
`CITATION.cff`, and [docs/RELATED_WORK.md](docs/RELATED_WORK.md).

### Independent Tau Ceti free-sector comparison

`LeanDirac/TauCetiComparison.lean` uses the independent
[Tau Ceti Dirac matrices](https://github.com/TauCetiProject/TauCeti/blob/8da081f38942c3b2b4930ac863f772106d6ef9d8/TauCeti/LinearAlgebra/CliffordAlgebra/Dirac/ThreeOne.lean)
at the pinned Lean 4.37.0 revision. The reversible map of native standard
coordinates (upper, lower) to (upper + lower, upper - lower) intertwines
the imported time gamma and all three spatial gammas, with spatial index
order (2,3,1). The exact native finite reconstruction has zero independent
gamma residual; both native cube sectors share the imported free on-shell
momentum equation, including a nonzero moving readout. This comparison
requires no Physlib declaration, though the separate Physlib bridge is
retained. It does not establish interacting fermions, exact finite-spacing
Lorentz covariance, or physical electron localization.
