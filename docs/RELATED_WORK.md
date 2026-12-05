# Related work and attribution

The geometric lattice-fermion ideas used here are established prior work. This
project does not claim to have invented the Dirac equation, Clifford algebra,
the differential-form formulation of fermions, Kahler--Dirac operators,
lattice incidence calculus, fermion doubling, Noether currents, Lorentz
representation theory, or the Pauli--Lubanski vector.

The project-specific contribution is narrower: a machine-checked Lean chain
from the declared two-field C19 action to the scoped results stated in
`CLAIMS.md`.

## Direct design source

The direct literature clue used to look for a Clifford algebra in oriented
cube data, instead of inserting standard Dirac matrices, was Appendix A of:

- F. L. Teixeira, "Differential Forms in Lattice Field Theories: An
  Overview," *International Scholarly Research Notices*, vol. 2013, Article
  ID 487270 (2013).
  [DOI 10.1155/2013/487270](https://doi.org/10.1155/2013/487270).

Teixeira reviews the Dirac--Kahler description, Clifford products on
inhomogeneous differential forms, hypercubic-lattice transcription, and the
appearance of multiple lattice copies. It is a design source, not a coauthored
result of this repository.

## Dirac and differential-form lineage

- P. A. M. Dirac, "The Quantum Theory of the Electron," *Proceedings of the
  Royal Society A* **117**(778), 610--624 (1928).
  [DOI 10.1098/rspa.1928.0023](https://doi.org/10.1098/rspa.1928.0023).
- E. Kahler, "Der innere Differentialkalkul," *Rendiconti di Matematica e
  delle sue Applicazioni* **21**, 425--523 (1962). This is the original German
  primary source and is credited bibliographically, but was not directly
  consulted for this project.
- J. G. Vargas, "The Foundations of Quantum Mechanics and the Evolution of
  the Cartan-Kahler Calculus," *Foundations of Physics* **38**(7), 610--647
  (2008). This peer-reviewed English treatment reports that Kahler's work had
  not been translated and gives an English account of the calculus.
  [DOI 10.1007/s10701-008-9223-3](https://doi.org/10.1007/s10701-008-9223-3).
- P. Becher and H. Joos, "The Dirac-Kahler Equation and Fermions on the
  Lattice," *Zeitschrift fur Physik C* **15**, 343--365 (1982).
  [DOI 10.1007/BF01614426](https://doi.org/10.1007/BF01614426).

No verified English edition of Kahler's original was located in the project's
citation audit. Substantive reliance is therefore on the English treatments by
Vargas, Teixeira, and Becher--Joos, while Kahler retains primary historical
credit.

## Lattice doubling and the exact scope here

- H. B. Nielsen and M. Ninomiya, "A No-Go Theorem for Regularizing Chiral
  Fermions," *Physics Letters B* **105**(2--3), 219--223 (1981).
  [DOI 10.1016/0370-2693(81)91026-1](https://doi.org/10.1016/0370-2693(81)91026-1).
- J. M. Rabin, "Homology Theory of Lattice Fermion Doubling," *Nuclear
  Physics B* **201**(2), 315--332 (1982).
  [DOI 10.1016/0550-3213(82)90434-5](https://doi.org/10.1016/0550-3213(82)90434-5).

The repository proves a zero census for its exact scalar C19 symbol and
classifies two cubical copies within its declared operator scope. It does not
claim to supersede the Nielsen--Ninomiya theorem, solve the general
lattice-fermion doubling problem, or construct an exact finite-spacing local
four-component Dirac square root. The formal chain includes an explicit
finite-C19 obstruction and a controlled low-momentum remainder.

## Algebra, symmetry, and limiting structures

- W. K. Clifford, "Applications of Grassmann's Extensive Algebra," *American
  Journal of Mathematics* **1**(4), 350--358 (1878).
  [DOI 10.2307/2369379](https://doi.org/10.2307/2369379).
- E. Noether, translated by M. A. Tavel, "Invariant Variation Problems,"
  *Transport Theory and Statistical Physics* **1**, 186--207 (1971).
  [DOI 10.1080/00411457108231446](https://doi.org/10.1080/00411457108231446).
- M. Fierz and W. Pauli, "On Relativistic Wave Equations for Particles of
  Arbitrary Spin in an Electromagnetic Field," *Proceedings of the Royal
  Society A* **173**, 211--232 (1939).
  [DOI 10.1098/rspa.1939.0140](https://doi.org/10.1098/rspa.1939.0140).
- E. P. Wigner, "On Unitary Representations of the Inhomogeneous Lorentz
  Group," *Annals of Mathematics* **40**(1), 149--204 (1939).
  [DOI 10.2307/1968551](https://doi.org/10.2307/1968551).
- S. I. Kryuchkov, N. A. Lanfear, and S. K. Suslov, "The Role of the
  Pauli--Lubanski Vector for the Dirac, Weyl, Proca, Maxwell and Fierz--Pauli
  Equations," *Physica Scripta* **91**, 035301 (2016).
  [DOI 10.1088/0031-8949/91/3/035301](https://doi.org/10.1088/0031-8949/91/3/035301).

These references provide historical and mathematical context. Their inclusion
does not mean their conclusions are imported as assumptions: Lean checks the
repository's stated identities from explicit definitions and standard
foundations.

## Formal-verification infrastructure

- L. de Moura and S. Ullrich, "The Lean 4 Theorem Prover and Programming
  Language," in *Automated Deduction -- CADE 28*, 625--635 (2021).
  [DOI 10.1007/978-3-030-79876-5_37](https://doi.org/10.1007/978-3-030-79876-5_37).
- The mathlib Community, "The Lean Mathematical Library," in *Proceedings of
  the 9th ACM SIGPLAN International Conference on Certified Programs and
  Proofs* (2020).
  [DOI 10.1145/3372885.3373824](https://doi.org/10.1145/3372885.3373824).

Lean and Mathlib are verification infrastructure, not sources of the declared
substrate action or project-specific physical interpretation.

## What is specific to this repository

Starting from its declared reciprocal complex-`Psi`/complex-`chi` C19 action,
the repository formally derives its first variation, exact vacuum and tangent,
two transverse C19 Klein--Gordon channels, oriented cubical incidence root,
lossless four-component readout, two-copy decomposition, and the scoped
free-Dirac, Lorentz/spin, spectral, symmetry, nonrelativistic, and free-spinor
results described in `PROOF_CHAIN.md`.

That action-to-certificate integration, its exact Lean statements, and its
explicit finite-C19 obstruction/remainder analysis are the claimed
contribution.
