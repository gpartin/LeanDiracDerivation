/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.CompleteDiracDerivation
public import LeanDirac.RealToComplexSpinor
public import LeanDirac.ComplexStructureSelection
public import LeanDirac.FiniteFramePairing
public import LeanDirac.ReviewedIdentities
public import LeanDirac.SpectralTails
public import LeanDirac.PhyslibComparison
public import LeanDirac.TauCetiComparison
public import LeanDirac.Zitterbewegung
public import LeanDirac.PhaseHarmonyAndVelocityVariance
public import LeanDirac.FiniteStepPacketRecovery
public import LeanDirac.ZitterProjectiveCycle

@[expose] public section


/-!
Production facade for the proof chain from the declared two-field C19 action
to the free linearized Dirac equation, its cubical Lorentz and spin-one-half
representation, and the scoped free-fermion, spinor, and covariant-observable
consequences derived downstream.  The current sixth-power-plus-chi-spring
substrate action and the retained quartic reference action are not globally
identical; the production theorem proves their exact agreement only on the
selected uniform-vacuum transverse family used by the free derivation.
-/
