/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.SpinorSectorBasis
public import LeanDirac.CovariantSpinSums
public import LeanDirac.MomentumHelicity
public import LeanDirac.NonforwardGordon
public import LeanDirac.PropagatorResidues

/-!
# complete covariant free-spinor closure

This certificate packages the covariant-spinor handoffs. It extends the
free-fermion and free-spinor certificates. The scope remains the free
linearized sector of the declared action.
-/

@[expose] public section


namespace LeanDirac

/-- Certificate combining the covariant free-spinor equation, spin sums, residues, and antiparticle branch. -/
structure CompleteCovariantFreeSpinorCertificate : Prop where
  priorFreeSpinor : CompleteFreeSpinorCertificate
  covariantSpinors : CovariantSpinorCertificate
  sectorBasis : SpinorSectorBasisCertificate
  covariantSpinSums : CovariantSpinSumCertificate
  momentumHelicity : MomentumHelicityCertificate
  nonforwardGordon : NonforwardGordonCertificate
  propagatorResidues : CovariantSpinorPropagatorResidueCertificate

theorem complete_covariant_free_spinor :
    CompleteCovariantFreeSpinorCertificate where
  priorFreeSpinor := complete_free_spinor
  covariantSpinors := covariant_spinor_covariant_spinors
  sectorBasis := covariant_spinor_spinor_sector_basis
  covariantSpinSums := covariant_spinor_covariant_spin_sums
  momentumHelicity := covariant_spinor_momentum_helicity
  nonforwardGordon := covariant_spinor_nonforward_gordon
  propagatorResidues := covariant_spinor_propagator_residues

end LeanDirac
