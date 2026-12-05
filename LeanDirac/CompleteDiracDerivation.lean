/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.SubstrateActionFreeDirac
public import LeanDirac.CompleteCovariantObservables

@[expose] public section


/-!
# Complete Dirac derivation

This certificate packages the single production proof chain from the
substrate action and its derived first variation to the free transverse
linearized Dirac result and the downstream free-particle consequences.
-/

namespace LeanDirac

structure CompleteDiracDerivationCertificate : Prop where
  action : SubstrateActionCertificate
  variation : SubstrateActionVariationCertificate
  normalization : CubicalVectorBivectorIsometryCertificate
  exactTransverseRestriction : TransverseActionCompatibilityCertificate
  freeDirac : SubstrateActionFreeDiracCertificate
  freeConsequences : CompleteCovariantObservablesCertificate
  directActionResult : SubstrateActionModeToFreeDirac

theorem complete_dirac_derivation :
    CompleteDiracDerivationCertificate where
  action := substrate_action
  variation := substrate_action_variation
  normalization := cubical_vector_bivector_isometry
  exactTransverseRestriction := substrate_transverse_action_compatibility
  freeDirac := substrate_action_free_dirac
  freeConsequences := complete_covariant_observables
  directActionResult := substrate_action_mode_to_free_dirac

end LeanDirac
