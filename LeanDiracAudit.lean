/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.LorentzSpin
public import LeanDirac.EnvironmentAudit
public import LeanDirac.CompleteDiracDerivation
public import LeanDirac.RealToComplexSpinor

@[expose] public section


/-! Compiled-environment audit for the complete derivation. -/

#audit_lean_dirac_environment
#print axioms LeanDirac.complete_first_principles_free_dirac
#print axioms LeanDirac.lorentz_spin_half_from_native_action
#print axioms LeanDirac.substrate_action
#print axioms LeanDirac.substrate_action_variation
#print axioms LeanDirac.substrate_transverse_action_compatibility
#print axioms LeanDirac.substrate_action_mode_to_free_dirac
#print axioms LeanDirac.complete_dirac_derivation
#print axioms LeanDirac.realCubeK_square
#print axioms LeanDirac.realCubeK_hamiltonian
#print axioms LeanDirac.realCube_spin_half
#print axioms LeanDirac.realCube_free_dirac_iff
#print axioms LeanDirac.realCube_turn_square
#print axioms LeanDirac.realCube_dirac_trajectory_iff
