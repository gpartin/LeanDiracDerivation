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
public import LeanDirac.ComplexStructureSelection
public import LeanDirac.FiniteFramePairing
public import LeanDirac.ReviewedIdentities
public import LeanDirac.SpectralTails
public import LeanDirac.PhyslibComparison
public import LeanDirac.TauCetiComparison
public import LeanDirac.Zitterbewegung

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
#print axioms LeanDirac.cubeCommutes_iff_modes
#print axioms LeanDirac.cube_commutant_classification
#print axioms LeanDirac.CubeQuat.act_prod
#print axioms LeanDirac.CubeCommutes.unit
#print axioms LeanDirac.cube_complex_sphere
#print axioms LeanDirac.CubeQuat.perpendicular_iff
#print axioms LeanDirac.cube_two_generators
#print axioms LeanDirac.cubePair_action
#print axioms LeanDirac.CubeComplex.isometry
#print axioms LeanDirac.cube_orientation_covariance
#print axioms LeanDirac.cube_sphere_trajectory
#print axioms LeanDirac.CubeQuat.residual_circle
#print axioms LeanDirac.cube_center
#print axioms LeanDirac.cube_no_preferred_unit
#print axioms LeanDirac.cube_axis_choices
#print axioms LeanDirac.cube_oriented_entry

#check LeanDirac.normalized_positive_frequency_is_energy_eigenstate
#print axioms LeanDirac.free_phase_gap
#print axioms LeanDirac.positive_native_generator
#print axioms LeanDirac.tangent_eigenstate
#print axioms LeanDirac.oscillation_band
#print axioms LeanDirac.positive_packet_convergence

#print axioms LeanDirac.PhyslibComparison.positive_slash
#print axioms LeanDirac.PhyslibComparison.finite_native_fields

#print axioms LeanDirac.TauCetiComparison.gamma_time
#print axioms LeanDirac.TauCetiComparison.gamma_space
#print axioms LeanDirac.TauCetiComparison.finite_native_fields
#print axioms LeanDirac.TauCetiComparison.positive_phase_preimage
#print axioms LeanDirac.TauCetiComparison.positive_slash
#print axioms LeanDirac.TauCetiComparison.two_native_copies_shell
#print axioms LeanDirac.TauCetiComparison.moving_native_witness
#print axioms LeanDirac.TauCetiComparison.hamiltonian_eq
#print axioms LeanDirac.TauCetiComparison.both_native_hamiltonians

#print axioms LeanDirac.Zitterbewegung.periodic_rest_action
#print axioms LeanDirac.Zitterbewegung.rest_eigenbranches
#print axioms LeanDirac.Zitterbewegung.density_one
#print axioms LeanDirac.Zitterbewegung.pure_branch_currents_zero
#print axioms LeanDirac.Zitterbewegung.trajectory_derivative
#print axioms LeanDirac.Zitterbewegung.velocity_cross_term
#print axioms LeanDirac.Zitterbewegung.position_derivative
#print axioms LeanDirac.Zitterbewegung.frequency_and_amplitude
