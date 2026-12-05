/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

import LeanDirac.V37ActionDifference

/-!
# V3.7 Stage 5: exact free-transverse action compatibility

On the finite-periodic transverse family used in the cumulative Dirac chain,
chi remains the same uniform axial vacuum at every site. The new radial term
and direct chi spring therefore vanish exactly. V3.7 and V3.6 agree on this
restricted family for every perturbation amplitude, before taking a tangent
or continuum limit.
-/

namespace LeanDirac

noncomputable section

theorem v37_uniform_axial_vacuum_site_potential_zero
    (r : Real) (site : Site) :
    v37SitePotential r (uniformAxialVacuum r) site = 0 := by
  simp [v37SitePotential, v37RadialWell, uniformAxialVacuum, density,
    Fin.sum_univ_succ, Complex.normSq, pow_two]

theorem v37_uniform_axial_vacuum_chi_spring_zero
    (r : Real) (edge : Bond Site) :
    v37ChiSpringBond (uniformAxialVacuum r) edge = 0 := by
  simp [v37ChiSpringBond, uniformAxialVacuum, difference, density]

theorem v37_uniform_axial_vacuum_potential_zero
    [Fintype Site] [Fintype Edge]
    (r : Real) (bond : Edge -> Bond Site) :
    v37Potential r (uniformAxialVacuum r) bond = 0 := by
  simp [v37Potential, v37_uniform_axial_vacuum_site_potential_zero,
    uniform_axial_vacuum_bond_zero,
    v37_uniform_axial_vacuum_chi_spring_zero]

theorem v37_uniform_axial_vacuum_is_global_minimum
    [Fintype Site] [Fintype Edge]
    (r : Real) (hr : 0 < r) (bond : Edge -> Bond Site)
    (hweight : forall edge, 0 <= (bond edge).weight) (state : State Site) :
    v37Potential r (uniformAxialVacuum r) bond <=
      v37Potential r state bond := by
  rw [v37_uniform_axial_vacuum_potential_zero]
  exact v37_potential_nonnegative r state bond hr hweight

theorem v37_uniform_transverse_site_potential_eq_v36
    (r eps : Real) (f g : Site -> Complex) (site : Site) :
    v37SitePotential r (uniformTransverseState r eps f g) site =
      sitePotential r (uniformTransverseState r eps f g) site := by
  unfold v37SitePotential v37RadialWell sitePotential
  rw [uniform_transverse_psi_density, uniform_transverse_chi_density]
  ring

theorem v37_uniform_transverse_chi_spring_zero
    (r eps : Real) (f g : Site -> Complex) (edge : Bond Site) :
    v37ChiSpringBond (uniformTransverseState r eps f g) edge = 0 := by
  simp [v37ChiSpringBond, uniformTransverseState, difference, density]

theorem v37_uniform_transverse_potential_eq_v36
    [Fintype Site] [Fintype Edge]
    (r eps : Real) (f g : Site -> Complex) (bond : Edge -> Bond Site) :
    v37Potential r (uniformTransverseState r eps f g) bond =
      potential r (uniformTransverseState r eps f g) bond := by
  unfold v37Potential potential
  simp_rw [v37_uniform_transverse_site_potential_eq_v36,
    v37_uniform_transverse_chi_spring_zero]
  simp

theorem v37_uniform_transverse_lagrangian_eq_v36
    [Fintype Site] [Fintype Edge]
    (r B eps : Real) (f g fDot gDot : Site -> Complex)
    (bond : Edge -> Bond Site) :
    v37Lagrangian r B
        (uniformTransverseState r eps f g)
        (uniformTransverseVelocity eps fDot gDot) bond =
      lagrangian r B
        (uniformTransverseState r eps f g)
        (uniformTransverseVelocity eps fDot gDot) bond := by
  unfold v37Lagrangian lagrangian
  rw [v37_uniform_transverse_potential_eq_v36]

theorem v37_uniform_transverse_site_first_variation_eq_v36
    (r eps : Real) (f g : Site -> Complex)
    (direction : State Site) (site : Site) :
    v37SitePotentialFirstVariation r
        (uniformTransverseState r eps f g) direction site =
      sitePotentialFirstVariation r
        (uniformTransverseState r eps f g) direction site := by
  unfold v37SitePotentialFirstVariation
    v37RadialWellFirstVariation sitePotentialFirstVariation
  dsimp
  rw [uniform_transverse_psi_density, uniform_transverse_chi_density]
  ring

theorem v37_uniform_transverse_spring_first_variation_zero
    (r eps : Real) (f g : Site -> Complex)
    (direction : State Site) (edge : Bond Site) :
    v37ChiSpringBondFirstVariation
      (uniformTransverseState r eps f g) direction edge = 0 := by
  simp [v37ChiSpringBondFirstVariation, chiBondDifference,
    uniformTransverseState, difference, c3RealPair]

theorem v37_uniform_transverse_potential_first_variation_eq_v36
    [Fintype Site] [Fintype Edge]
    (r eps : Real) (f g : Site -> Complex)
    (direction : State Site) (bond : Edge -> Bond Site) :
    v37PotentialFirstVariation r
        (uniformTransverseState r eps f g) direction bond =
      potentialFirstVariation r
        (uniformTransverseState r eps f g) direction bond := by
  unfold v37PotentialFirstVariation potentialFirstVariation
  simp_rw [v37_uniform_transverse_site_first_variation_eq_v36,
    v37_uniform_transverse_spring_first_variation_zero]
  simp

theorem v37_periodic_transverse_component_first_variation_eq_v36
    {L : Nat} [NeZero L] [Fintype Edge]
    (r eps : Real) (component : PeriodicTransverseChannel)
    (field : PeriodicCubicSite L -> Complex)
    (direction : State (PeriodicCubicSite L))
    (bond : Edge -> Bond (PeriodicCubicSite L)) :
    v37PotentialFirstVariation r
        (periodicTransverseComponentState r eps component field)
        direction bond =
      potentialFirstVariation r
        (periodicTransverseComponentState r eps component field)
        direction bond := by
  unfold periodicTransverseComponentState
  split <;>
    exact v37_uniform_transverse_potential_first_variation_eq_v36
      r eps _ _ direction bond

theorem periodic_v37_lagrangian_eq_v36
    {L : Nat} [NeZero L] {momentum : LatticeMomentum}
    (r B eps : Real) (mode : PeriodicC19FourierMode L momentum)
    (position velocity : UniformCell2) :
    v37C19Lagrangian r B
        (periodicModeState r eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L) =
      c19Lagrangian r B
        (periodicModeState r eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L) := by
  exact v37_uniform_transverse_lagrangian_eq_v36
    r B eps
    (periodicModeField mode (position 0))
    (periodicModeField mode (position 1))
    (periodicModeField mode (velocity 0))
    (periodicModeField mode (velocity 1))
    (c19Bond (periodicC19Geometry L))

theorem periodic_v37_research_lagrangian_eq_v36
    {L : Nat} [NeZero L] {momentum : LatticeMomentum}
    (eps : Real) (mode : PeriodicC19FourierMode L momentum)
    (position velocity : UniformCell2) :
    v37ResearchC19Lagrangian
        (periodicModeState chi0 eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L) =
      v36ResearchC19Lagrangian
        (periodicModeState chi0 eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L) := by
  exact periodic_v37_lagrangian_eq_v36
    chi0 chiKineticNormalization eps mode position velocity

structure V37TransverseActionCompatibilityCertificate : Prop where
  vacuumZero : forall {VacuumSite VacuumEdge : Type}
    [Fintype VacuumSite] [Fintype VacuumEdge]
    (r : Real) (bond : VacuumEdge -> Bond VacuumSite),
    v37Potential r (uniformAxialVacuum r) bond = 0
  vacuumGlobalMinimum : forall {VacuumSite VacuumEdge : Type}
    [Fintype VacuumSite] [Fintype VacuumEdge]
    (r : Real) (_hr : 0 < r) (bond : VacuumEdge -> Bond VacuumSite)
    (_hweight : forall edge, 0 <= (bond edge).weight)
    (state : State VacuumSite),
    v37Potential r (uniformAxialVacuum r) bond <=
      v37Potential r state bond
  siteEquality : forall (r eps : Real) (f g : Site -> Complex) (site : Site),
    v37SitePotential r (uniformTransverseState r eps f g) site =
      sitePotential r (uniformTransverseState r eps f g) site
  springVanishes : forall (r eps : Real) (f g : Site -> Complex)
    (edge : Bond Site),
    v37ChiSpringBond (uniformTransverseState r eps f g) edge = 0
  firstVariationEquality : forall {VariationSite VariationEdge : Type}
    [Fintype VariationSite] [Fintype VariationEdge]
    (r eps : Real) (f g : VariationSite -> Complex)
    (direction : State VariationSite)
    (bond : VariationEdge -> Bond VariationSite),
    v37PotentialFirstVariation r
        (uniformTransverseState r eps f g) direction bond =
      potentialFirstVariation r
        (uniformTransverseState r eps f g) direction bond
  finitePeriodicEquality : forall {L : Nat} [NeZero L]
    {momentum : LatticeMomentum} (eps : Real)
    (mode : PeriodicC19FourierMode L momentum)
    (position velocity : UniformCell2),
    v37ResearchC19Lagrangian
        (periodicModeState chi0 eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L) =
      v36ResearchC19Lagrangian
        (periodicModeState chi0 eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L)

theorem v37_transverse_action_compatibility :
    V37TransverseActionCompatibilityCertificate where
  vacuumZero := v37_uniform_axial_vacuum_potential_zero
  vacuumGlobalMinimum := v37_uniform_axial_vacuum_is_global_minimum
  siteEquality := v37_uniform_transverse_site_potential_eq_v36
  springVanishes := v37_uniform_transverse_chi_spring_zero
  firstVariationEquality :=
    v37_uniform_transverse_potential_first_variation_eq_v36
  finitePeriodicEquality := periodic_v37_research_lagrangian_eq_v36

#print axioms v37_transverse_action_compatibility

end
end LeanDirac
