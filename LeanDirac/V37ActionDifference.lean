/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

import LeanDirac.V37SharedEinsteinAction

/-!
# V3.7 Stage 4: nonlinear action difference

The V3.7 action is not a global renaming of V3.6. This module records concrete
native witnesses for both changed terms so that later transverse inheritance
cannot be mistaken for full nonlinear equality.
-/

namespace LeanDirac

noncomputable section

theorem v37_radial_well_differs_from_v36_at_twenty :
    v37SitePotential chi0 (v36RadialScalarState 20) () !=
      sitePotential chi0 (v36RadialScalarState 20) () := by
  norm_num [v37SitePotential, v37RadialWell, sitePotential,
    v36RadialScalarState, density, Fin.sum_univ_three,
    Complex.normSq, chi0]

def v37SpringWitnessState : State Bool where
  psi := fun _ _ => 0
  chi := fun site component =>
    if component = 0 then if site then (-19 : Real) else (19 : Real) else 0

def v37SpringWitnessBond : Bond Bool where
  source := false
  target := true
  weight := 1

theorem v37_spring_witness_has_positive_energy :
    v37ChiSpringBond v37SpringWitnessState v37SpringWitnessBond = 722 := by
  norm_num [v37ChiSpringBond, v37SpringWitnessState,
    v37SpringWitnessBond, difference, density, Fin.sum_univ_three,
    Complex.normSq]

theorem v36_wedge_area_is_zero_on_spring_witness :
    exteriorAreaBond chi0 v37SpringWitnessState v37SpringWitnessBond = 0 := by
  norm_num [exteriorAreaBond, v37SpringWitnessState,
    v37SpringWitnessBond, wedge, difference, density,
    Fin.sum_univ_three, Complex.normSq, chi0]

def v37EmptyBond : Empty -> Bond Unit := fun edge => nomatch edge

theorem v37_full_potential_differs_from_v36_on_single_site :
    v37Potential (Edge := Empty) chi0 (v36RadialScalarState 20)
        v37EmptyBond !=
      potential (Edge := Empty) chi0 (v36RadialScalarState 20)
        v37EmptyBond := by
  simpa [v37Potential, potential] using
    v37_radial_well_differs_from_v36_at_twenty

structure V37ActionDifferenceCertificate : Prop where
  radialDifference :
    v37SitePotential chi0 (v36RadialScalarState 20) () !=
      sitePotential chi0 (v36RadialScalarState 20) ()
  springPresent :
    v37ChiSpringBond v37SpringWitnessState v37SpringWitnessBond = 722
  oldWedgeBlindToWitness :
    exteriorAreaBond chi0 v37SpringWitnessState v37SpringWitnessBond = 0
  fullPotentialDifference :
    v37Potential (Edge := Empty) chi0 (v36RadialScalarState 20)
        v37EmptyBond !=
      potential (Edge := Empty) chi0 (v36RadialScalarState 20)
        v37EmptyBond

theorem v37_action_difference : V37ActionDifferenceCertificate where
  radialDifference := v37_radial_well_differs_from_v36_at_twenty
  springPresent := v37_spring_witness_has_positive_energy
  oldWedgeBlindToWitness := v36_wedge_area_is_zero_on_spring_witness
  fullPotentialDifference :=
    v37_full_potential_differs_from_v36_on_single_site

#print axioms v37_action_difference

end
end LeanDirac
