/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

import LeanDirac.V37NativeAction
import LeanDirac.NativeVariation

/-!
# V3.7 Stage 2: native first variation

This module differentiates the V3.7 potential directly. It remains upstream
of every Dirac, Clifford, spinor, and cumulative completion theorem.
-/

namespace LeanDirac

noncomputable section
open BigOperators

def v37RadialWellFirstVariation (chi0Value rhoChi chiPair : Real) : Real :=
  3 * (rhoChi - chi0Value^2)^5 / chi0Value^8 * chiPair

theorem v37_radial_well_hasDerivAt
    (chi0Value : Real) (state direction : State Site) (site : Site) :
    AnalyticHasDerivAt
      (fun eps : Real => v37RadialWell chi0Value
        (density ((stateLine state direction eps).chi site)))
      (v37RadialWellFirstVariation chi0Value
        (density (state.chi site))
        (c3RealPair (state.chi site) (direction.chi site))) 0 := by
  have hChi := density_quadratic_line_hasDerivAt
    (state.chi site) (direction.chi site) c3Zero
  have hChi' : AnalyticHasDerivAt
      (fun eps : Real => density ((stateLine state direction eps).chi site))
      (2 * c3RealPair (state.chi site) (direction.chi site)) 0 := by
    convert hChi using 1
    funext eps
    simp [stateLine, c3Line, c3QuadraticLine]
  have h := ((hChi'.sub_const (chi0Value^2)).pow 6).div_const
    (4 * chi0Value^8)
  convert h using 1
  · funext eps
    simp [v37RadialWell, Pi.pow_apply]
  · unfold v37RadialWellFirstVariation
    simp [stateLine, c3Line]
    ring

def v37SitePotentialFirstVariation (chi0Value : Real)
    (state direction : State Site) (site : Site) : Real :=
  let rhoPsi := density (state.psi site)
  let rhoChi := density (state.chi site)
  v37RadialWellFirstVariation chi0Value rhoChi
      (c3RealPair (state.chi site) (direction.chi site)) +
    rhoPsi * c3RealPair (state.chi site) (direction.chi site) +
    (rhoChi + rhoPsi) *
      c3RealPair (state.psi site) (direction.psi site)

theorem v37_site_potential_hasDerivAt (chi0Value : Real)
    (state direction : State Site) (site : Site) :
    AnalyticHasDerivAt
      (fun eps : Real =>
        v37SitePotential chi0Value (stateLine state direction eps) site)
      (v37SitePotentialFirstVariation chi0Value state direction site) 0 := by
  have hRadial := v37_radial_well_hasDerivAt
    chi0Value state direction site
  have hChi := density_quadratic_line_hasDerivAt
    (state.chi site) (direction.chi site) c3Zero
  have hPsi := density_quadratic_line_hasDerivAt
    (state.psi site) (direction.psi site) c3Zero
  have hChi' : AnalyticHasDerivAt
      (fun eps : Real => density ((stateLine state direction eps).chi site))
      (2 * c3RealPair (state.chi site) (direction.chi site)) 0 := by
    convert hChi using 1
    funext eps
    simp [stateLine, c3Line, c3QuadraticLine]
  have hPsi' : AnalyticHasDerivAt
      (fun eps : Real => density ((stateLine state direction eps).psi site))
      (2 * c3RealPair (state.psi site) (direction.psi site)) 0 := by
    convert hPsi using 1
    funext eps
    simp [stateLine, c3Line, c3QuadraticLine]
  have h := (hRadial.add ((hChi'.mul hPsi').div_const 2)).add
    ((hPsi'.pow 2).div_const 4)
  convert h using 1
  · funext eps
    simp [v37SitePotential, Pi.add_apply, Pi.mul_apply, Pi.pow_apply]
  · unfold v37SitePotentialFirstVariation
    dsimp
    simp [stateLine, c3Line]
    ring

def chiBondDifference (state : State Site) (edge : Bond Site) : C3 :=
  difference (state.chi edge.source) (state.chi edge.target)

def chiBondFirstVariation (direction : State Site) (edge : Bond Site) : C3 :=
  difference (direction.chi edge.source) (direction.chi edge.target)

theorem chi_bond_state_line_exact (state direction : State Site)
    (edge : Bond Site) (eps : Real) :
    chiBondDifference (stateLine state direction eps) edge =
      c3Line (chiBondDifference state edge)
        (chiBondFirstVariation direction edge) eps := by
  funext component
  simp [chiBondDifference, chiBondFirstVariation, stateLine, c3Line,
    c3Add, c3ScaleReal, difference]
  ring

def v37ChiSpringBondFirstVariation
    (state direction : State Site) (edge : Bond Site) : Real :=
  edge.weight * c3RealPair (chiBondDifference state edge)
    (chiBondFirstVariation direction edge)

theorem v37_chi_spring_bond_hasDerivAt
    (state direction : State Site) (edge : Bond Site) :
    AnalyticHasDerivAt
      (fun eps : Real =>
        v37ChiSpringBond (stateLine state direction eps) edge)
      (v37ChiSpringBondFirstVariation state direction edge) 0 := by
  have hDensity := density_quadratic_line_hasDerivAt
    (chiBondDifference state edge)
    (chiBondFirstVariation direction edge) c3Zero
  have hLine : AnalyticHasDerivAt
      (fun eps : Real => density
        (chiBondDifference (stateLine state direction eps) edge))
      (2 * c3RealPair (chiBondDifference state edge)
        (chiBondFirstVariation direction edge)) 0 := by
    convert hDensity using 1
    funext eps
    rw [chi_bond_state_line_exact]
    simp [c3Line, c3QuadraticLine]
  have h := HasDerivAt.const_mul (edge.weight / 2) hLine
  convert h using 1
  · funext eps
    simp [v37ChiSpringBond, chiBondDifference]
  · unfold v37ChiSpringBondFirstVariation
    ring

def v37PotentialFirstVariation [Fintype Site] [Fintype Edge]
    (chi0Value : Real) (state direction : State Site)
    (bond : Edge -> Bond Site) : Real :=
  (Finset.univ.sum fun site =>
    v37SitePotentialFirstVariation chi0Value state direction site) +
  (Finset.univ.sum fun edge =>
    exteriorAreaBondFirstVariation chi0Value state direction (bond edge)) +
  Finset.univ.sum fun edge =>
    v37ChiSpringBondFirstVariation state direction (bond edge)

theorem v37_potential_hasDerivAt [Fintype Site] [Fintype Edge]
    (chi0Value : Real) (state direction : State Site)
    (bond : Edge -> Bond Site) :
    AnalyticHasDerivAt
      (fun eps : Real =>
        v37Potential chi0Value (stateLine state direction eps) bond)
      (v37PotentialFirstVariation chi0Value state direction bond) 0 := by
  have hsites := HasDerivAt.fun_sum
    (u := Finset.univ)
    (fun site _ =>
      v37_site_potential_hasDerivAt chi0Value state direction site)
  have hareas := HasDerivAt.fun_sum
    (u := Finset.univ)
    (fun edge _ => exterior_area_bond_hasDerivAt
      chi0Value state direction (bond edge))
  have hsprings := HasDerivAt.fun_sum
    (u := Finset.univ)
    (fun edge _ => v37_chi_spring_bond_hasDerivAt
      state direction (bond edge))
  have h := (hsites.add hareas).add hsprings
  convert h using 1
  · funext eps
    simp [v37Potential]
  · rfl

structure V37NativeVariationCertificate : Prop where
  siteVariation : forall (chi0Value : Real)
    (state direction : State Site) (site : Site),
    AnalyticHasDerivAt
      (fun eps : Real =>
        v37SitePotential chi0Value (stateLine state direction eps) site)
      (v37SitePotentialFirstVariation chi0Value state direction site) 0
  springVariation : forall (state direction : State Site) (edge : Bond Site),
    AnalyticHasDerivAt
      (fun eps : Real =>
        v37ChiSpringBond (stateLine state direction eps) edge)
      (v37ChiSpringBondFirstVariation state direction edge) 0
  potentialVariation : forall {VariationSite VariationEdge : Type}
    [Fintype VariationSite] [Fintype VariationEdge]
    (chi0Value : Real) (state direction : State VariationSite)
    (bond : VariationEdge -> Bond VariationSite),
    AnalyticHasDerivAt
      (fun eps : Real =>
        v37Potential chi0Value (stateLine state direction eps) bond)
      (v37PotentialFirstVariation chi0Value state direction bond) 0

theorem v37_native_variation : V37NativeVariationCertificate where
  siteVariation := v37_site_potential_hasDerivAt
  springVariation := v37_chi_spring_bond_hasDerivAt
  potentialVariation := v37_potential_hasDerivAt

#print axioms v37_potential_hasDerivAt
#print axioms v37_native_variation

end
end LeanDirac
