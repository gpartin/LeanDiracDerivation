/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.SubstrateActionVariation

/-!
# Static matter obstruction for the complete substrate action

The matter field cannot be a nonzero static equilibrium on any finite
nonnegatively weighted C19 lattice. This is a necessary constraint on
localized electron motion, not an existence or stability proof.
-/

@[expose] public section

open LeanDirac
open BigOperators

noncomputable section

namespace ElectronMotionResearch

variable {S E : Type}

def psiScaleDirection (q : State S) : State S :=
  ⟨q.psi, fun _ => c3Zero⟩

theorem site_scale_variation (q : State S) (i : S) :
    substrateSitePotentialFirstVariation chi0 q (psiScaleDirection q) i =
      density (q.chi i) * density (q.psi i) + density (q.psi i) ^ 2 := by
  have hz : c3RealPair (q.chi i) c3Zero = 0 := by
    simp [c3RealPair, c3Zero]
  have hs : c3RealPair (q.psi i) (q.psi i) = density (q.psi i) := by
    simp [c3RealPair, density, Fin.sum_univ_three, Complex.normSq]
  simp [substrateSitePotentialFirstVariation, psiScaleDirection,
    substrateRadialWellFirstVariation, hz]
  rw [hs]
  ring

theorem area_scale_variation (q : State S) (e : Bond S) :
    exteriorAreaBondFirstVariation chi0 q (psiScaleDirection q) e =
      2 * exteriorAreaBond chi0 q e := by
  have hw (i : S) :
      wedgeFirstVariation q (psiScaleDirection q) i =
        wedge (q.chi i) (q.psi i) := by
    funext k
    fin_cases k <;>
      simp [wedgeFirstVariation, psiScaleDirection, c3Add, c3Zero, wedge]
  have hd : bondAreaFirstVariation q (psiScaleDirection q) e =
      bondAreaDifference q e := by
    simp [bondAreaFirstVariation, bondAreaDifference, hw]
  have hs : c3RealPair (bondAreaDifference q e)
      (bondAreaDifference q e) = density (bondAreaDifference q e) := by
    simp [c3RealPair, density, Fin.sum_univ_three, Complex.normSq]
  unfold exteriorAreaBondFirstVariation exteriorAreaBond
  rw [hd, hs]
  change e.weight / chi0 ^ 2 * density (bondAreaDifference q e) =
    2 * (e.weight / (2 * chi0 ^ 2) * density (bondAreaDifference q e))
  ring

theorem chi_spring_scale_variation (q : State S) (e : Bond S) :
    substrateChiSpringBondFirstVariation q (psiScaleDirection q) e = 0 := by
  simp [substrateChiSpringBondFirstVariation, chiBondFirstVariation,
    psiScaleDirection, difference, c3Zero, c3RealPair]

theorem full_scale_variation [Fintype S] [Fintype E]
    (q : State S) (bond : E → Bond S) :
    substratePotentialFirstVariation chi0 q (psiScaleDirection q) bond =
      (∑ i, (density (q.chi i) * density (q.psi i) +
        density (q.psi i) ^ 2)) +
        2 * ∑ e, exteriorAreaBond chi0 q (bond e) := by
  unfold substratePotentialFirstVariation
  simp_rw [site_scale_variation, area_scale_variation,
    chi_spring_scale_variation]
  simp
  rw [Finset.mul_sum]

theorem static_stationary_has_zero_matter_density
    [Fintype S] [Fintype E] (q : State S) (bond : E → Bond S)
    (hw : ∀ e, 0 ≤ (bond e).weight)
    (hstatic : substratePotentialFirstVariation chi0 q
      (psiScaleDirection q) bond = 0) :
    ∀ i, density (q.psi i) = 0 := by
  have hlocal (i : S) : 0 ≤
      density (q.chi i) * density (q.psi i) +
        density (q.psi i) ^ 2 := by
    exact add_nonneg
      (mul_nonneg (density_nonnegative _) (density_nonnegative _))
      (sq_nonneg _)
  have harea (e : E) : 0 ≤ exteriorAreaBond chi0 q (bond e) :=
    exterior_area_bond_nonnegative chi0 q (bond e)
      (by norm_num [chi0]) (hw e)
  have hlocalSum : 0 ≤ ∑ i, (density (q.chi i) *
      density (q.psi i) + density (q.psi i) ^ 2) :=
    Finset.sum_nonneg (fun i _ => hlocal i)
  have hareaSum : 0 ≤ ∑ e, exteriorAreaBond chi0 q (bond e) :=
    Finset.sum_nonneg (fun e _ => harea e)
  rw [full_scale_variation] at hstatic
  have hzero : (∑ i, (density (q.chi i) *
      density (q.psi i) + density (q.psi i) ^ 2)) = 0 := by
    linarith
  intro i
  have each := (Finset.sum_eq_zero_iff_of_nonneg
    (fun j (_ : j ∈ Finset.univ) => hlocal j)).mp hzero i
    (Finset.mem_univ i)
  have hp := density_nonnegative (q.psi i)
  have hc := density_nonnegative (q.chi i)
  nlinarith

theorem c3_zero_of_density_zero (u : C3) (hu : density u = 0) :
    u = c3Zero := by
  change (∑ component, Complex.normSq (u component)) = 0 at hu
  have each := (Finset.sum_eq_zero_iff_of_nonneg
    (fun k (_ : k ∈ Finset.univ) => Complex.normSq_nonneg (u k))).mp hu
  funext k
  exact Complex.normSq_eq_zero.mp (each k (Finset.mem_univ k))

theorem no_nonzero_static_matter
    [Fintype S] [Fintype E] (q : State S) (bond : E → Bond S)
    (hw : ∀ e, 0 ≤ (bond e).weight)
    (hstatic : substratePotentialFirstVariation chi0 q
      (psiScaleDirection q) bond = 0) :
    ∀ i, q.psi i = c3Zero := by
  intro i
  exact c3_zero_of_density_zero _
    (static_stationary_has_zero_matter_density q bond hw hstatic i)

theorem no_nonzero_matter_at_static_critical_point
    [Fintype S] [Fintype E] (q : State S) (bond : E → Bond S)
    (hw : ∀ e, 0 ≤ (bond e).weight)
    (hstationary : ∀ direction : State S,
      HasDerivAt (fun eps : ℝ =>
        substratePotential chi0 (stateLine q direction eps) bond) 0 0) :
    ∀ i, q.psi i = c3Zero := by
  have hderiv := substrate_potential_hasDerivAt chi0 q
    (psiScaleDirection q) bond
  have hzero : substratePotentialFirstVariation chi0 q
      (psiScaleDirection q) bond = 0 :=
    hderiv.unique (hstationary (psiScaleDirection q))
  exact no_nonzero_static_matter q bond hw hzero

end ElectronMotionResearch
