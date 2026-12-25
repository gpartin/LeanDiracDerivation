/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.ElectronRotatingProfile

/-! The two adjacent native kinetic links and the full V3.7 potential. -/

@[expose] public section

open LeanDirac BigOperators
noncomputable section
namespace ElectronMotionResearch

variable {S E : Type}

private theorem density_forward_line_hasDerivAt (u v w : C3) :
    AnalyticHasDerivAt
      (fun eps : ℝ => density (difference u (c3Line v w eps)))
      (2 * c3RealPair (difference u v) w) 0 := by
  convert density_quadratic_line_hasDerivAt (difference u v) w c3Zero using 1
  funext eps
  congr 1
  funext i
  simp [difference, c3Line, c3QuadraticLine, c3Add, c3ScaleReal, c3Zero]
  ring

/-- The squared differences on the two time links, with the equal-grade
kinetic metric. Multiplication by the time step converts this to the kinetic
part of the ordinary discrete action. -/
def twoLinkKinetic [Fintype S] (p q r : LeanDirac.State S) : ℝ :=
  ((∑ x, density (difference (p.psi x) (q.psi x))) +
   (∑ x, density (difference (r.psi x) (q.psi x))) +
   (∑ x, density (difference (p.chi x) (q.chi x))) +
   (∑ x, density (difference (r.chi x) (q.chi x)))) / 2

def twoLinkKineticVariation [Fintype S] (p q r d : LeanDirac.State S) : ℝ :=
  (∑ x, c3RealPair (difference (p.psi x) (q.psi x)) (d.psi x)) +
  (∑ x, c3RealPair (difference (r.psi x) (q.psi x)) (d.psi x)) +
  (∑ x, c3RealPair (difference (p.chi x) (q.chi x)) (d.chi x)) +
  (∑ x, c3RealPair (difference (r.chi x) (q.chi x)) (d.chi x))

theorem two_link_kinetic_hasDerivAt [Fintype S]
    (p q r d : LeanDirac.State S) :
    AnalyticHasDerivAt
      (fun eps : ℝ => twoLinkKinetic p (stateLine q d eps) r)
      (twoLinkKineticVariation p q r d) 0 := by
  have hp1 := HasDerivAt.fun_sum (u := (Finset.univ : Finset S))
    (fun x _ => density_forward_line_hasDerivAt (p.psi x) (q.psi x) (d.psi x))
  have hp2 := HasDerivAt.fun_sum (u := (Finset.univ : Finset S))
    (fun x _ => density_forward_line_hasDerivAt (r.psi x) (q.psi x) (d.psi x))
  have hc1 := HasDerivAt.fun_sum (u := (Finset.univ : Finset S))
    (fun x _ => density_forward_line_hasDerivAt (p.chi x) (q.chi x) (d.chi x))
  have hc2 := HasDerivAt.fun_sum (u := (Finset.univ : Finset S))
    (fun x _ => density_forward_line_hasDerivAt (r.chi x) (q.chi x) (d.chi x))
  have h := (((hp1.add hp2).add hc1).add hc2).div_const 2
  convert h using 1
  · funext eps
    simp [twoLinkKinetic, stateLine]
  · simp [twoLinkKineticVariation, ← Finset.mul_sum]
    ring

/-- The two-link discrete action, multiplied by the nonzero time step.
The omitted endpoint potentials are constant under middle-state variation. -/
def scaledTwoStepAction [Fintype S] [Fintype E]
    (h : ℝ) (p q r : LeanDirac.State S) (bond : E → Bond S) : ℝ :=
  twoLinkKinetic p q r - h ^ 2 * substratePotential chi0 q bond

def scaledTwoStepVariation [Fintype S] [Fintype E]
    (h : ℝ) (p q r d : LeanDirac.State S) (bond : E → Bond S) : ℝ :=
  twoLinkKineticVariation p q r d -
    h ^ 2 * substratePotentialFirstVariation chi0 q d bond

theorem scaled_two_step_action_hasDerivAt [Fintype S] [Fintype E]
    (h : ℝ) (p q r d : LeanDirac.State S) (bond : E → Bond S) :
    AnalyticHasDerivAt
      (fun eps : ℝ => scaledTwoStepAction h p (stateLine q d eps) r bond)
      (scaledTwoStepVariation h p q r d bond) 0 := by
  have hk := two_link_kinetic_hasDerivAt p q r d
  have hp := substrate_potential_hasDerivAt chi0 q d bond
  have hd := hk.sub (HasDerivAt.const_mul (h ^ 2) hp)
  convert hd using 1
  · funext eps
    rfl
  · rfl

private theorem pair_scale_left (a : ℝ) (u v : C3) :
    c3RealPair (fun i => (a : ℂ) * u i) v = a * c3RealPair u v := by
  unfold c3RealPair
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp [Complex.mul_re, Complex.mul_im]
  ring

private theorem pair_two_differences (a b c d : C3) :
    c3RealPair (difference a b) d + c3RealPair (difference c b) d =
      -c3RealPair (fun i => c i - 2 * b i + a i) d := by
  unfold c3RealPair
  simp only [← Finset.sum_add_distrib, ← Finset.sum_neg_distrib]
  apply Finset.sum_congr rfl
  intro i _
  simp [difference, Complex.add_re, Complex.sub_re]
  ring

private theorem pair_two_differences_centered (h : ℝ) (hh : h ≠ 0)
    (a b c d : C3) :
    c3RealPair (difference a b) d + c3RealPair (difference c b) d =
      -h ^ 2 * c3RealPair
        (fun i => (c i - 2 * b i + a i) / (h ^ 2 : ℂ)) d := by
  rw [pair_two_differences]
  have hden : (h ^ 2 : ℂ) ≠ 0 := by
    exact_mod_cast pow_ne_zero 2 hh
  have hv : (fun i => c i - 2 * b i + a i) =
      (fun i => (h ^ 2 : ℂ) * ((c i - 2 * b i + a i) / (h ^ 2 : ℂ))) := by
    funext i
    field_simp [hden, hh]
  rw [hv, ← Complex.ofReal_pow, pair_scale_left]
  ring

theorem two_link_kinetic_variation_eq_centered [Fintype S]
    (h : ℝ) (hh : h ≠ 0) (p q r d : LeanDirac.State S) :
    twoLinkKineticVariation p q r d =
      -h ^ 2 * nativeInertiaPair (nativeCentered h p q r) d := by
  have hp (x : S) := pair_two_differences_centered h hh
    (p.psi x) (q.psi x) (r.psi x) (d.psi x)
  have hc (x : S) := pair_two_differences_centered h hh
    (p.chi x) (q.chi x) (r.chi x) (d.chi x)
  calc
    twoLinkKineticVariation p q r d =
        (∑ x, (c3RealPair (difference (p.psi x) (q.psi x)) (d.psi x) +
          c3RealPair (difference (r.psi x) (q.psi x)) (d.psi x))) +
        (∑ x, (c3RealPair (difference (p.chi x) (q.chi x)) (d.chi x) +
          c3RealPair (difference (r.chi x) (q.chi x)) (d.chi x))) := by
      simp [twoLinkKineticVariation, Finset.sum_add_distrib]
      ring
    _ = (∑ x, -h ^ 2 * c3RealPair
          (fun i => (r.psi x i - 2 * q.psi x i + p.psi x i) / (h ^ 2 : ℂ))
          (d.psi x)) +
        (∑ x, -h ^ 2 * c3RealPair
          (fun i => (r.chi x i - 2 * q.chi x i + p.chi x i) / (h ^ 2 : ℂ))
          (d.chi x)) := by
      simp_rw [hp, hc]
    _ = -h ^ 2 * nativeInertiaPair (nativeCentered h p q r) d := by
      change
        (∑ x, -h ^ 2 * c3RealPair ((nativeCentered h p q r).psiDot x) (d.psi x)) +
        (∑ x, -h ^ 2 * c3RealPair ((nativeCentered h p q r).chiDot x) (d.chi x)) =
        -h ^ 2 * ((∑ x, c3RealPair ((nativeCentered h p q r).psiDot x) (d.psi x)) +
          (∑ x, c3RealPair ((nativeCentered h p q r).chiDot x) (d.chi x)))
      simp only [mul_add, Finset.mul_sum]

theorem scaled_two_step_variation_eq_balance [Fintype S] [Fintype E]
    (h : ℝ) (hh : h ≠ 0) (p q r d : LeanDirac.State S)
    (bond : E → Bond S) :
    scaledTwoStepVariation h p q r d bond =
      -h ^ 2 * (nativeInertiaPair (nativeCentered h p q r) d +
        substratePotentialFirstVariation chi0 q d bond) := by
  rw [scaledTwoStepVariation, two_link_kinetic_variation_eq_centered h hh]
  ring

/-- Stationarity means zero directional derivative of the actual scaled
two-link action with respect to the middle native state. -/
def scaledTwoStepStationary [Fintype S] [Fintype E]
    (h : ℝ) (p q r : LeanDirac.State S) (bond : E → Bond S) : Prop :=
  ∀ d : LeanDirac.State S,
    AnalyticHasDerivAt
      (fun eps : ℝ => scaledTwoStepAction h p (stateLine q d eps) r bond) 0 0

theorem discrete_action_stationarity_iff_centered [Fintype S] [Fintype E]
    (h : ℝ) (hh : h ≠ 0) (p q r : LeanDirac.State S)
    (bond : E → Bond S) :
    scaledTwoStepStationary h p q r bond ↔
      nativeCenteredBalance h p q r bond := by
  constructor
  · intro hs d
    have hz := (scaled_two_step_action_hasDerivAt h p q r d bond).unique (hs d)
    rw [scaled_two_step_variation_eq_balance h hh] at hz
    have hn : -(h ^ 2) ≠ 0 := neg_ne_zero.mpr (pow_ne_zero 2 hh)
    exact (mul_eq_zero.mp hz).resolve_left hn
  · intro hs d
    have hz : scaledTwoStepVariation h p q r d bond = 0 := by
      rw [scaled_two_step_variation_eq_balance h hh, hs d]
      ring
    simpa only [hz] using scaled_two_step_action_hasDerivAt h p q r d bond

/-- The earlier rotating-profile condition is precisely stationarity of
the complete two-link native action, with no imposed carrier force. -/
theorem turning_profile_stationarity_iff [Fintype S] [Fintype E]
    (h : ℝ) (hh : h ≠ 0) (q : LeanDirac.State S)
    (bond : E → Bond S) (ap bp ac bc : ℝ) :
    scaledTwoStepStationary h
      (turningPrevious q ap bp ac bc) q (turningNext q ap bp ac bc) bond ↔
    ∀ d : LeanDirac.State S,
      substratePotentialFirstVariation chi0 q d bond =
        (2 * (1 - ap) / h ^ 2) *
          (∑ i, c3RealPair (q.psi i) (d.psi i)) +
        (2 * (1 - ac) / h ^ 2) *
          (∑ i, c3RealPair (q.chi i) (d.chi i)) := by
  rw [discrete_action_stationarity_iff_centered h hh,
    turning_profile_equations_iff]

/-- Any nonzero rotating matter profile must lower the native chi density
below its matter turning coefficient at an occupied site. This is a necessary
condition, not an existence theorem. -/
theorem turning_profile_requires_occupied_chi_well [Fintype S] [Fintype E]
    (q : LeanDirac.State S) (bond : E → Bond S)
    (ap bp ac bc h : ℝ) (hw : ∀ e, 0 ≤ (bond e).weight)
    (hbalance : nativeCenteredBalance h
      (turningPrevious q ap bp ac bc) q (turningNext q ap bp ac bc) bond)
    (i : S) (hi : 0 < density (q.psi i)) :
    ∃ j : S, 0 < density (q.psi j) ∧
      density (q.chi j) < 2 * (1 - ap) / h ^ 2 := by
  let omega : ℝ := 2 * (1 - ap) / h ^ 2
  by_contra hn
  push Not at hn
  have hsite (j : S) :
      omega * density (q.psi j) ≤
        density (q.chi j) * density (q.psi j) := by
    by_cases hp : 0 < density (q.psi j)
    · exact mul_le_mul_of_nonneg_right (hn j hp)
        (density_nonnegative _)
    · have hz : density (q.psi j) = 0 :=
        le_antisymm (le_of_not_gt hp) (density_nonnegative _)
      simp [hz]
  have hsum : omega * (∑ j, density (q.psi j)) ≤
      ∑ j, density (q.chi j) * density (q.psi j) := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum (fun j _ => hsite j)
  have hsqsum : 0 < ∑ j, density (q.psi j) ^ 2 := by
    have hle := Finset.single_le_sum
      (fun j (_ : j ∈ (Finset.univ : Finset S)) => sq_nonneg (density (q.psi j)))
      (Finset.mem_univ i)
    nlinarith
  have harea : 0 ≤ ∑ e, exteriorAreaBond chi0 q (bond e) := by
    apply Finset.sum_nonneg
    intro e _
    exact exterior_area_bond_nonnegative chi0 q (bond e)
      (by norm_num [chi0]) (hw e)
  have hv := turning_profile_matter_virial q bond ap bp ac bc h hbalance
  change omega * (∑ j, density (q.psi j)) =
    (∑ j, (density (q.chi j) * density (q.psi j) +
      density (q.psi j) ^ 2)) +
      2 * ∑ e, exteriorAreaBond chi0 q (bond e) at hv
  rw [Finset.sum_add_distrib] at hv
  linarith

end ElectronMotionResearch
