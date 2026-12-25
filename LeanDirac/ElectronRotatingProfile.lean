/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.StaticElectronObstruction

/-!
# Exact centered profile identity for a turning matter field

The two adjacent states are the backward and forward values of a proposed
global phase turn. This does not assume that the profile exists or persists.
-/

@[expose] public section

open LeanDirac BigOperators

noncomputable section
namespace ElectronMotionResearch

variable {S E : Type}

/-- The native synchronous second difference, without importing an effective
Dirac equation or a separate V3.7 compatibility state. -/
def nativeCentered (h : ℝ) (previous current next : LeanDirac.State S) :
    LeanDirac.Velocity S :=
  ⟨fun i k => (next.psi i k - 2 * current.psi i k + previous.psi i k) / (h ^ 2 : ℂ),
   fun i k => (next.chi i k - 2 * current.chi i k + previous.chi i k) / (h ^ 2 : ℂ)⟩

def turningPrevious (q : LeanDirac.State S) (ap bp ac bc : ℝ) : LeanDirac.State S :=
  ⟨fun i k => (⟨ap, -bp⟩ : ℂ) * q.psi i k,
   fun i k => (⟨ac, -bc⟩ : ℂ) * q.chi i k⟩

def turningNext (q : LeanDirac.State S) (ap bp ac bc : ℝ) : LeanDirac.State S :=
  ⟨fun i k => (⟨ap, bp⟩ : ℂ) * q.psi i k,
   fun i k => (⟨ac, bc⟩ : ℂ) * q.chi i k⟩

/-- A physical constant-amplitude phase turn has unit complex factors in
both independent native field families. -/
def unitTurningPhases (ap bp ac bc : ℝ) : Prop :=
  ap ^ 2 + bp ^ 2 = 1 ∧ ac ^ 2 + bc ^ 2 = 1

private theorem density_complex_phase (a b : ℝ) (u : C3)
    (hu : a ^ 2 + b ^ 2 = 1) :
    density (fun k => (⟨a, b⟩ : ℂ) * u k) = density u := by
  unfold density
  simp_rw [Complex.normSq_mul]
  have hn : Complex.normSq (⟨a, b⟩ : ℂ) = 1 := by
    simpa [Complex.normSq, pow_two] using hu
  rw [hn]
  simp

theorem turning_next_preserves_both_densities (q : LeanDirac.State S)
    (ap bp ac bc : ℝ) (hu : unitTurningPhases ap bp ac bc) (i : S) :
    density ((turningNext q ap bp ac bc).psi i) = density (q.psi i) ∧
    density ((turningNext q ap bp ac bc).chi i) = density (q.chi i) := by
  rcases hu with ⟨hp, hc⟩
  exact ⟨density_complex_phase ap bp (q.psi i) hp,
    density_complex_phase ac bc (q.chi i) hc⟩

theorem turning_centered_psi (q : LeanDirac.State S) (ap bp ac bc h : ℝ)
    (i : S) (k : Fin 3) :
    (nativeCentered h (turningPrevious q ap bp ac bc) q
      (turningNext q ap bp ac bc)).psiDot i k =
      ((2 * (ap : ℂ) - 2) / (h ^ 2 : ℂ)) * q.psi i k := by
  simp only [nativeCentered, turningPrevious, turningNext]
  change (((⟨ap, bp⟩ : ℂ) * q.psi i k - 2 * q.psi i k +
    (⟨ap, -bp⟩ : ℂ) * q.psi i k) / (h ^ 2 : ℂ)) = _
  have hz : (⟨ap, bp⟩ : ℂ) + ⟨ap, -bp⟩ = 2 * (ap : ℂ) := by
    apply Complex.ext
    · simp; ring
    · simp
  calc
    ((⟨ap, bp⟩ : ℂ) * q.psi i k - 2 * q.psi i k +
      (⟨ap, -bp⟩ : ℂ) * q.psi i k) / (h ^ 2 : ℂ) =
        (((⟨ap, bp⟩ : ℂ) + ⟨ap, -bp⟩ - 2) * q.psi i k) / (h ^ 2 : ℂ) := by ring
    _ = _ := by rw [hz]; ring

theorem turning_centered_chi (q : LeanDirac.State S) (ap bp ac bc h : ℝ)
    (i : S) (k : Fin 3) :
    (nativeCentered h (turningPrevious q ap bp ac bc) q
      (turningNext q ap bp ac bc)).chiDot i k =
      ((2 * (ac : ℂ) - 2) / (h ^ 2 : ℂ)) * q.chi i k := by
  simp only [nativeCentered, turningPrevious, turningNext]
  change (((⟨ac, bc⟩ : ℂ) * q.chi i k - 2 * q.chi i k +
    (⟨ac, -bc⟩ : ℂ) * q.chi i k) / (h ^ 2 : ℂ)) = _
  have hz : (⟨ac, bc⟩ : ℂ) + ⟨ac, -bc⟩ = 2 * (ac : ℂ) := by
    apply Complex.ext
    · simp; ring
    · simp
  calc
    ((⟨ac, bc⟩ : ℂ) * q.chi i k - 2 * q.chi i k +
      (⟨ac, -bc⟩ : ℂ) * q.chi i k) / (h ^ 2 : ℂ) =
        (((⟨ac, bc⟩ : ℂ) + ⟨ac, -bc⟩ - 2) * q.chi i k) / (h ^ 2 : ℂ) := by ring
    _ = _ := by rw [hz]; ring

def nativeInertiaPair [Fintype S] (v : LeanDirac.Velocity S)
    (d : LeanDirac.State S) : ℝ :=
  (∑ i, c3RealPair (v.psiDot i) (d.psi i)) +
    (∑ i, c3RealPair (v.chiDot i) (d.chi i))

private theorem real_pair_scale (a : ℝ) (u v : C3) :
    c3RealPair (fun k => (a : ℂ) * u k) v = a * c3RealPair u v := by
  unfold c3RealPair
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro k _
  simp only [mul_assoc, Complex.mul_re, Complex.ofReal_re,
    Complex.ofReal_im, zero_mul, sub_zero]

theorem turning_inertia_pair [Fintype S]
    (q d : LeanDirac.State S) (ap bp ac bc h : ℝ) :
    nativeInertiaPair (nativeCentered h
      (turningPrevious q ap bp ac bc) q (turningNext q ap bp ac bc)) d =
      (2 * (ap - 1) / h ^ 2) * (∑ i, c3RealPair (q.psi i) (d.psi i)) +
      (2 * (ac - 1) / h ^ 2) * (∑ i, c3RealPair (q.chi i) (d.chi i)) := by
  have hp : ((2 * (ap : ℂ) - 2) / (h ^ 2 : ℂ)) =
      ((2 * (ap - 1) / h ^ 2 : ℝ) : ℂ) := by push_cast; ring
  have hc : ((2 * (ac : ℂ) - 2) / (h ^ 2 : ℂ)) =
      ((2 * (ac - 1) / h ^ 2 : ℝ) : ℂ) := by push_cast; ring
  have hv : nativeCentered h (turningPrevious q ap bp ac bc) q
      (turningNext q ap bp ac bc) =
      (⟨fun i k => ((2 * (ap : ℂ) - 2) / (h ^ 2 : ℂ)) * q.psi i k,
        fun i k => ((2 * (ac : ℂ) - 2) / (h ^ 2 : ℂ)) * q.chi i k⟩ :
        LeanDirac.Velocity S) := by
    apply congrArg₂ (fun x y => (⟨x, y⟩ : LeanDirac.Velocity S))
    · funext i k
      exact turning_centered_psi q ap bp ac bc h i k
    · funext i k
      exact turning_centered_chi q ap bp ac bc h i k
  rw [hv]
  unfold nativeInertiaPair
  simp only [hp, hc]
  simp_rw [real_pair_scale]
  rw [Finset.mul_sum, Finset.mul_sum]

/-- Weak centered equations for the complete substrate potential. The
potential variation is already proved to differentiate the V3.7 action. -/
def nativeCenteredBalance [Fintype S] [Fintype E]
    (h : ℝ) (previous current next : LeanDirac.State S)
    (bond : E → Bond S) : Prop :=
  ∀ d : LeanDirac.State S,
    nativeInertiaPair (nativeCentered h previous current next) d +
      substratePotentialFirstVariation chi0 current d bond = 0

/-- A proposed two-field turning profile satisfies the centered equations
exactly iff the full V3.7 potential gradient balances the two phase rates.
The phase rates have separate parameters; neither is fixed by this theorem. -/
theorem turning_profile_equations_iff [Fintype S] [Fintype E]
    (q : LeanDirac.State S) (bond : E → Bond S)
    (ap bp ac bc h : ℝ) :
    nativeCenteredBalance h (turningPrevious q ap bp ac bc) q
      (turningNext q ap bp ac bc) bond ↔
    ∀ d : LeanDirac.State S,
      substratePotentialFirstVariation chi0 q d bond =
        (2 * (1 - ap) / h ^ 2) *
          (∑ i, c3RealPair (q.psi i) (d.psi i)) +
        (2 * (1 - ac) / h ^ 2) *
          (∑ i, c3RealPair (q.chi i) (d.chi i)) := by
  unfold nativeCenteredBalance
  constructor
  · intro heq d
    have hstep := heq d
    rw [turning_inertia_pair] at hstep
    linear_combination hstep
  · intro hprofile d
    rw [turning_inertia_pair, hprofile d]
    ring

/-- The matter scaling direction reads the total native matter density. -/
theorem matter_pair_scale [Fintype S] (q : LeanDirac.State S) :
    (∑ i, c3RealPair (q.psi i) ((psiScaleDirection q).psi i)) =
      ∑ i, density (q.psi i) := by
  simp [psiScaleDirection, c3RealPair, density, Complex.normSq]

theorem chi_pair_scale_zero [Fintype S] (q : LeanDirac.State S) :
    (∑ i, c3RealPair (q.chi i) ((psiScaleDirection q).chi i)) = 0 := by
  simp [psiScaleDirection, c3RealPair, c3Zero]

/-- Exact matter virial identity for any centered turning profile. It includes
the nonlinear onsite term and every directed wedge-area bond. -/
theorem turning_profile_matter_virial [Fintype S] [Fintype E]
    (q : LeanDirac.State S) (bond : E → Bond S)
    (ap bp ac bc h : ℝ)
    (hbalance : nativeCenteredBalance h
      (turningPrevious q ap bp ac bc) q (turningNext q ap bp ac bc) bond) :
    (2 * (1 - ap) / h ^ 2) * (∑ i, density (q.psi i)) =
      (∑ i, (density (q.chi i) * density (q.psi i) +
        density (q.psi i) ^ 2)) +
        2 * ∑ e, exteriorAreaBond chi0 q (bond e) := by
  have hp := (turning_profile_equations_iff q bond ap bp ac bc h).mp hbalance
    (psiScaleDirection q)
  rw [matter_pair_scale, chi_pair_scale_zero, mul_zero, add_zero,
    full_scale_variation] at hp
  exact hp.symm

/-- On a finite nonnegatively weighted substrate, a nonzero matter profile
that satisfies the exact turning equations cannot have zero turn. This
strengthens the static obstruction without asserting profile existence. -/
theorem nonzero_turning_profile_requires_turn [Fintype S] [Fintype E]
    (q : LeanDirac.State S) (bond : E → Bond S)
    (ap bp ac bc h : ℝ)
    (hw : ∀ e, 0 ≤ (bond e).weight)
    (hbalance : nativeCenteredBalance h
      (turningPrevious q ap bp ac bc) q (turningNext q ap bp ac bc) bond)
    (i : S) (hi : 0 < density (q.psi i)) : ap < 1 := by
  have hqnonneg (j : S) : 0 ≤ density (q.psi j) := density_nonnegative _
  have hq : 0 < ∑ j, density (q.psi j) := by
    have hle := Finset.single_le_sum
      (fun j (_ : j ∈ (Finset.univ : Finset S)) => hqnonneg j)
      (Finset.mem_univ i)
    exact lt_of_lt_of_le hi hle
  have hlocal (j : S) :
      0 ≤ density (q.chi j) * density (q.psi j) +
        density (q.psi j) ^ 2 :=
    add_nonneg (mul_nonneg (density_nonnegative _) (hqnonneg j))
      (sq_nonneg _)
  have hsite : 0 < density (q.chi i) * density (q.psi i) +
      density (q.psi i) ^ 2 := by
    have hc := density_nonnegative (q.chi i)
    nlinarith
  have hlocalSum : 0 < ∑ j, (density (q.chi j) * density (q.psi j) +
      density (q.psi j) ^ 2) := by
    have hle := Finset.single_le_sum
      (fun j (_ : j ∈ (Finset.univ : Finset S)) => hlocal j)
      (Finset.mem_univ i)
    exact lt_of_lt_of_le hsite hle
  have harea (e : E) : 0 ≤ exteriorAreaBond chi0 q (bond e) :=
    exterior_area_bond_nonnegative chi0 q (bond e)
      (by norm_num [chi0]) (hw e)
  have hareaSum : 0 ≤ ∑ e, exteriorAreaBond chi0 q (bond e) :=
    Finset.sum_nonneg (fun e _ => harea e)
  have hvirial := turning_profile_matter_virial q bond ap bp ac bc h hbalance
  have hpos : 0 < (2 * (1 - ap) / h ^ 2) * (∑ j, density (q.psi j)) := by
    rw [hvirial]
    linarith
  by_contra hnot
  have hap : 1 ≤ ap := le_of_not_gt hnot
  have hcoeff : 2 * (1 - ap) / h ^ 2 ≤ 0 :=
    div_nonpos_of_nonpos_of_nonneg (by linarith) (sq_nonneg h)
  have hprod : (2 * (1 - ap) / h ^ 2) *
      (∑ j, density (q.psi j)) ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg hcoeff (le_of_lt hq)
  linarith

def chiScaleDirection (q : LeanDirac.State S) : LeanDirac.State S :=
  ⟨fun _ => c3Zero, q.chi⟩

private theorem chi_site_scale_variation (q : LeanDirac.State S) (i : S) :
    substrateSitePotentialFirstVariation chi0 q (chiScaleDirection q) i =
      3 * (density (q.chi i) - chi0 ^ 2) ^ 5 / chi0 ^ 8 *
        density (q.chi i) +
      density (q.psi i) * density (q.chi i) := by
  have hs : c3RealPair (q.chi i) (q.chi i) = density (q.chi i) := by
    simp [c3RealPair, density, Fin.sum_univ_three, Complex.normSq]
  have hz : c3RealPair (q.psi i) c3Zero = 0 := by
    simp [c3RealPair, c3Zero]
  simp [substrateSitePotentialFirstVariation,
    substrateRadialWellFirstVariation, chiScaleDirection, hs, hz]

private theorem chi_area_scale_variation (q : LeanDirac.State S)
    (e : Bond S) :
    exteriorAreaBondFirstVariation chi0 q (chiScaleDirection q) e =
      2 * exteriorAreaBond chi0 q e := by
  have hw (i : S) :
      wedgeFirstVariation q (chiScaleDirection q) i =
        wedge (q.chi i) (q.psi i) := by
    funext k
    fin_cases k <;>
      simp [wedgeFirstVariation, chiScaleDirection, c3Add, c3Zero, wedge]
  have hd : bondAreaFirstVariation q (chiScaleDirection q) e =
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

private theorem chi_spring_self_scale_variation (q : LeanDirac.State S)
    (e : Bond S) :
    substrateChiSpringBondFirstVariation q (chiScaleDirection q) e =
      2 * substrateChiSpringBond q e := by
  have hd : chiBondFirstVariation (chiScaleDirection q) e =
      chiBondDifference q e := by
    funext k
    simp [chiBondFirstVariation, chiBondDifference, chiScaleDirection,
      difference]
  have hs : c3RealPair (chiBondDifference q e) (chiBondDifference q e) =
      density (chiBondDifference q e) := by
    simp [c3RealPair, density, Fin.sum_univ_three, Complex.normSq]
  unfold substrateChiSpringBondFirstVariation substrateChiSpringBond
  rw [hd, hs]
  change e.weight * density (chiBondDifference q e) =
    2 * (e.weight / 2 * density (chiBondDifference q e))
  ring

theorem full_chi_scale_variation [Fintype S] [Fintype E]
    (q : LeanDirac.State S) (bond : E → Bond S) :
    substratePotentialFirstVariation chi0 q (chiScaleDirection q) bond =
      (∑ i, (3 * (density (q.chi i) - chi0 ^ 2) ^ 5 / chi0 ^ 8 *
        density (q.chi i) + density (q.psi i) * density (q.chi i))) +
      2 * (∑ e, exteriorAreaBond chi0 q (bond e)) +
      2 * (∑ e, substrateChiSpringBond q (bond e)) := by
  unfold substratePotentialFirstVariation
  simp_rw [chi_site_scale_variation, chi_area_scale_variation,
    chi_spring_self_scale_variation]
  rw [Finset.mul_sum, Finset.mul_sum]

private theorem matter_pair_chi_scale_zero [Fintype S]
    (q : LeanDirac.State S) :
    (∑ i, c3RealPair (q.psi i) ((chiScaleDirection q).psi i)) = 0 := by
  simp [chiScaleDirection, c3RealPair, c3Zero]

private theorem chi_pair_chi_scale [Fintype S] (q : LeanDirac.State S) :
    (∑ i, c3RealPair (q.chi i) ((chiScaleDirection q).chi i)) =
      ∑ i, density (q.chi i) := by
  simp [chiScaleDirection, c3RealPair, density, Complex.normSq]

/-- Companion virial identity for χ. Unlike the matter identity, the radial
well contribution can have either sign. The χ spring and wedge-area terms
remain present; no neighbor response is discarded. -/
theorem turning_profile_chi_virial [Fintype S] [Fintype E]
    (q : LeanDirac.State S) (bond : E → Bond S)
    (ap bp ac bc h : ℝ)
    (hbalance : nativeCenteredBalance h
      (turningPrevious q ap bp ac bc) q (turningNext q ap bp ac bc) bond) :
    (2 * (1 - ac) / h ^ 2) * (∑ i, density (q.chi i)) =
      (∑ i, (3 * (density (q.chi i) - chi0 ^ 2) ^ 5 / chi0 ^ 8 *
        density (q.chi i) + density (q.psi i) * density (q.chi i))) +
      2 * (∑ e, exteriorAreaBond chi0 q (bond e)) +
      2 * (∑ e, substrateChiSpringBond q (bond e)) := by
  have hp := (turning_profile_equations_iff q bond ap bp ac bc h).mp hbalance
    (chiScaleDirection q)
  rw [matter_pair_chi_scale_zero, chi_pair_chi_scale, mul_zero, zero_add,
    full_chi_scale_variation] at hp
  exact hp.symm

private theorem wedge_phase (zc zp : ℂ) (c p : C3) :
    wedge (fun k => zc * c k) (fun k => zp * p k) =
      fun k => (zc * zp) * wedge c p k := by
  funext k
  fin_cases k <;> simp [wedge] <;> ring

private theorem difference_phase (z : ℂ) (u v : C3) :
    difference (fun k => z * u k) (fun k => z * v k) =
      fun k => z * difference u v k := by
  funext k
  simp [difference]
  ring

private theorem density_unit_phase (z : ℂ) (u : C3)
    (hz : Complex.normSq z = 1) :
    density (fun k => z * u k) = density u := by
  unfold density
  simp_rw [Complex.normSq_mul, hz, one_mul]

private theorem next_area_difference (q : LeanDirac.State S)
    (ap bp ac bc : ℝ) (e : Bond S) :
    bondAreaDifference (turningNext q ap bp ac bc) e =
      fun k => ((⟨ac, bc⟩ : ℂ) * (⟨ap, bp⟩ : ℂ)) *
        bondAreaDifference q e k := by
  simp only [bondAreaDifference, turningNext]
  rw [wedge_phase, wedge_phase, difference_phase]

private theorem next_chi_difference (q : LeanDirac.State S)
    (ap bp ac bc : ℝ) (e : Bond S) :
    chiBondDifference (turningNext q ap bp ac bc) e =
      fun k => (⟨ac, bc⟩ : ℂ) * chiBondDifference q e k := by
  simp only [chiBondDifference, turningNext]
  rw [difference_phase]

/-- The complete V3.7 potential respects independent unit global phase
turns of Ψ and χ. This is a symmetry of the action, not an imposed track. -/
theorem turning_next_preserves_potential [Fintype S] [Fintype E]
    (q : LeanDirac.State S) (bond : E → Bond S)
    (ap bp ac bc : ℝ) (hu : unitTurningPhases ap bp ac bc) :
    substratePotential chi0 (turningNext q ap bp ac bc) bond =
      substratePotential chi0 q bond := by
  rcases hu with ⟨hp, hc⟩
  have hzp : Complex.normSq (⟨ap, bp⟩ : ℂ) = 1 := by
    simpa [Complex.normSq, pow_two] using hp
  have hzc : Complex.normSq (⟨ac, bc⟩ : ℂ) = 1 := by
    simpa [Complex.normSq, pow_two] using hc
  have hsite (i : S) :
      substrateSitePotential chi0 (turningNext q ap bp ac bc) i =
        substrateSitePotential chi0 q i := by
    simp [substrateSitePotential, turningNext,
      density_unit_phase _ _ hzp, density_unit_phase _ _ hzc]
  have harea (e : E) :
      exteriorAreaBond chi0 (turningNext q ap bp ac bc) (bond e) =
        exteriorAreaBond chi0 q (bond e) := by
    unfold exteriorAreaBond
    change (bond e).weight / (2 * chi0 ^ 2) *
      density (bondAreaDifference (turningNext q ap bp ac bc) (bond e)) =
      (bond e).weight / (2 * chi0 ^ 2) *
        density (bondAreaDifference q (bond e))
    rw [next_area_difference]
    apply congrArg
      (fun x : ℝ => (bond e).weight / (2 * chi0 ^ 2) * x)
    exact density_unit_phase _ _ (by rw [Complex.normSq_mul, hzc, hzp]; norm_num)
  have hspring (e : E) :
      substrateChiSpringBond (turningNext q ap bp ac bc) (bond e) =
        substrateChiSpringBond q (bond e) := by
    unfold substrateChiSpringBond
    rw [← chiBondDifference, ← chiBondDifference, next_chi_difference]
    apply congrArg (fun x : ℝ => (bond e).weight / 2 * x)
    exact density_unit_phase _ _ hzc
  unfold substratePotential
  simp_rw [hsite, harea, hspring]

private theorem turning_next_state_line (q d : LeanDirac.State S)
    (ap bp ac bc eps : ℝ) :
    turningNext (stateLine q d eps) ap bp ac bc =
      stateLine (turningNext q ap bp ac bc)
        (turningNext d ap bp ac bc) eps := by
  apply congrArg₂ (fun x y => (⟨x, y⟩ : LeanDirac.State S))
  · funext i k
    simp [turningNext, stateLine, c3Line, c3Add, c3ScaleReal]
    ring
  · funext i k
    simp [turningNext, stateLine, c3Line, c3Add, c3ScaleReal]
    ring

/-- The full potential gradient is covariant under the independent native
phase turns. This follows by differentiating the proved action symmetry;
it does not prescribe a moving path or a background. -/
theorem turning_next_variation_covariant [Fintype S] [Fintype E]
    (q d : LeanDirac.State S) (bond : E → Bond S)
    (ap bp ac bc : ℝ) (hu : unitTurningPhases ap bp ac bc) :
    substratePotentialFirstVariation chi0 (turningNext q ap bp ac bc)
      (turningNext d ap bp ac bc) bond =
      substratePotentialFirstVariation chi0 q d bond := by
  have hfun :
      (fun eps : ℝ => substratePotential chi0
        (stateLine (turningNext q ap bp ac bc)
          (turningNext d ap bp ac bc) eps) bond) =
      (fun eps : ℝ => substratePotential chi0 (stateLine q d eps) bond) := by
    funext eps
    rw [← turning_next_state_line]
    exact turning_next_preserves_potential (stateLine q d eps) bond
      ap bp ac bc hu
  have hrot := substrate_potential_hasDerivAt chi0
    (turningNext q ap bp ac bc) (turningNext d ap bp ac bc) bond
  have hbase := substrate_potential_hasDerivAt chi0 q d bond
  rw [hfun] at hrot
  exact hrot.unique hbase

end ElectronMotionResearch
