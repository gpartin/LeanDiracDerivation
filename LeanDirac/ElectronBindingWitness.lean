/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.ElectronMotionCharge

/-! A strict onsite binding trial from the unmodified V3.7 potential.
    Bond and tail costs remain separate proof obligations. -/

@[expose] public section

noncomputable section

namespace ElectronMotionResearch

def bulkPotential (chiSq rho : ℝ) : ℝ :=
  LeanDirac.substrateRadialWell LeanDirac.chi0 chiSq +
    chiSq * rho / 2 + rho ^ 2 / 4

/-- At this exact trial value, the potential per matter density is below
the vacuum quadratic threshold. This is only an onsite calculation. -/
theorem bulk_binding_trial_exact :
    2 * bulkPotential (LeanDirac.chi0 ^ 2 / 4)
      (LeanDirac.chi0 ^ 2 * 27 / 64) /
        (LeanDirac.chi0 ^ 2 * 27 / 64) =
      LeanDirac.chi0 ^ 2 * 43 / 64 := by
  norm_num [bulkPotential, LeanDirac.substrateRadialWell, LeanDirac.chi0]

theorem bulk_binding_trial_below_vacuum :
    2 * bulkPotential (LeanDirac.chi0 ^ 2 / 4)
      (LeanDirac.chi0 ^ 2 * 27 / 64) /
        (LeanDirac.chi0 ^ 2 * 27 / 64) <
      LeanDirac.chi0 ^ 2 := by
  rw [bulk_binding_trial_exact]
  norm_num [LeanDirac.chi0]

end ElectronMotionResearch
