/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.ElectronDiscreteAction

/-! An exact native charge-moment law for any finite lattice readout. -/

@[expose] public section

open LeanDirac BigOperators
noncomputable section
namespace ElectronMotionResearch

variable {S E : Type}

def chargeMoment [Fintype S] (coord : S → ℝ) (h : ℝ)
    (p q : LeanDirac.State S) : ℝ :=
  ∑ x, coord x * LeanGauge.Matter.charge h p q x

private theorem weighted_point [Fintype S] (coord : S → ℝ) (y : S) :
    ∑ x, coord x * LeanGauge.Matter.point x y = coord y := by
  classical
  simp [LeanGauge.Matter.point]

theorem native_charge_moment_step [Fintype S] [Fintype E]
    (coord : S → ℝ) (h : ℝ) (hh : h ≠ 0)
    (p s t : LeanDirac.State S) (bond : E → Bond S)
    (step : t = LeanGauge.advance h bond p s) :
    chargeMoment coord h s t - chargeMoment coord h p s =
      h * ∑ j, (coord (bond j).target - coord (bond j).source) *
        LeanGauge.Matter.flux s (bond j) := by
  classical
  have localStep (x : S) :
      LeanGauge.Matter.charge h s t x - LeanGauge.Matter.charge h p s x =
        -h * LeanGauge.Matter.outward s bond x := by
    have hc := LeanGauge.Matter.continuity h hh p s t bond step x
    have hd : (LeanGauge.Matter.charge h s t x -
        LeanGauge.Matter.charge h p s x) / h =
          -LeanGauge.Matter.outward s bond x := by linarith
    apply (div_eq_iff hh).mp at hd
    linarith
  have pointSum (y : S) :
      ∑ x, coord x * LeanGauge.Matter.point x y = coord y :=
    weighted_point coord y
  unfold chargeMoment
  rw [← Finset.sum_sub_distrib]
  simp_rw [← mul_sub, localStep]
  simp only [LeanGauge.Matter.outward, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  calc
    (∑ x, coord x * (-h *
      ((LeanGauge.Matter.point x (bond j).source -
        LeanGauge.Matter.point x (bond j).target) *
        LeanGauge.Matter.flux s (bond j)))) =
        -h * ((∑ x, coord x * LeanGauge.Matter.point x (bond j).source) -
          (∑ x, coord x * LeanGauge.Matter.point x (bond j).target)) *
            LeanGauge.Matter.flux s (bond j) := by
      simp
      calc
        (∑ x, coord x * (h *
          ((LeanGauge.Matter.point x (bond j).source -
            LeanGauge.Matter.point x (bond j).target) *
            LeanGauge.Matter.flux s (bond j)))) =
            (h * LeanGauge.Matter.flux s (bond j)) *
              (∑ x, coord x *
                (LeanGauge.Matter.point x (bond j).source -
                  LeanGauge.Matter.point x (bond j).target)) := by
          rw [Finset.mul_sum]
          apply Finset.sum_congr rfl
          intro x _
          ring
        _ = h * ((∑ x, coord x * LeanGauge.Matter.point x (bond j).source) -
          (∑ x, coord x * LeanGauge.Matter.point x (bond j).target)) *
            LeanGauge.Matter.flux s (bond j) := by
          have hs :
              (∑ x, coord x *
                (LeanGauge.Matter.point x (bond j).source -
                  LeanGauge.Matter.point x (bond j).target)) =
              (∑ x, coord x * LeanGauge.Matter.point x (bond j).source) -
                (∑ x, coord x * LeanGauge.Matter.point x (bond j).target) := by
            rw [← Finset.sum_sub_distrib]
            apply Finset.sum_congr rfl
            intro x _
            ring
          rw [hs]
          ring
    _ = h * ((coord (bond j).target - coord (bond j).source) *
        LeanGauge.Matter.flux s (bond j)) := by
      rw [pointSum, pointSum]
      ring

/-- The charge center is a native readout when total matter charge is nonzero. -/
def chargeCenter [Fintype S] (coord : S → ℝ) (h : ℝ)
    (p q : LeanDirac.State S) : ℝ :=
  chargeMoment coord h p q / ∑ x, LeanGauge.Matter.charge h p q x

/-- The exact center displacement is the bond current divided by the
conserved total charge. It does not assert a localized state exists. -/
theorem native_charge_center_step [Fintype S] [Fintype E]
    (coord : S → ℝ) (h : ℝ) (hh : h ≠ 0)
    (p s t : LeanDirac.State S) (bond : E → Bond S)
    (step : t = LeanGauge.advance h bond p s)
    (_hQ : (∑ x, LeanGauge.Matter.charge h p s x) ≠ 0) :
    chargeCenter coord h s t - chargeCenter coord h p s =
      h / (∑ x, LeanGauge.Matter.charge h p s x) *
        ∑ j, (coord (bond j).target - coord (bond j).source) *
          LeanGauge.Matter.flux s (bond j) := by
  have htotal := LeanGauge.Matter.total_charge h hh p s t bond step
  have hmoment := native_charge_moment_step coord h hh p s t bond step
  unfold chargeCenter
  rw [htotal, ← sub_div, hmoment]
  ring
end ElectronMotionResearch
