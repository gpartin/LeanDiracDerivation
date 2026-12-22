/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.NativeAction
public import C19Core.Extensions.Stencil

@[expose] public section
namespace LeanDirac
noncomputable section

/-- Positive energy obtained from the quadratic C19 symbol at native mass 19. -/
def tangentEnergy (k : LatticeMomentum) := Real.sqrt (19 ^ 2 + c19QuadraticSymbol k)

theorem tangent_square (k : LatticeMomentum) :
    tangentEnergy k ^ 2 = 19 ^ 2 + c19QuadraticSymbol k := by
  apply Real.sq_sqrt
  unfold c19QuadraticSymbol
  positivity

/-- The square of the tangent energy in continuum momentum coordinates. -/
theorem tangent_square_continuum (k : LatticeMomentum) :
    tangentEnergy k ^ 2 = 19 ^ 2 + (c19ContinuumSpeed * k 0) ^ 2 +
      (c19ContinuumSpeed * k 1) ^ 2 + (c19ContinuumSpeed * k 2) ^ 2 := by
  rw [tangent_square, c19QuadraticSymbol, mul_pow, mul_pow, mul_pow,
    c19_continuum_speed_square]
  ring

theorem tangent_lower (k : LatticeMomentum) : 19 ≤ tangentEnergy k := by
  have hn : 0 ≤ tangentEnergy k := Real.sqrt_nonneg _
  have hp : 0 ≤ c19QuadraticSymbol k := by unfold c19QuadraticSymbol; positivity
  nlinarith [tangent_square k]

end
end LeanDirac
