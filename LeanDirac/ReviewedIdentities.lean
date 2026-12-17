/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

/- Adapted from the reviewed Lean Pool version at 3bd5a9a3fa55fc75099ac90a48da4cafe8e08151.
See publication/NOTICE.md and publication/LICENSE-LeanPool for contributions under Apache 2.0. -/

module

public import LeanDirac.UniformVacuumCurrentBridge
public import LeanDirac.CubicalClifford

/-! # Native Hamiltonian square and current identity -/

@[expose] public section
namespace LeanDirac
noncomputable section

private theorem cubical_beta_at_corner (amplitude : CubicalCell8) (corner : CubicalCorner) :
    cubicalBeta amplitude corner =
      (if (cubicalBit0 corner + cubicalBit1 corner + cubicalBit2 corner) % 2 = 0 then 1 else -1) *
        amplitude corner := by
  unfold cubicalBeta
  split <;> simp only [one_mul, neg_mul]

/-- The native square follows from the Clifford and parity relations on the cube. -/
theorem cubical_native_hamiltonian_square (mass px py pz : ℂ) (amplitude : CubicalCell8) :
    cubicalNativeHamiltonian mass px py pz
        (cubicalNativeHamiltonian mass px py pz amplitude) =
      (mass ^ 2 + px ^ 2 + py ^ 2 + pz ^ 2) • amplitude := by
  funext corner
  let spatial := cubicalNativeSpatial px py pz
  let parity : ℂ := if (cubicalBit0 corner + cubicalBit1 corner + cubicalBit2 corner) % 2 = 0
    then 1 else -1
  have hBeta (field : CubicalCell8) : cubicalBeta field corner = parity * field corner :=
    cubical_beta_at_corner field corner
  have hAxis (axis : Fin 3) : parity * cubicalGamma axis amplitude corner =
      -cubicalGamma axis (cubicalBeta amplitude) corner :=
    (hBeta _).symm.trans (congrFun (cubical_beta_anticommutes axis amplitude) corner)
  have hAnti : parity * spatial amplitude corner = -spatial (cubicalBeta amplitude) corner := by
    simp only [spatial, cubicalNativeSpatial, cubicalIncidenceLinear]
    linear_combination pz * hAxis 0 - py * hAxis 1 - px * hAxis 2
  have hSpatialAdd : spatial (fun j => mass * cubicalBeta amplitude j + spatial amplitude j)
        corner = mass * spatial (cubicalBeta amplitude) corner +
          spatial (spatial amplitude) corner := by
    simp only [spatial, cubicalNativeSpatial, cubicalIncidenceLinear, cubicalGamma]
    ring
  have hSpatialSquare : spatial (spatial amplitude) corner =
      (px ^ 2 + py ^ 2 + pz ^ 2) * amplitude corner := by
    simpa only [spatial, cubicalNativeSpatial, neg_sq, add_assoc, add_left_comm, add_comm] using
      congrFun (cubical_incidence_linear_square pz (-py) (-px) amplitude) corner
  have hBetaSquare : parity * cubicalBeta amplitude corner = amplitude corner :=
    (hBeta _).symm.trans (congrFun (cubical_beta_square amplitude) corner)
  change mass * cubicalBeta
      (fun j => mass * cubicalBeta amplitude j + spatial amplitude j) corner +
    spatial (fun j => mass * cubicalBeta amplitude j + spatial amplitude j) corner = _
  rw [hBeta, hSpatialAdd, hSpatialSquare]
  change _ = (mass ^ 2 + px ^ 2 + py ^ 2 + pz ^ 2) * amplitude corner
  linear_combination mass ^ 2 * hBetaSquare + mass * hAnti

theorem cubical_current_of_real_eigenstate (mass energy px py pz : ℝ)
    (axis : Fin 3) (z : CubicalCell4)
    (heigen : cubicalStandardHamiltonian mass px py pz z =
      fun component => (energy : ℂ) * z component) :
    energy * cubicalDiracCurrent axis z =
      c19ContinuumSpeed * (if axis = 0 then px else if axis = 1 then py else pz) *
        cubicalCell4Density z := by
  calc
    energy * cubicalDiracCurrent axis z =
        cubicalCell4RealPair (cubicalStandardHamiltonian mass px py pz z)
          (cubicalVelocityOperator axis z) := by
      rw [heigen]
      simp [cubicalDiracCurrent, cubicalCell4RealPair, Complex.mul_re, Complex.mul_im,
        Fin.sum_univ_succ]
      ring
    _ = _ := by
      fin_cases axis <;>
        simp [cubicalCell4RealPair, cubicalCell4Density, cubicalStandardHamiltonian,
          cubicalStandardSpatial, cubicalStandardBeta, cubicalVelocityOperator,
          cubicalStandardAlphaX, cubicalStandardAlphaY, cubicalStandardAlphaZ,
          Complex.normSq, Complex.mul_re, Complex.mul_im, Fin.sum_univ_succ] <;> ring

end
end LeanDirac
