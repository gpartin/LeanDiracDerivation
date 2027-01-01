/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/
module

public import LeanDirac.CompleteDiracDerivation
public import Physlib.Relativity.Fermions.Dirac.Slash

@[expose] public section

/-!
# Comparison with the independent Physlib Dirac representation

The action-derived standard cubical coordinates are compared with the
independently defined gamma endomorphisms after Physlib's own chiral-to-Dirac
basis change. The imported slash equation is verified on the native
positive-frequency continuum phase-space readout. This is a momentum-space
free-sector comparison, not a derivation of an interacting Dirac fermion.
-/

noncomputable section
namespace LeanDirac.PhyslibComparison
open Complex Matrix Fermion.Dirac

abbrev externalGamma (mu : Fin 1 ⊕ Fin 3) : Matrix (Fin 4) (Fin 4) ℂ :=
  Fermion.Dirac.endEquivMatrix (Fermion.Dirac.gamma mu)

theorem gamma_time (z : CubicalCell4) :
    (externalGamma (Sum.inl 0)).mulVec z = cubicalGammaTime z := by
  unfold externalGamma
  rw [Fermion.Dirac.endEquivMatrix_apply, Fermion.Dirac.gamma_toMatrix]
  funext j
  fin_cases j <;>
    norm_num [Matrix.mulVec, dotProduct, Matrix.mul_apply, Fin.sum_univ_succ,
      Matrix.cons_val_two, Matrix.cons_val_three, cubicalGammaTime, cubicalStandardBeta] <;>
    ring

theorem gamma_space (a : Fin 3) (z : CubicalCell4) :
    (externalGamma (Sum.inr a)).mulVec z = cubicalGammaSpace a z := by
  unfold externalGamma
  rw [Fermion.Dirac.endEquivMatrix_apply, Fermion.Dirac.gamma_toMatrix]
  funext j
  fin_cases a <;> fin_cases j <;>
    norm_num [Matrix.mulVec, dotProduct, Matrix.mul_apply, Fin.sum_univ_succ,
      Matrix.cons_val_two, Matrix.cons_val_three, cubicalGammaSpace, cubicalGammaTime,
      cubicalAlpha, cubicalStandardBeta, cubicalStandardAlphaX,
      cubicalStandardAlphaY, cubicalStandardAlphaZ] <;> first | ring | simp

/-- Imported upper-index gamma matrices reproduce the native covariant
derivative residual, including the speed factor on the spatial derivatives. -/
def externalResidual (m : ℝ) (z dt : CubicalCell4)
    (dx : Fin 3 → CubicalCell4) : CubicalCell4 :=
  fun j =>
    I * (externalGamma (Sum.inl 0)).mulVec dt j +
      I * ∑ a : Fin 3, (c19ContinuumSpeed : ℂ) *
        (externalGamma (Sum.inr a)).mulVec (dx a) j - (m : ℂ) * z j

theorem residual_eq (m : ℝ) (z dt : CubicalCell4) (dx : Fin 3 → CubicalCell4) :
    externalResidual m z dt dx = cubicalCovariantDiracResidual m z dt dx := by
  unfold externalResidual cubicalCovariantDiracResidual
  simp_rw [gamma_time, gamma_space]

/-- The native finite Fourier reconstruction, not an assumed external
solution, satisfies the residual expressed in the independently defined
Physlib gamma matrices. -/
theorem finite_native_fields {Mode : Type} [Fintype Mode] (momentum : Mode → LatticeMomentum)
    (phase : Mode → UniformTwoChannelPhase) (site : InfiniteCubicSite) :
    externalResidual chi0
        (finiteDiracField chi0 momentum phase site)
        (finiteDiracTimeDerivative chi0 momentum phase site)
        (fun a => finiteDiracSpatialDerivative a chi0 momentum phase site) =
      fun _ => 0 := by
  rw [residual_eq]
  exact canonical_finite_fields_obey_covariant_dirac momentum phase site

/-- The actual imported slash lowers spatial components with the Minkowski
metric. The signs and normalization are checked against the cube readout. -/
theorem slash_apply (k : Lorentz.Vector) (z : CubicalCell4) :
    (Fermion.Dirac.Slash.slash k).mulVec z =
      fun j => (k (Sum.inl 0) : ℂ) * cubicalGammaTime z j -
        ∑ a : Fin 3, (k (Sum.inr a) : ℂ) * cubicalGammaSpace a z j := by
  rw [Fermion.Dirac.Slash.slash_eq_sum, Matrix.sum_mulVec]
  funext j
  simp only [Fintype.sum_sum_type, Fin.sum_univ_one, Matrix.smul_mulVec,
    Finset.sum_apply, Pi.smul_apply, smul_eq_mul,
    minkowskiMatrix.inl_0_inl_0, minkowskiMatrix.inr_i_inr_i, one_mul,
    Complex.ofReal_neg, gamma_time, gamma_space, neg_mul, Finset.sum_neg_distrib,
    sub_eq_add_neg]

/-- Native positive-frequency state arising from the phase-space bridge. The
momentum components already carry the continuum spatial calibration. -/
def positiveReadout (k : Lorentz.Vector) (q : UniformCell2) : CubicalCell4 :=
  normalizedPositiveFrequencyEmbedding chi0 (k (Sum.inl 0))
    (k (Sum.inr 0)) (k (Sum.inr 1)) (k (Sum.inr 2)) q

theorem positive_phase_preimage (k : Lorentz.Vector) (q : UniformCell2)
    (he : 0 < k (Sum.inl 0))
    (hshell : k (Sum.inl 0) ^ 2 = chi0 ^ 2 +
      k (Sum.inr 0) ^ 2 + k (Sum.inr 1) ^ 2 + k (Sum.inr 2) ^ 2) :
    ∃ phase : UniformTwoChannelPhase,
      cubicalPhaseReadout (chi0 : ℂ) (k (Sum.inr 0) : ℂ) (k (Sum.inr 1) : ℂ)
        (k (Sum.inr 2) : ℂ) phase = positiveReadout k q ∧
      uniformTwoChannelKleinGordonVector (chi0 : ℂ) (k (Sum.inr 0) : ℂ)
        (k (Sum.inr 1) : ℂ) (k (Sum.inr 2) : ℂ) phase =
        uniformTwoChannelScale (-I * (k (Sum.inl 0) : ℂ)) phase := by
  have hm : chi0 ≠ 0 := by norm_num [chi0]
  have hm0 : 0 < chi0 := by norm_num [chi0]
  have hd : k (Sum.inl 0) + chi0 ≠ 0 := (add_pos he hm0).ne'
  exact normalized_embedding_has_action_positive_preimage chi0 _ _ _ _ hm hd hshell q

/-- Independently defined slash satisfies its physical free on-shell momentum
equation on the action-derived positive-frequency branch. -/
theorem positive_slash (k : Lorentz.Vector) (q : UniformCell2)
    (he : 0 < k (Sum.inl 0))
    (hshell : k (Sum.inl 0) ^ 2 = chi0 ^ 2 +
      k (Sum.inr 0) ^ 2 + k (Sum.inr 1) ^ 2 + k (Sum.inr 2) ^ 2) :
      (Fermion.Dirac.Slash.slash k).mulVec (positiveReadout k q) =
        fun j => (chi0 : ℂ) * positiveReadout k q j := by
  have hm0 : 0 < chi0 := by norm_num [chi0]
  have hd : k (Sum.inl 0) + chi0 ≠ 0 := (add_pos he hm0).ne'
  have hh := normalized_positive_frequency_is_energy_eigenstate chi0
    (k (Sum.inl 0)) (k (Sum.inr 0)) (k (Sum.inr 1)) (k (Sum.inr 2)) hd hshell q
  change cubicalStandardHamiltonian (chi0 : ℂ) (k (Sum.inr 0) : ℂ)
    (k (Sum.inr 1) : ℂ) (k (Sum.inr 2) : ℂ) (positiveReadout k q) =
      (fun j => (k (Sum.inl 0) : ℂ) * positiveReadout k q j) at hh
  rw [slash_apply]
  have h0 := congrFun hh 0
  have h1 := congrFun hh 1
  have h2 := congrFun hh 2
  have h3 := congrFun hh 3
  funext j
  fin_cases j
  all_goals
    simp [cubicalStandardHamiltonian, cubicalStandardSpatial, cubicalGammaSpace,
      cubicalGammaTime, cubicalAlpha, cubicalStandardBeta, cubicalStandardAlphaX,
      cubicalStandardAlphaY, cubicalStandardAlphaZ, Fin.sum_univ_succ] at h0 h1 h2 h3 ⊢
  · linear_combination -h0
  · linear_combination -h1
  · linear_combination h2
  · linear_combination h3

theorem positive_readout_nonzero (k : Lorentz.Vector) (q : UniformCell2)
    (he : 0 < k (Sum.inl 0))
    (hshell : k (Sum.inl 0) ^ 2 = chi0 ^ 2 +
      k (Sum.inr 0) ^ 2 + k (Sum.inr 1) ^ 2 + k (Sum.inr 2) ^ 2)
    (hq : 0 < uniformCell2Density q) :
    0 < cubicalCell4Density (positiveReadout k q) := by
  have hm : 0 < chi0 := by norm_num [chi0]
  have hd : 0 < k (Sum.inl 0) + chi0 := add_pos he hm
  unfold positiveReadout
  rw [normalized_positive_frequency_density _ _ _ _ _ hd hshell]
  exact mul_pos he hq

end LeanDirac.PhyslibComparison
