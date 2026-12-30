/- Copyright (c) 2026 G. D. Partin; MIT. AI-assisted review interface. -/
module
public import Mathlib

@[expose] public section
namespace DiracReducedReview
noncomputable section
open BigOperators Complex Filter Topology

abbrev C19Neighbor := Fin 18

/-- The integer coordinate along `axis` of the offset vector of `neighbor`: each face neighbor
has one entry `±1`, each edge neighbor has two entries `±1`, and all other entries are `0`. -/
def c19Coord (axis : Fin 3) (neighbor : C19Neighbor) : ℤ :=
  match neighbor.val, axis.val with
  | 0, 0 => 1 | 1, 0 => -1 | 2, 1 => 1 | 3, 1 => -1
  | 4, 2 => 1 | 5, 2 => -1
  | 6, 0 => -1 | 6, 1 => -1
  | 7, 0 => -1 | 7, 1 => 1
  | 8, 0 => 1 | 8, 1 => -1
  | 9, 0 => 1 | 9, 1 => 1
  | 10, 0 => -1 | 10, 2 => -1
  | 11, 0 => -1 | 11, 2 => 1
  | 12, 0 => 1 | 12, 2 => -1
  | 13, 0 => 1 | 13, 2 => 1
  | 14, 1 => -1 | 14, 2 => -1
  | 15, 1 => -1 | 15, 2 => 1
  | 16, 1 => 1 | 16, 2 => -1
  | 17, 1 => 1 | 17, 2 => 1
  | _, _ => 0

/-- The bond weight of a C19 neighbor: `2` for the six face neighbors (indices below `6`) and
`1` for the twelve edge neighbors. -/
def c19Weight (neighbor : C19Neighbor) : ℝ :=
  if neighbor.val < 6 then 2 else 1

abbrev LatticeMomentum := Fin 3 → ℝ

def c19PhaseAngle (momentum : LatticeMomentum)
    (direction : C19Neighbor) : ℝ :=
  ∑ axis, momentum axis * (c19Coord axis direction : ℝ)

def c19Character (momentum : LatticeMomentum)
    (direction : C19Neighbor) : ℂ :=
  Complex.exp (I * (c19PhaseAngle momentum direction : ℂ))

def c19TransportSymbol (momentum : LatticeMomentum) : ℝ :=
  ∑ direction,
    c19Weight direction *
      Complex.normSq (1 - c19Character momentum direction)

def c19ContinuumSpeed : ℝ := Real.sqrt 12

def c19QuadraticSymbol (momentum : LatticeMomentum) : ℝ :=
  12 * (momentum 0 ^ 2 + momentum 1 ^ 2 + momentum 2 ^ 2)

def c19SpatialRemainder (momentum : LatticeMomentum) : ℝ :=
  c19TransportSymbol momentum - c19QuadraticSymbol momentum

abbrev UniformCell2 := Fin 2 → ℂ
abbrev UniformTwoChannelPhase := UniformCell2 × UniformCell2
abbrev CubicalCell4 := Fin 4 → ℂ

def cubicalStandardBeta (z : CubicalCell4) : CubicalCell4
  | 0 => z 0 | 1 => z 1 | 2 => -z 2 | _ => -z 3

/-- The transport matrix for the first physical momentum component. -/
def cubicalStandardAlphaX (z : CubicalCell4) : CubicalCell4
  | 0 => z 3 | 1 => z 2 | 2 => z 1 | _ => z 0

/-- The transport matrix for the second physical momentum component. -/
def cubicalStandardAlphaY (z : CubicalCell4) : CubicalCell4
  | 0 => -I * z 3 | 1 => I * z 2 | 2 => -I * z 1 | _ => I * z 0

/-- The transport matrix for the third physical momentum component. -/
def cubicalStandardAlphaZ (z : CubicalCell4) : CubicalCell4
  | 0 => z 2 | 1 => -z 3 | 2 => z 0 | _ => -z 1

/-- The momentum-weighted spatial Dirac matrix in standard coordinates. -/
def cubicalStandardSpatial
    (px py pz : ℂ) (z : CubicalCell4) : CubicalCell4 := fun component =>
  px * cubicalStandardAlphaX z component +
    py * cubicalStandardAlphaY z component +
    pz * cubicalStandardAlphaZ z component

/-- The free Dirac Hamiltonian with mass and all three momentum components. -/
def cubicalStandardHamiltonian
    (mass px py pz : ℂ) (z : CubicalCell4) : CubicalCell4 := fun component =>
  mass * cubicalStandardBeta z component +
    cubicalStandardSpatial px py pz z component

def uniformTwoChannelKleinGordonVector
    (mass px py pz : ℂ)
    (phase : UniformTwoChannelPhase) : UniformTwoChannelPhase :=
  (phase.2, fun component =>
    -(mass ^ 2 + px ^ 2 + py ^ 2 + pz ^ 2) * phase.1 component)

def uniformContinuumPx (momentum : LatticeMomentum) : ℂ :=
  (c19ContinuumSpeed * momentum 0 : ℝ)

/-- The second physical momentum coordinate, scaled by the C19 propagation speed. -/
def uniformContinuumPy (momentum : LatticeMomentum) : ℂ :=
  (c19ContinuumSpeed * momentum 1 : ℝ)

/-- The third physical momentum coordinate, scaled by the C19 propagation speed. -/
def uniformContinuumPz (momentum : LatticeMomentum) : ℂ :=
  (c19ContinuumSpeed * momentum 2 : ℝ)

def cubicalUpperEmbedding (position : UniformCell2) : CubicalCell4
  | 0 => position 0
  | 1 => position 1
  | _ => 0

def cubicalSpatialLower
    (px py pz : ℂ) (position : UniformCell2) : UniformCell2
  | 0 => cubicalStandardSpatial px py pz
      (cubicalUpperEmbedding position) 2
  | _ => cubicalStandardSpatial px py pz
      (cubicalUpperEmbedding position) 3

def cubicalPhaseLower
    (mass px py pz : ℂ) (phase : UniformTwoChannelPhase) : UniformCell2 :=
  fun component =>
    (I * phase.2 component +
      cubicalSpatialLower px py pz phase.1 component) / mass

def cubicalPhaseReadout
    (mass px py pz : ℂ) (phase : UniformTwoChannelPhase) : CubicalCell4
  | 0 => phase.1 0 + cubicalPhaseLower mass px py pz phase 0
  | 1 => phase.1 1 + cubicalPhaseLower mass px py pz phase 1
  | 2 => -phase.1 0 + cubicalPhaseLower mass px py pz phase 0
  | _ => -phase.1 1 + cubicalPhaseLower mass px py pz phase 1

/-- This explicitly reduced action is scoped to a fixed, prepared transverse mode.
It is not the full two-field lattice action. -/
def density2 (z : UniformCell2) : ℝ := Complex.normSq (z 0) + Complex.normSq (z 1)

def reducedAction (eps : ℝ) (k : LatticeMomentum) (q v : UniformCell2) : ℝ :=
  eps^2 * density2 v / 2 -
  (19^2 * eps^2 * density2 q / 2 + eps^4 * density2 q ^ 2 / 4 +
    eps^2 * density2 q * c19TransportSymbol k / 2)

def modalQuadratic (k : LatticeMomentum) (q v : UniformCell2) : ℝ :=
  density2 v / 2 - (19^2 + c19TransportSymbol k) * density2 q / 2

def reducedQuotient (eps : ℝ) (k : LatticeMomentum) (q v : UniformCell2) : ℝ :=
  if eps = 0 then 2 * modalQuadratic k q v
  else (reducedAction eps k q v + reducedAction (-eps) k q v -
    2 * reducedAction 0 k q v) / eps^2

def nativeGenerator (k : LatticeMomentum) (phase : UniformTwoChannelPhase) :
    UniformTwoChannelPhase :=
  (phase.2, fun i => -(((19 : ℝ)^2 + c19TransportSymbol k : ℝ) : ℂ) * phase.1 i)

def comparisonGenerator (k : LatticeMomentum) (phase : UniformTwoChannelPhase) :
    UniformTwoChannelPhase :=
  uniformTwoChannelKleinGordonVector 19 (uniformContinuumPx k)
    (uniformContinuumPy k) (uniformContinuumPz k) phase

def readout (k : LatticeMomentum) (phase : UniformTwoChannelPhase) : CubicalCell4 :=
  cubicalPhaseReadout 19 (uniformContinuumPx k)
    (uniformContinuumPy k) (uniformContinuumPz k) phase

theorem c19_weight_positive (neighbor : C19Neighbor) :
    0 < c19Weight neighbor := by
  unfold c19Weight
  split <;> norm_num

theorem c19_continuum_speed_square : c19ContinuumSpeed ^ 2 = 12 := by
  norm_num [c19ContinuumSpeed]

theorem normSq_one_sub_exp_I (angle : ℝ) :
    Complex.normSq
        (1 - Complex.exp (Complex.I * (angle : ℂ))) =
      2 * (1 - Real.cos angle) := by
  rw [mul_comm, Complex.exp_ofReal_mul_I]
  rw [Complex.normSq_apply]
  simp [Complex.cos_ofReal_re, Complex.sin_ofReal_re]
  nlinarith [Real.sin_sq_add_cos_sq angle]

theorem c19_quadratic_symbol_is_phase_square_sum
    (momentum : LatticeMomentum) :
    c19QuadraticSymbol momentum =
      ∑ direction,
        c19Weight direction * c19PhaseAngle momentum direction ^ 2 := by
  unfold c19QuadraticSymbol c19PhaseAngle
  simp only [Fin.sum_univ_succ]
  simp [c19Weight, c19Coord]
  ring

theorem c19_spatial_remainder_is_bond_error_sum
    (momentum : LatticeMomentum) :
    c19SpatialRemainder momentum =
      ∑ direction, c19Weight direction *
        (2 * (1 - Real.cos (c19PhaseAngle momentum direction)) -
          c19PhaseAngle momentum direction ^ 2) := by
  rw [c19SpatialRemainder, c19_quadratic_symbol_is_phase_square_sum]
  unfold c19TransportSymbol
  simp_rw [c19Character, normSq_one_sub_exp_I]
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro direction _
  ring

private def c19CoordL1 (direction : C19Neighbor) : Nat :=
  ∑ axis : Fin 3, (c19Coord axis direction).natAbs

private theorem c19_coord_l1_le_two (direction : C19Neighbor) :
    c19CoordL1 direction ≤ 2 := by
  fin_cases direction <;> decide

private theorem c19_coord_abs_sum_le_two (direction : C19Neighbor) :
    (∑ axis : Fin 3, |(c19Coord axis direction : ℝ)|) ≤ 2 := by
  have h := c19_coord_l1_le_two direction
  unfold c19CoordL1 at h
  calc
    (∑ axis : Fin 3, |(c19Coord axis direction : ℝ)|) =
        ∑ axis : Fin 3, ((c19Coord axis direction).natAbs : ℝ) := by
      apply Finset.sum_congr rfl
      intro axis _
      calc
        |(c19Coord axis direction : ℝ)| =
            ((|c19Coord axis direction| : ℤ) : ℝ) := Int.cast_abs.symm
        _ = ((c19Coord axis direction).natAbs : ℝ) := by
          rw [Int.abs_eq_natAbs, Int.cast_natCast]
    _ ≤ 2 := by exact_mod_cast h

theorem c19_phase_angle_abs_le_two_mul
    (momentum : LatticeMomentum) (radius : ℝ) (hradius : 0 ≤ radius)
    (hmomentum : ∀ axis, |momentum axis| ≤ radius)
    (direction : C19Neighbor) :
    |c19PhaseAngle momentum direction| ≤ 2 * radius := by
  unfold c19PhaseAngle
  calc
    |∑ axis, momentum axis * (c19Coord axis direction : ℝ)| ≤
        ∑ axis, |momentum axis * (c19Coord axis direction : ℝ)| :=
      Finset.abs_sum_le_sum_abs _ _
    _ = ∑ axis, |momentum axis| * |(c19Coord axis direction : ℝ)| := by
      apply Finset.sum_congr rfl
      intro axis _
      rw [abs_mul]
    _ ≤ ∑ axis, radius * |(c19Coord axis direction : ℝ)| := by
      apply Finset.sum_le_sum
      intro axis _
      exact mul_le_mul_of_nonneg_right (hmomentum axis) (abs_nonneg _)
    _ = radius * ∑ axis, |(c19Coord axis direction : ℝ)| := by
      rw [Finset.mul_sum]
    _ ≤ radius * 2 :=
      mul_le_mul_of_nonneg_left (c19_coord_abs_sum_le_two direction) hradius
    _ = 2 * radius := by ring

theorem cosine_phase_error_bound
    (angle radius : ℝ) (_hradius : 0 ≤ radius)
    (hangle : |angle| ≤ 2 * radius) (hsmall : 2 * radius ≤ 1) :
    |2 * (1 - Real.cos angle) - angle ^ 2| ≤ (5/3 : ℝ) * radius ^ 4 := by
  have hunit : |angle| ≤ 1 := hangle.trans hsmall
  have hcos := Real.cos_bound hunit
  have hpow : |angle|^4 ≤ (2 * radius) ^ 4 :=
    pow_le_pow_left₀ (abs_nonneg angle) hangle 4
  calc
    |2 * (1 - Real.cos angle) - angle ^ 2| =
        2 * |Real.cos angle - (1 - angle ^ 2 / 2)| := by
          rw [show 2 * (1 - Real.cos angle) - angle ^ 2 =
            -2 * (Real.cos angle - (1 - angle ^ 2 / 2)) by ring]
          simp
    _ ≤ 2 * (|angle|^4 * (5/96 : ℝ)) := by nlinarith
    _ ≤ 2 * ((2 * radius) ^ 4 * (5/96 : ℝ)) := by nlinarith
    _ = (5/3 : ℝ) * radius ^ 4 := by ring

theorem c19_spatial_remainder_bound
    (momentum : LatticeMomentum) (radius : ℝ) (hradius : 0 ≤ radius)
    (hmomentum : ∀ axis, |momentum axis| ≤ radius)
    (hsmall : 2 * radius ≤ 1) :
    |c19SpatialRemainder momentum| ≤ 40 * radius ^ 4 := by
  rw [c19_spatial_remainder_is_bond_error_sum]
  calc
    |∑ direction, c19Weight direction *
        (2 * (1 - Real.cos (c19PhaseAngle momentum direction)) -
          c19PhaseAngle momentum direction ^ 2)| ≤
      ∑ direction, |c19Weight direction *
        (2 * (1 - Real.cos (c19PhaseAngle momentum direction)) -
          c19PhaseAngle momentum direction ^ 2)| :=
        Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ direction, c19Weight direction * ((5/3 : ℝ) * radius ^ 4) := by
      apply Finset.sum_le_sum
      intro direction _
      rw [abs_mul, abs_of_pos (c19_weight_positive direction)]
      exact mul_le_mul_of_nonneg_left
        (cosine_phase_error_bound
          (c19PhaseAngle momentum direction) radius hradius
          (c19_phase_angle_abs_le_two_mul momentum radius hradius
            hmomentum direction) hsmall)
        (le_of_lt (c19_weight_positive direction))
    _ = 40 * radius ^ 4 := by
      have hweights : ∑ direction, c19Weight direction = 24 := by
        norm_num [c19Weight, Fin.sum_univ_succ]
      rw [← Finset.sum_mul, hweights]
      ring

theorem cubical_phase_readout_intertwines
    (mass px py pz : ℂ) (hmass : mass ≠ 0)
    (phase : UniformTwoChannelPhase) :
    cubicalPhaseReadout mass px py pz
        (uniformTwoChannelKleinGordonVector mass px py pz phase) =
      fun component =>
        -I * cubicalStandardHamiltonian mass px py pz
          (cubicalPhaseReadout mass px py pz phase) component := by
  have hI3 : I ^ 3 = -I := by
    rw [pow_succ, Complex.I_sq]
    ring
  funext component
  fin_cases component <;>
    simp [cubicalPhaseReadout, cubicalPhaseLower, cubicalSpatialLower,
      cubicalUpperEmbedding, uniformTwoChannelKleinGordonVector,
      cubicalStandardHamiltonian, cubicalStandardSpatial,
      cubicalStandardBeta, cubicalStandardAlphaX,
      cubicalStandardAlphaY, cubicalStandardAlphaZ] <;>
    field_simp [hmass] <;>
    ring_nf <;> simp only [Complex.I_sq, hI3] <;> ring

theorem cubical_phase_readout_injective
    (mass px py pz : ℂ) (hmass : mass ≠ 0) :
    Function.Injective (cubicalPhaseReadout mass px py pz) := by
  intro first second h
  have h0 := congrFun h 0
  have h1 := congrFun h 1
  have h2 := congrFun h 2
  have h3 := congrFun h 3
  have hpos0 : first.1 0 = second.1 0 := by
    simp [cubicalPhaseReadout] at h0 h2
    linear_combination (h0 - h2) / 2
  have hpos1 : first.1 1 = second.1 1 := by
    simp [cubicalPhaseReadout] at h1 h3
    linear_combination (h1 - h3) / 2
  have hposition : first.1 = second.1 := by
    funext component
    fin_cases component
    · exact hpos0
    · exact hpos1
  have hlower0 :
      cubicalPhaseLower mass px py pz first 0 =
        cubicalPhaseLower mass px py pz second 0 := by
    simp only [cubicalPhaseReadout] at h0
    rw [hpos0] at h0
    exact add_left_cancel h0
  have hlower1 :
      cubicalPhaseLower mass px py pz first 1 =
        cubicalPhaseLower mass px py pz second 1 := by
    simp only [cubicalPhaseReadout] at h1
    rw [hpos1] at h1
    exact add_left_cancel h1
  apply Prod.ext
  · exact hposition
  · funext component
    have hlower :
        cubicalPhaseLower mass px py pz first component =
          cubicalPhaseLower mass px py pz second component := by
      fin_cases component
      · exact hlower0
      · exact hlower1
    simp only [cubicalPhaseLower] at hlower
    have hnTimesMass := (div_eq_div_iff hmass hmass).mp hlower
    have hn := mul_right_cancel₀ hmass hnTimesMass
    rw [hposition] at hn
    have hi : I * first.2 component = I * second.2 component :=
      add_right_cancel hn
    exact mul_left_cancel₀ I_ne_zero hi

theorem reduced_action_tangent (eps : ℝ) (k : LatticeMomentum) (q v : UniformCell2) :
    reducedQuotient eps k q v =
      2 * modalQuadratic k q v - eps^2 * density2 q ^ 2 / 2 := by
  by_cases h : eps = 0
  · subst eps
    simp [reducedQuotient]
  · rw [reducedQuotient, if_neg h]
    unfold reducedAction modalQuadratic
    field_simp [h]
    ring

theorem native_comparison_split (k : LatticeMomentum) (phase : UniformTwoChannelPhase) :
    nativeGenerator k phase =
      ((comparisonGenerator k phase).1,
       fun i => (comparisonGenerator k phase).2 i -
         (c19SpatialRemainder k : ℂ) * phase.1 i) := by
  have hreal : (19 : ℝ)^2 + c19QuadraticSymbol k =
      19^2 + (c19ContinuumSpeed * k 0)^2 +
      (c19ContinuumSpeed * k 1)^2 + (c19ContinuumSpeed * k 2)^2 := by
    unfold c19QuadraticSymbol
    rw [mul_pow, mul_pow, mul_pow, c19_continuum_speed_square]
    ring
  have hc : (((19 : ℝ)^2 + c19QuadraticSymbol k : ℝ) : ℂ) =
      19^2 + (uniformContinuumPx k)^2 + (uniformContinuumPy k)^2 +
      (uniformContinuumPz k)^2 := by
    simp only [uniformContinuumPx, uniformContinuumPy, uniformContinuumPz]
    exact_mod_cast hreal
  apply Prod.ext
  · rfl
  · funext i
    simp only [nativeGenerator, comparisonGenerator, uniformTwoChannelKleinGordonVector]
    rw [← hc]
    unfold c19SpatialRemainder
    push_cast
    ring

theorem prepared_free_dirac_readout (k : LatticeMomentum) :
    Function.Injective (readout k) ∧
    ∀ phase : UniformTwoChannelPhase,
      readout k (comparisonGenerator k phase) =
      fun i => -Complex.I * cubicalStandardHamiltonian 19
        (uniformContinuumPx k) (uniformContinuumPy k) (uniformContinuumPz k)
        (readout k phase) i := by
  constructor
  · exact cubical_phase_readout_injective 19 _ _ _ (by norm_num)
  · intro phase
    exact cubical_phase_readout_intertwines 19 _ _ _ (by norm_num) phase
end
end DiracReducedReview
