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

theorem c19_spatial_remainder_bound
    (momentum : LatticeMomentum) (radius : ℝ) (hradius : 0 ≤ radius)
    (hmomentum : ∀ axis, |momentum axis| ≤ radius)
    (hsmall : 2 * radius ≤ 1) :
    |c19SpatialRemainder momentum| ≤ 40 * radius ^ 4 := by
  sorry

theorem reduced_action_tangent (eps : ℝ) (k : LatticeMomentum) (q v : UniformCell2) :
    reducedQuotient eps k q v =
      2 * modalQuadratic k q v - eps^2 * density2 q ^ 2 / 2 := by
  sorry

theorem native_comparison_split (k : LatticeMomentum) (phase : UniformTwoChannelPhase) :
    nativeGenerator k phase =
      ((comparisonGenerator k phase).1,
       fun i => (comparisonGenerator k phase).2 i -
         (c19SpatialRemainder k : ℂ) * phase.1 i) := by
  sorry

theorem prepared_free_dirac_readout (k : LatticeMomentum) :
    Function.Injective (readout k) ∧
    ∀ phase : UniformTwoChannelPhase,
      readout k (comparisonGenerator k phase) =
      fun i => -Complex.I * cubicalStandardHamiltonian 19
        (uniformContinuumPx k) (uniformContinuumPy k) (uniformContinuumPz k)
        (readout k phase) i := by
  sorry
end
end DiracReducedReview
