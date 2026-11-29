/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

module

public import LeanDirac.C19Geometry

@[expose] public section

namespace LeanDirac

/-!
DIRAC-001: explicit native-framework boundary.

This gate fixes the two native complex-C3 field families, the declared
constants, and the positive C19 neighborhood weights.  It makes no action,
prepared-background, spinor, electron, or Dirac claim.
-/

theorem dirac001_native_framework (state : State Site) :
    chi0 = 19 ∧
    kappa = 19 ∧
    chiKineticNormalization = 1 ∧
    state = ⟨state.psi, state.chi⟩ ∧
    ∀ neighbor : C19Neighbor, 0 < c19Weight neighbor := by
  exact ⟨rfl, kappa_eq_nineteen, chi_kinetic_normalization_eq_one,
    state_has_exactly_two_field_families state, c19_weight_positive⟩

end LeanDirac

