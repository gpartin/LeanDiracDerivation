/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

import LeanDirac.NativeAction

/-!
# V3.7 native action root

This module states the finalized V3.7 action before importing any Dirac,
Clifford, spinor, or V3.x completion theorem. It preserves the two-field
ontology, equal-grade kinetic metric, and directed C19 wedge-area energy. It
uses the sixth-power radial well and adds the directed C19 chi spring.
-/

namespace LeanDirac

noncomputable section
open BigOperators

def v37RadialWell (chi0Value rhoChi : Real) : Real :=
  (rhoChi - chi0Value^2)^6 / (4 * chi0Value^8)

def v37SitePotential (chi0Value : Real) (state : State Site)
    (site : Site) : Real :=
  let rhoPsi := density (state.psi site)
  let rhoChi := density (state.chi site)
  v37RadialWell chi0Value rhoChi +
    rhoChi * rhoPsi / 2 + rhoPsi^2 / 4

def v37ChiSpringBond (state : State Site) (edge : Bond Site) : Real :=
  edge.weight / 2 * density
    (difference (state.chi edge.source) (state.chi edge.target))

def v37Potential [Fintype Site] [Fintype Edge]
    (chi0Value : Real) (state : State Site) (bond : Edge -> Bond Site) : Real :=
  (Finset.univ.sum fun site => v37SitePotential chi0Value state site) +
    (Finset.univ.sum fun edge =>
      exteriorAreaBond chi0Value state (bond edge)) +
    Finset.univ.sum fun edge => v37ChiSpringBond state (bond edge)

def v37Lagrangian [Fintype Site] [Fintype Edge]
    (chi0Value B : Real) (state : State Site) (velocity : Velocity Site)
    (bond : Edge -> Bond Site) : Real :=
  kinetic B velocity - v37Potential chi0Value state bond

def v37Hamiltonian [Fintype Site] [Fintype Edge]
    (chi0Value B : Real) (state : State Site) (velocity : Velocity Site)
    (bond : Edge -> Bond Site) : Real :=
  kinetic B velocity + v37Potential chi0Value state bond

def v37C19Potential [Fintype Site]
    (chi0Value : Real) (state : State Site)
    (geometry : C19Lattice Site) : Real :=
  v37Potential (Edge := C19Edge Site) chi0Value state (c19Bond geometry)

def v37C19Lagrangian [Fintype Site]
    (chi0Value B : Real) (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site) : Real :=
  v37Lagrangian (Edge := C19Edge Site)
    chi0Value B state velocity (c19Bond geometry)

def v37C19Hamiltonian [Fintype Site]
    (chi0Value B : Real) (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site) : Real :=
  v37Hamiltonian (Edge := C19Edge Site)
    chi0Value B state velocity (c19Bond geometry)

def v37ResearchC19Lagrangian [Fintype Site]
    (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site) : Real :=
  v37C19Lagrangian chi0 chiKineticNormalization state velocity geometry

def v37ResearchC19Hamiltonian [Fintype Site]
    (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site) : Real :=
  v37C19Hamiltonian chi0 chiKineticNormalization state velocity geometry

theorem v37_research_action_uses_equal_grade_kinetic_weight
    [Fintype Site] (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site) :
    v37ResearchC19Lagrangian state velocity geometry =
      v37C19Lagrangian chi0 1 state velocity geometry := by
  simp [v37ResearchC19Lagrangian, chi_kinetic_normalization_eq_one]

theorem v37_research_hamiltonian_uses_equal_grade_kinetic_weight
    [Fintype Site] (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site) :
    v37ResearchC19Hamiltonian state velocity geometry =
      v37C19Hamiltonian chi0 1 state velocity geometry := by
  simp [v37ResearchC19Hamiltonian, chi_kinetic_normalization_eq_one]

theorem v37_radial_well_nonnegative
    (chi0Value rhoChi : Real) (hchi : 0 < chi0Value) :
    0 <= v37RadialWell chi0Value rhoChi := by
  unfold v37RadialWell
  positivity

theorem v37_site_potential_nonnegative
    (chi0Value : Real) (state : State Site) (site : Site)
    (hchi : 0 < chi0Value) :
    0 <= v37SitePotential chi0Value state site := by
  unfold v37SitePotential
  dsimp
  have hp := density_nonnegative (state.psi site)
  have hx := density_nonnegative (state.chi site)
  have hr := v37_radial_well_nonnegative chi0Value
    (density (state.chi site)) hchi
  positivity

theorem v37_chi_spring_bond_nonnegative
    (state : State Site) (edge : Bond Site)
    (hweight : 0 <= edge.weight) :
    0 <= v37ChiSpringBond state edge := by
  unfold v37ChiSpringBond
  exact mul_nonneg (div_nonneg hweight (by norm_num))
    (density_nonnegative _)

theorem v37_potential_nonnegative [Fintype Site] [Fintype Edge]
    (chi0Value : Real) (state : State Site) (bond : Edge -> Bond Site)
    (hchi : 0 < chi0Value) (hweight : forall edge, 0 <= (bond edge).weight) :
    0 <= v37Potential chi0Value state bond := by
  unfold v37Potential
  apply add_nonneg
  · apply add_nonneg
    · exact Finset.sum_nonneg (fun site _ =>
        v37_site_potential_nonnegative chi0Value state site hchi)
    · exact Finset.sum_nonneg (fun edge _ =>
        exterior_area_bond_nonnegative chi0Value state (bond edge)
          hchi (hweight edge))
  · exact Finset.sum_nonneg (fun edge _ =>
      v37_chi_spring_bond_nonnegative state (bond edge) (hweight edge))

theorem v37_c19_hamiltonian_nonnegative [Fintype Site]
    (chi0Value B : Real) (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site) (hchi : 0 < chi0Value) (hB : 0 <= B) :
    0 <= v37C19Hamiltonian chi0Value B state velocity geometry := by
  unfold v37C19Hamiltonian v37Hamiltonian
  exact add_nonneg (kinetic_nonnegative B velocity hB)
    (v37_potential_nonnegative chi0Value state (c19Bond geometry) hchi
      (fun edge => le_of_lt (c19_bond_weight_positive geometry edge)))

structure V37NativeActionCertificate : Prop where
  chi0Value : chi0 = 19
  kappaValue : kappa = 19
  kineticWeight : chiKineticNormalization = 1
  actionValue : forall [Fintype Site] (state : State Site)
    (velocity : Velocity Site) (geometry : C19Lattice Site),
    v37ResearchC19Lagrangian state velocity geometry =
      v37C19Lagrangian 19 1 state velocity geometry
  nonnegativeHamiltonian : forall [Fintype Site]
    (state : State Site) (velocity : Velocity Site)
    (geometry : C19Lattice Site),
    0 <= v37ResearchC19Hamiltonian state velocity geometry

theorem v37_native_action : V37NativeActionCertificate where
  chi0Value := by norm_num [chi0]
  kappaValue := kappa_eq_nineteen
  kineticWeight := chi_kinetic_normalization_eq_one
  actionValue := by
    intro Site inst state velocity geometry
    simp [v37ResearchC19Lagrangian, chi0,
      chi_kinetic_normalization_eq_one]
  nonnegativeHamiltonian := by
    intro Site inst state velocity geometry
    rw [v37_research_hamiltonian_uses_equal_grade_kinetic_weight]
    exact v37_c19_hamiltonian_nonnegative chi0 1 state velocity geometry
      (by norm_num [chi0]) (by norm_num)

#print axioms v37_native_action

end
end LeanDirac
