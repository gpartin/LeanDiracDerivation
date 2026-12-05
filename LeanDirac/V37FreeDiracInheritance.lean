/-
Copyright (c) 2026 G. D. Partin. All rights reserved.
Released under MIT license as described in the file LICENSE.
Authors: G. D. Partin
-/

import LeanDirac.V37TransverseActionCompatibility

/-!
# V3.7 Stage 6: free Dirac inheritance

The V3.7 first variation and tangent quotient are defined from the V3.7 action
itself. Exact equality on the selected transverse family identifies them with
the already-audited V3.6 expressions. The complete V3.6 free-Dirac result is
then transported without weakening its conclusion.
-/

namespace LeanDirac

noncomputable section
open Complex Filter Topology

def periodicV37ResearchLagrangianTangentQuotient
    {L : Nat} [NeZero L] {momentum : LatticeMomentum}
    (eps : Real) (mode : PeriodicC19FourierMode L momentum)
    (position velocity : UniformCell2) : Real :=
  if eps = 0 then
    2 * periodicSiteCount L *
      uniformVacuumModalLagrangian chi0 momentum position velocity
  else
    (v37ResearchC19Lagrangian
        (periodicModeState chi0 eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L) +
      v37ResearchC19Lagrangian
        (periodicModeState chi0 (-eps) mode position)
        (periodicModeVelocity (-eps) mode velocity)
        (periodicC19Geometry L) -
      2 * v37ResearchC19Lagrangian
        (periodicModeState chi0 0 mode position)
        (periodicModeVelocity 0 mode velocity)
        (periodicC19Geometry L)) / eps^2

theorem periodic_v37_research_tangent_quotient_eq_v36
    {L : Nat} [NeZero L] {momentum : LatticeMomentum}
    (eps : Real) (mode : PeriodicC19FourierMode L momentum)
    (position velocity : UniformCell2) :
    periodicV37ResearchLagrangianTangentQuotient
        eps mode position velocity =
      periodicV36ResearchLagrangianTangentQuotient
        eps mode position velocity := by
  unfold periodicV37ResearchLagrangianTangentQuotient
    periodicV36ResearchLagrangianTangentQuotient
  split
  · rfl
  · rw [periodic_v37_research_lagrangian_eq_v36,
      periodic_v37_research_lagrangian_eq_v36,
      periodic_v37_research_lagrangian_eq_v36]

theorem periodic_v37_research_tangent_tends_to_modal
    {L : Nat} [NeZero L] {momentum : LatticeMomentum}
    (mode : PeriodicC19FourierMode L momentum)
    (position velocity : UniformCell2) :
    Tendsto
      (fun eps : Real =>
        periodicV37ResearchLagrangianTangentQuotient
          eps mode position velocity)
      (nhds 0)
      (nhds (2 * periodicSiteCount L *
        uniformVacuumModalLagrangian
          chi0 momentum position velocity)) := by
  simp_rw [periodic_v37_research_tangent_quotient_eq_v36]
  rw [show (fun eps : Real =>
      periodicV36ResearchLagrangianTangentQuotient
        eps mode position velocity) =
      (fun eps : Real => periodicC19LagrangianTangentQuotient
        chi0 chiKineticNormalization eps mode position velocity) by rfl]
  exact periodic_c19_lagrangian_tangent_tends_to_modal
    chi0 chiKineticNormalization (by norm_num [chi0])
    mode position velocity

/-- The complete action-to-Dirac conclusion with the V3.7 first variation and
V3.7 action-defined tangent quotient named directly in the statement. -/
def V37LiveActionModeToFreeDirac : Prop :=
  forall {L : Nat} [NeZero L] (momentum : LatticeMomentum)
    (mode : PeriodicC19FourierMode L momentum)
    (phase : UniformTwoChannelPhase) (direction : UniformCell2)
    (radius : Real), 0 <= radius ->
    (forall axis, |momentum axis| <= radius) ->
    2 * radius <= 1 ->
    Function.Injective (periodicFullNativeTangentEmbed mode) /\
    periodicNativeTransverseTangentGenerator chi0
        (periodicFullNativeTangentEmbed mode phase) =
      periodicFullNativeTangentEmbed mode
        (uniformVacuumNativeGenerator chi0 momentum phase) /\
    (forall candidate : UniformTwoChannelPhase -> CubicalCell4,
      (forall nativePhase,
        cubicalStandardPosition (candidate nativePhase) = nativePhase.1) ->
      (forall nativePhase,
        candidate (uniformTwoChannelKleinGordonVector (chi0 : Complex)
            (uniformContinuumPx momentum)
            (uniformContinuumPy momentum)
            (uniformContinuumPz momentum) nativePhase) =
          fun component =>
            -I * cubicalStandardHamiltonian (chi0 : Complex)
              (uniformContinuumPx momentum)
              (uniformContinuumPy momentum)
              (uniformContinuumPz momentum)
              (candidate nativePhase) component) ->
      candidate = cubicalPhaseReadout (chi0 : Complex)
        (uniformContinuumPx momentum)
        (uniformContinuumPy momentum)
        (uniformContinuumPz momentum)) /\
    (forall eps longitudinal,
      v37PotentialFirstVariation chi0
        (uniformTransverseState chi0 eps
          (periodicModeField mode (phase.1 0))
          (periodicModeField mode (phase.1 1)))
        (periodicLongitudinalPsiDirection longitudinal)
        (c19Bond (periodicC19Geometry L)) = 0) /\
    (forall chiDirection,
      AnalyticHasDerivAt
        (fun eps : Real =>
          v37PotentialFirstVariation chi0
            (uniformTransverseState chi0 eps
              (periodicModeField mode (phase.1 0))
              (periodicModeField mode (phase.1 1)))
            (pureChiDirection chiDirection)
            (c19Bond (periodicC19Geometry L))) 0 0) /\
    periodicTransverseGenerator chi0 (periodicModePhaseEmbed mode phase) =
      periodicModePhaseEmbed mode
        (uniformVacuumNativeGenerator chi0 momentum phase) /\
    ((forall (component : Fin 2) (site : PeriodicCubicSite L)
        (testAmplitude : Complex),
      AnalyticHasDerivAt
        (fun eps : Real =>
          v37PotentialFirstVariation chi0
            (periodicTransverseComponentState chi0 eps component
              (periodicModeField mode (phase.1 component)))
            (periodicTransverseComponentDirection component
              (periodicSingleSiteScalarDirection site testAmplitude))
            (c19Bond (periodicC19Geometry L)))
        (-uniformScalarRealPair
          (periodicModeField mode
            ((uniformVacuumModalAcceleration
              chi0 momentum phase.1) component) site)
          testAmplitude) 0) /\
      Tendsto
          (fun eps : Real =>
            periodicV37ResearchLagrangianTangentQuotient
              eps mode phase.1 phase.2)
          (nhds 0)
          (nhds (2 * periodicSiteCount L *
            uniformVacuumModalLagrangian
              chi0 momentum phase.1 phase.2)) /\
      (uniformCell2RealPair
          (uniformVacuumModalAcceleration chi0 momentum phase.1) direction +
        uniformVacuumModalPotentialVariation
          chi0 momentum phase.1 direction = 0)) /\
    (uniformVacuumNativeGenerator chi0 momentum phase =
      (fun component =>
        (uniformVacuumContinuumGenerator chi0 momentum phase).1 component +
          (uniformNativeSpatialDefectPhase momentum phase).1 component,
       fun component =>
        (uniformVacuumContinuumGenerator chi0 momentum phase).2 component +
          (uniformNativeSpatialDefectPhase momentum phase).2 component)) /\
    |c19SpatialRemainder momentum| <= 40 * radius^4 /\
    cubicalCovariantDiracResidual chi0
        (uniformActionToStandardDirac chi0 momentum phase)
        (uniformActionToStandardDirac chi0 momentum
          (uniformVacuumContinuumGenerator chi0 momentum phase))
        (uniformPlaneWaveSpatialDerivative momentum
          (uniformActionToStandardDirac chi0 momentum phase)) =
      fun _ => 0

theorem v37_live_research_action_mode_to_free_dirac :
    V37LiveActionModeToFreeDirac := by
  intro L inst momentum mode phase direction radius hradius hmomentum hsmall
  simpa only [
    v37_uniform_transverse_potential_first_variation_eq_v36,
    v37_periodic_transverse_component_first_variation_eq_v36,
    periodic_v37_research_tangent_quotient_eq_v36] using
    (v36_live_research_action_mode_to_free_dirac momentum mode phase direction
      radius hradius hmomentum hsmall)

structure V37FreeDiracInheritanceCertificate : Prop where
  actionRoot : V37SharedEinsteinActionCertificate
  nonlinearDifference : V37ActionDifferenceCertificate
  transverseCompatibility : V37TransverseActionCompatibilityCertificate
  liveActionToFreeDirac : V37LiveActionModeToFreeDirac

theorem v37_free_dirac_inheritance : V37FreeDiracInheritanceCertificate where
  actionRoot := v37_shared_einstein_action
  nonlinearDifference := v37_action_difference
  transverseCompatibility := v37_transverse_action_compatibility
  liveActionToFreeDirac := v37_live_research_action_mode_to_free_dirac

#print axioms v37_live_research_action_mode_to_free_dirac
#print axioms v37_free_dirac_inheritance

end
end LeanDirac
