/- Copyright (c) 2026 G. D. Partin; MIT. AI-assisted review interface. -/
module
public import LeanDirac.SubstrateActionFreeDirac

@[expose] public section
namespace DiracPinnedReview
open LeanDirac Complex Filter Topology
noncomputable section

def reviewTangentQuotient
    {L : Nat} [NeZero L] {momentum : LatticeMomentum}
    (eps : Real) (mode : PeriodicC19FourierMode L momentum)
    (position velocity : UniformCell2) : Real :=
  if eps = 0 then
    2 * periodicSiteCount L *
      uniformVacuumModalLagrangian chi0 momentum position velocity
  else
    (normalizedSubstrateC19Lagrangian
        (periodicModeState chi0 eps mode position)
        (periodicModeVelocity eps mode velocity)
        (periodicC19Geometry L) +
      normalizedSubstrateC19Lagrangian
        (periodicModeState chi0 (-eps) mode position)
        (periodicModeVelocity (-eps) mode velocity)
        (periodicC19Geometry L) -
      2 * normalizedSubstrateC19Lagrangian
        (periodicModeState chi0 0 mode position)
        (periodicModeVelocity 0 mode velocity)
        (periodicC19Geometry L)) / eps ^ 2

def reviewActionModeToFreeDirac : Prop :=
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
      substratePotentialFirstVariation chi0
        (uniformTransverseState chi0 eps
          (periodicModeField mode (phase.1 0))
          (periodicModeField mode (phase.1 1)))
        (periodicLongitudinalPsiDirection longitudinal)
        (c19Bond (periodicC19Geometry L)) = 0) /\
    (forall chiDirection,
      AnalyticHasDerivAt
        (fun eps : Real =>
          substratePotentialFirstVariation chi0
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
          substratePotentialFirstVariation chi0
            (uniformTransverseState chi0 eps
              (periodicModeField mode (phase.1 0))
              (periodicModeField mode (phase.1 1)))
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
            reviewTangentQuotient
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
    |c19SpatialRemainder momentum| <= 40 * radius ^ 4 /\
    cubicalCovariantDiracResidual chi0
        (uniformActionToStandardDirac chi0 momentum phase)
        (uniformActionToStandardDirac chi0 momentum
          (uniformVacuumContinuumGenerator chi0 momentum phase))
        (uniformPlaneWaveSpatialDerivative momentum
          (uniformActionToStandardDirac chi0 momentum phase)) =
      fun _ => 0

theorem substrate_action_mode_to_free_dirac : reviewActionModeToFreeDirac := by
  exact LeanDirac.substrate_action_mode_to_free_dirac

end
end DiracPinnedReview
