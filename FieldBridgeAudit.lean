import FieldBridge
import Lean.Util.CollectAxioms

open Lean in
run_cmd do
  let allowed := #[``propext, ``Classical.choice, ``Quot.sound]
  for name in #[``LeanEinstein.Stage2.FreeDiracSector.action_agrees,
      ``LeanEinstein.Stage2.FreeDiracSector.action_to_dirac,
      ``LeanEinstein.Stage2.FreeDiracSector.rest_mode] do
    let axs ← collectAxioms name
    unless axs.all (fun a => allowed.contains a) do
      throwError "{name} uses additional axioms {axs}"
    logInfo m!"{name}: {axs}"
