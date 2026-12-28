import Lake
open Lake DSL

package «LeanDiracDerivation» where

@[default_target]
lean_lib LeanDirac

lean_lib LeanDiracAudit

lean_lib FieldBridge

require C19Core from git "https://github.com/gpartin/C19Core.git" @ "c4cc12f3c6b4e99cc7c6a2ce7bc9d0134d7729b7"
