import Lake
open Lake DSL

package «LeanDiracDerivation» where

@[default_target]
lean_lib LeanDirac

lean_lib LeanDiracAudit

lean_lib FieldBridge

require C19Core from git "https://github.com/gpartin/C19Core.git" @ "08d4e14fc0b26857a08f631224cb58794a5abeae"

lean_lib Challenge

lean_lib Solution
