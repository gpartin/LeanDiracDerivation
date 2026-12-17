import Lake
open Lake DSL

package «LeanDiracDerivation» where

@[default_target]
lean_lib LeanDirac

lean_lib LeanDiracAudit

lean_lib FieldBridge

require C19Core from git "https://github.com/gpartin/C19Core.git" @ "256162ba4119650411258c4776638458ad21a481"
