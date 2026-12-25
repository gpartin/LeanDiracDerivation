import Lake
open Lake DSL

package «LeanDiracDerivation» where

@[default_target]
lean_lib LeanDirac

lean_lib LeanDiracAudit

lean_lib FieldBridge

require C19Core from git "https://github.com/gpartin/C19Core.git" @ "64cb9438989a54ba816eacbd1bc32e75e29d9a39"
