import Lake
open Lake DSL

package «jjsl_post_rh» where
  leanOptions := #[
    ⟨`autoImplicit, false⟩
  ]

require mathlib from git
  "https://github.com/leanprover-community/mathlib4.git" @ "v4.14.0"

@[default_target]
lean_lib «JJSLPostRH» where
  roots := #[`JJSLPostRH]
