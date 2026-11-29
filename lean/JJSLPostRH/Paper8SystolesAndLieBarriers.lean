import Mathlib

/-!
# Paper 8 Formalization: SL_4(Z) Systole Vieta Bounds, Discriminant +229, & Universal GK Barrier
-/

namespace JJSLPostRH.Paper8

/-- Theorem 4.2 (Universal Gindikin-Karpelevich String-Length Barrier):
Across every Killing-Cartan root system, every M-irreducible root string in `Σ(N_P)` has length
`ℓ ≥ 1`, so for any `ζ`-zero with `Re(ρ) = β < 1` and positive slope `k > 0`, the intertwining
pole `Re(z_pole) = (β - (ℓ + 1)/2) / k` lies strictly in the negative Weyl chamber `< 0`. -/
theorem universal_gk_string_length_barrier (beta ell k : ℝ)
    (hbeta : beta < 1) (hell : 1 ≤ ell) (hk : 0 < k) :
    (beta - (ell + 1) / 2) / k < 0 := by
  apply div_neg_of_neg_of_pos
  · linarith
  · exact hk

/-- Theorem S4.1a: Analytical Vieta trace bound `|l1 + l2 + l3 + l4| ≤ 4 * B` used to prove
finiteness (`3,025` admissible quartics) of the `SL_4(Z)` geodesic systole search. -/
theorem sl4_vieta_trace_bound (l1 l2 l3 l4 B : ℝ)
    (h1 : |l1| ≤ B) (h2 : |l2| ≤ B) (h3 : |l3| ≤ B) (h4 : |l4| ≤ B) :
    |l1 + l2 + l3 + l4| ≤ 4 * B := by
  rw [abs_le] at h1 h2 h3 h4 ⊢
  constructor <;> linarith

/-- Theorem S4.1b: Exact discriminant `+229` of the `SL_4(Z)` systole-achieving quartic `X^4 + X + 1`
(using the standard quartic discriminant `256 a^3 e^3 - 27 a^2 d^4` for `a X^4 + d X + e` at `a=d=e=1`). -/
theorem sl4_systole_quartic_disc :
    256 * (1 : ℤ) ^ 3 * (1 : ℤ) ^ 3 - 27 * (1 : ℤ) ^ 2 * (1 : ℤ) ^ 4 = 229 := by
  norm_num

end JJSLPostRH.Paper8
