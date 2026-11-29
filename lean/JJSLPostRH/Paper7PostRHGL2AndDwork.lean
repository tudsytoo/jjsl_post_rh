import Mathlib

/-!
# Paper 7 Formalization: Maass scattering deductions, GL_7 Landau square, and the Delta congruence
-/

namespace JJSLPostRH.Paper7

open Filter Topology

/-- An assumed critical-line condition for a set of abelian zeros.
This records the input to the two real-coordinate calculations. -/
theorem abelian_scattering_abscissae (zeros : Set ℂ)
    (onLine : ∀ ρ ∈ zeros, ρ.re = 1 / 2) (ρ : ℂ) (hρ : ρ ∈ zeros) :
    (2 / 3 : ℝ) * ρ.re = 1 / 3 ∧ (1 + 2 * ρ.re) / 3 = 2 / 3 := by
  rw [onLine ρ hρ]
  norm_num

/-- The affine coordinate transports the open right half of the critical strip. -/
theorem maass_pole_abscissa (beta : ℝ) :
    ((2 / 3 : ℝ) < (1 + 2 * beta) / 3 ∧ (1 + 2 * beta) / 3 < 1) ↔
      (1 / 2 : ℝ) < beta ∧ beta < 1 := by
  constructor <;> rintro ⟨hleft, hright⟩ <;> constructor <;> linarith

/-- Given a local denominator factorization and continuity of its unit factor, the
rescaled scattering block has a nonzero limit if its heat multiplier and numerator
are nonzero. The functional equation and global constant term supply these inputs
in Paper A. -/
theorem maass_rescaled_pole
    (ρ : ℂ) (order : ℕ) (heat numerator denominator unit : ℂ → ℂ)
    (hheat : ContinuousAt heat ρ) (hnum : ContinuousAt numerator ρ)
    (hunit : ContinuousAt unit ρ)
    (hheat₀ : heat ρ ≠ 0) (hnum₀ : numerator ρ ≠ 0) (hunit₀ : unit ρ ≠ 0)
    (hfactor : ∀ᶠ z in 𝓝[≠] ρ, denominator z = (z - ρ) ^ order * unit z) :
    Tendsto (fun z => (z - ρ) ^ order * (heat z * numerator z / denominator z))
      (𝓝[≠] ρ) (𝓝 (heat ρ * numerator ρ / unit ρ)) ∧
      heat ρ * numerator ρ / unit ρ ≠ 0 := by
  refine ⟨?_, div_ne_zero (mul_ne_zero hheat₀ hnum₀) hunit₀⟩
  have hlimit : Tendsto (fun z => heat z * numerator z / unit z)
      (𝓝[≠] ρ) (𝓝 (heat ρ * numerator ρ / unit ρ)) :=
    ((hheat.mul hnum).div hunit hunit₀).continuousWithinAt
  apply hlimit.congr'
  filter_upwards [self_mem_nhdsWithin, hfactor] with z hz hden
  have hzρ : z ≠ ρ := hz
  have hpow : (z - ρ) ^ order ≠ 0 := pow_ne_zero _ (sub_ne_zero.mpr hzρ)
  change heat z * numerator z / unit z =
    (z - ρ) ^ order * (heat z * numerator z / denominator z)
  rw [hden, div_mul_eq_div_div_swap, mul_div_cancel₀ _ hpow]

/-- A nonzero limit after multiplication by a positive power of `z - ρ`
rules out a continuous extension at `ρ`. -/
theorem maass_pole_obstructs_continuity
    (ρ leading : ℂ) (order : ℕ) (block : ℂ → ℂ) (horder : 0 < order)
    (hlimit : Tendsto (fun z => (z - ρ) ^ order * block z) (𝓝[≠] ρ) (𝓝 leading))
    (hleading : leading ≠ 0) :
    ¬ ContinuousAt block ρ := by
  intro hblock
  have hpower : ContinuousAt (fun z : ℂ => (z - ρ) ^ order) ρ :=
    (continuousAt_id.sub continuousAt_const).pow order
  have hzero : Tendsto (fun z => (z - ρ) ^ order * block z) (𝓝[≠] ρ) (𝓝 0) := by
    have hcont : Tendsto (fun z => (z - ρ) ^ order * block z)
        (𝓝[≠] ρ) (𝓝 ((ρ - ρ) ^ order * block ρ)) :=
      (hpower.mul hblock).continuousWithinAt
    simpa only [sub_self, zero_pow (ne_of_gt horder), zero_mul] using hcont
  exact hleading (tendsto_nhds_unique hlimit hzero)

/-- The unramified Satake square allows complex reciprocal roots, provided
their sum is real. -/
theorem complex_satake_power_sum_square
    (a b : ℂ) (hab : a * b = 1) (hreal : (a + b).im = 0) :
    (2 + 2 * (a + b) + (a^2 + 1 + b^2)).re = (1 + (a + b).re)^2 := by
  have hsquare :
      2 + 2 * (a + b) + (a^2 + 1 + b^2) = (1 + a + b)^2 := by
    calc
      _ = (1 + a + b)^2 + 2 * (1 - a * b) := by ring
      _ = _ := by rw [hab]; ring
  have hsum : (1 + a + b : ℂ) = 1 + (a + b) := add_assoc _ _ _
  rw [hsquare, hsum, pow_two, Complex.mul_re]
  simp [Complex.add_re, Complex.add_im, hreal, pow_two]

/-- Theorem P1.2 (Gate 1 Weyl-Chamber Volume Bound on `SL_3`):
For `h_1 + h_2 + h_3 = 0`, `8*(h_1^2 + h_2^2 + h_3^2) - (2*(h_1 - h_3))^2 = 12 * h_2^2 ≥ 0`. -/
theorem sl3_weyl_volume_cauchy_schwarz (h1 h2 h3 : ℝ) (htrace : h1 + h2 + h3 = 0) :
    8 * (h1 ^ 2 + h2 ^ 2 + h3 ^ 2) - (2 * (h1 - h3)) ^ 2 = 12 * h2 ^ 2 ∧
    (2 * (h1 - h3)) ^ 2 ≤ 8 * (h1 ^ 2 + h2 ^ 2 + h3 ^ 2) := by
  have hh3 : h3 = -h1 - h2 := by linarith
  subst hh3
  refine ⟨by ring, ?_⟩
  nlinarith [sq_nonneg h2]

/-- Theorem P3.3 (Non-GRC Isobaric `GL_7` Landau-Positivity Square Identity):
For any self-contragredient `GL_2` Satake power sums with `a * b = 1` (`a = α_p^r, b = β_p^r`),
`[2 + 2*(a + b) + (a^2 + 1 + b^2)] * logp = (1 + a + b)^2 * logp ≥ 0` without assuming GRC! -/
theorem isobaric_gl7_landau_nonneg (a b logp : ℝ) (hab : a * b = 1) (hlogp : 0 ≤ logp) :
    (2 + 2 * (a + b) + (a ^ 2 + 1 + b ^ 2)) * logp = (1 + a + b) ^ 2 * logp ∧
    0 ≤ (2 + 2 * (a + b) + (a ^ 2 + 1 + b ^ 2)) * logp := by
  have heq : (2 + 2 * (a + b) + (a ^ 2 + 1 + b ^ 2)) * logp = (1 + a + b) ^ 2 * logp := by
    calc (2 + 2 * (a + b) + (a ^ 2 + 1 + b ^ 2)) * logp
      _ = ((1 + a + b) ^ 2 + 2 * (1 - a * b)) * logp := by ring
      _ = (1 + a + b) ^ 2 * logp := by rw [hab]; ring
  refine ⟨heq, ?_⟩
  rw [heq]
  exact mul_nonneg (sq_nonneg (1 + a + b)) hlogp

/-- Theorem B.2a (General Algebraic Critical-Slope `p`-Stabilization Hecke Eigenform Law):
Over any commutative ring `R`, if `u_p + v_p = tau_p`, `u_p * v_p = p_pow`, and Hecke
multiplicativity gives `tau_pm = tau_p * tau_m - p_pow * tau_m_div_p`, then the `p`-stabilized
Fourier coefficient `a_m(f_β) = tau_m - u_p * tau_m_div_p` satisfies `a_{pm}(f_β) = v_p * a_m(f_β)`. -/
theorem critical_slope_hecke_eigen {R : Type*} [CommRing R]
    (tau_p p_pow u_p v_p tau_m tau_pm tau_m_div_p : R)
    (hsum : u_p + v_p = tau_p)
    (hprod : u_p * v_p = p_pow)
    (hhecke : tau_pm = tau_p * tau_m - p_pow * tau_m_div_p) :
    tau_pm - u_p * tau_m = v_p * (tau_m - u_p * tau_m_div_p) := by
  rw [hhecke, ← hsum, ← hprod]
  ring

/-- Theorem B.2b (Concrete `mod 11^13` Certificate on Ramanujan's `Δ ∈ S_12(SL_2(Z))`):
Verifies that `u_11 = 9129973994164` is Dwork's `11`-adic unit root of `X^2 - 534612 X + 11^11 ≡ 0 (mod 11^13)`,
`11 ∤ u_11`, and the complementary critical-slope root `v_11` is divisible by `11^11 = 285311670611`. -/
theorem ramanujan_delta_11adic_cert :
    let u11 : ℤ := 9129973994164
    let tau11 : ℤ := 534612
    let mod13 : ℤ := 11 ^ 13
    let v11 : ℤ := mod13 + tau11 - u11
    (u11 ^ 2 - tau11 * u11 + 11 ^ 11) % mod13 = 0 ∧
    ¬ ((11 : ℤ) ∣ u11) ∧
    ((11 : ℤ) ^ 11 ∣ v11) := by
  dsimp
  norm_num

end JJSLPostRH.Paper7
