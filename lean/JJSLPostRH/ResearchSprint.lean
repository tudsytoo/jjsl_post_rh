import Mathlib

/-!
# Algebra supporting the research sprint

The flat construction uses a binary irreducible polynomial and a real root
argument in the manuscript. The contour and density checks below concern
coordinates and rational exponents.
-/

namespace JJSLPostRH.ResearchSprint

open Polynomial

/-- A perturbation of `Q` whose middle roots are governed by `H`. -/
noncomputable def flatPolynomial (Q H : ℤ[X]) (M : ℤ) : ℤ[X] :=
  Q - X * (C (Q.eval 1) + H.comp (C M * (X - 1)))

theorem flatPolynomial_eval_zero (Q H : ℤ[X]) (M : ℤ) :
    (flatPolynomial Q H M).eval 0 = Q.eval 0 := by
  simp [flatPolynomial]

theorem flatPolynomial_eval_one (Q H : ℤ[X]) (M : ℤ) (hH : H.eval 0 = 1) :
    (flatPolynomial Q H M).eval 1 = -1 := by
  simp [flatPolynomial, hH, Polynomial.eval_comp]

/-- The perturbation preserves the binary reduction under the stated evaluations. -/
theorem flatPolynomial_map_zmod2 (Q H : ℤ[X]) (M : ℤ)
    (hM : (M : ZMod 2) = 0) (hQ : ((Q.eval 1 : ℤ) : ZMod 2) = 1) (hH : H.eval 0 = 1) :
    (flatPolynomial Q H M).map (Int.castRingHom (ZMod 2)) =
      Q.map (Int.castRingHom (ZMod 2)) := by
  have hzero : (Int.castRingHom (ZMod 2)) (Q.eval 1) +
      (Int.castRingHom (ZMod 2)) (H.eval 0) = 0 := by
    change ((Q.eval 1 : ℤ) : ZMod 2) + ((H.eval 0 : ℤ) : ZMod 2) = 0
    rw [hQ, hH]
    decide
  have hmapM : (Int.castRingHom (ZMod 2)) M = 0 := hM
  have hHmap : (H.map (Int.castRingHom (ZMod 2))).eval 0 =
      (Int.castRingHom (ZMod 2)) (H.eval 0) := by
    simp only [Polynomial.eval_map, Polynomial.eval₂_at_zero, Polynomial.coeff_zero_eq_eval_zero]
  simp only [flatPolynomial, Polynomial.map_sub, Polynomial.map_mul, Polynomial.map_X,
    Polynomial.map_add, Polynomial.map_C, Polynomial.map_comp, Polynomial.map_one,
    hmapM, C_0, zero_mul, Polynomial.comp_zero, hHmap, ← C_add, hzero, add_zero, mul_zero,
    sub_zero]

/-- A real resolvent parameter cannot equal the nonreal Casimir value on a zero ray. -/
theorem zero_ray_resolvent_denominator (mu c beta gamma : ℝ)
    (hc : c ≠ 0) (hb : beta < 1) (hg : gamma ≠ 0) :
    (mu : ℂ) - (c : ℂ) * (1 - ((1 - (beta : ℂ)) - (gamma : ℂ) * Complex.I) ^ 2) ≠ 0 := by
  intro hz
  have him := congrArg Complex.im hz
  simp [pow_two, Complex.mul_im] at him
  rcases him with h | h
  · exact hc h
  · apply mul_ne_zero (sub_ne_zero.mpr (ne_of_gt hb)) hg
    linear_combination (1 / 2 : ℝ) * h

/-- Real parts of the six factors on the final shifted background. -/
theorem shifted_contour_abscissae :
    (1 - (-3 / 4 : ℚ) = 7 / 4) ∧ (1 + (-3 / 4 : ℚ) = 1 / 4) ∧
      (1 + (3 / 4 : ℚ) = 7 / 4) ∧ (1 - (3 / 4 : ℚ) = 1 / 4) ∧
      (1 - ((-3 / 4 : ℚ) - 3 / 4) = 5 / 2) ∧
      (1 + ((-3 / 4 : ℚ) - 3 / 4) = -1 / 2) := by
  norm_num

/-- The mixed factor reaches the critical line at shift `1/4`, before the two
single-coordinate factors reach it at shift `1/2`. -/
theorem shifted_contour_mixed_crossing :
    (1 + ((-1 / 4 : ℚ) - 1 / 4) = 1 / 2) ∧
      (1 + (-1 / 4 : ℚ) = 3 / 4) ∧ ((1 / 4 : ℚ) < 1 / 2) := by
  norm_num

/-- Left branch of the proposed fourth-rung normalized exponent. -/
theorem rung4_left_comparison (s : ℝ) (hl : 1 / 2 < s) (hr : s ≤ 7 / 9) :
    10 / (6 - 2 * s) < 3 / (2 - s) ∧ 10 / (6 - 2 * s) < 30 / 13 := by
  constructor
  · apply (div_lt_div_iff₀ (by linarith) (by linarith)).2
    linarith
  · apply (div_lt_div_iff₀ (by linarith) (by norm_num)).2
    linarith

/-- Right branch of the proposed fourth-rung normalized exponent. -/
theorem rung4_right_comparison (s : ℝ) (hl : 7 / 9 ≤ s) (hr : s < 1) :
    2 / (14 * s - 10) < 3 / (2 - s) ∧ 2 / (14 * s - 10) < 30 / 13 := by
  constructor
  · apply (div_lt_div_iff₀ (by linarith) (by linarith)).2
    linarith
  · apply (div_lt_div_iff₀ (by linarith) (by norm_num)).2
    linarith

/-- The two completed xi factors leave a quartic when they cancel the mixed denominator. -/
theorem mixed_gap_polynomial (d : ℂ) :
    (1 - Complex.I * d) * (-Complex.I * d) *
      (1 + Complex.I * d) * (Complex.I * d) = d ^ 2 * (1 + d ^ 2) := by
  calc
    _ = d ^ 2 * (1 - Complex.I ^ 2 * d ^ 2) * (-Complex.I ^ 2) := by ring
    _ = _ := by rw [Complex.I_sq]; ring

/-- Removing the mixed poles leaves the zero at the diagonal gap in place. -/
theorem modified_gap_diagonal_zero :
    (-Complex.I) ^ 2 * (1 + (-Complex.I) ^ 2) = 0 := by
  rw [neg_sq, Complex.I_sq]
  ring

/-- Norm square of the maximal-parabolic generator in the trace metric. -/
theorem sl3_maximal_face_metric :
    ((1 : ℝ) / 3) ^ 2 + (1 / 3 : ℝ) ^ 2 + (-2 / 3 : ℝ) ^ 2 = 2 / 3 := by
  norm_num

/-- Differentiating the density in the wall pairing cancels its drift term. -/
theorem normal_face_wronskian (u u' f f' density drift : ℂ) :
    density * (u * (f' - drift * f) - (u' - drift * u) * f) =
      density * (u * f' - u' * f) := by
  ring

/-- The polynomial multiplier is nonnegative on the imaginary spectral axis. -/
theorem kwan_test_polynomial_axis (t : ℝ) :
    ((t : ℂ) * Complex.I) ^ 2 * (((t : ℂ) * Complex.I) ^ 2 - 1 / 4) ^ 3 =
      ((t ^ 2 * (t ^ 2 + 1 / 4) ^ 3 : ℝ) : ℂ) := by
  push_cast
  rw [mul_pow, Complex.I_sq]
  ring

/-- The cubic power sum and the cube of the sum differ by three times
the product of the three pair sums. -/
theorem cubic_pair_sum_difference (x y z : ℚ) :
    (x + y + z) ^ 3 - (x ^ 3 + y ^ 3 + z ^ 3) =
      3 * ((x + y) * (x + z) * (y + z)) := by
  ring

private def signedMainTerm (f : ℚ → ℚ → ℚ → ℚ) (x y z : ℚ) : ℚ :=
  f x y z / ((x + y) * (x + z) * (y + z))

/-- A sign sum on the ray (1, 2, -3). Opposite sign triples give the
same quotient for the odd homogeneous polynomials below. -/
private def genericRaySum (f : ℚ → ℚ → ℚ → ℚ) : ℚ :=
  2 * (signedMainTerm f 1 2 (-3) + signedMainTerm f 1 2 3 +
    signedMainTerm f 1 (-2) (-3) + signedMainTerm f 1 (-2) 3)

/-- Coefficients of the three symmetric cubic numerators in the
coalescing main terms. -/
theorem kwan_central_sign_sums :
    genericRaySum (fun x y z => (x + y + z) ^ 3) = 16 ∧
      genericRaySum (fun x y z => (x + y + z) * (x ^ 2 + y ^ 2 + z ^ 2)) = 0 ∧
      genericRaySum (fun x y z => x ^ 3 + y ^ 3 + z ^ 3) = -8 := by
  norm_num [genericRaySum, signedMainTerm]

/-- Rational factor in the derivative of log ((x + k) / x). -/
theorem shifted_ratio_jacobian (x k : ℝ) (hx : x ≠ 0) (hshift : x + k ≠ 0) :
    (x + k)⁻¹ - x⁻¹ = -k / (x * (x + k)) := by
  field_simp [hx, hshift]
  ring_nf
  simp

/-- The leading cubic coefficients in the control dual and the centered
smooth profile, before the common factors involving pi are restored. -/
theorem kwan_untwisted_control_coefficients :
    (1 / 4 : ℚ) * (8 / 3) - (1 / 2) * (8 / 3) = -2 / 3 ∧
      (1 / 2 : ℚ) * ((1 / 2) * (8 / 3) - (1 / 4) * (8 / 3)) = 1 / 3 := by
  norm_num

/-- The even Stirling coefficient of the two shifted real gamma factors. -/
theorem symmetric_square_gamma_coefficient (s : ℚ) :
    (let bernoulli (z : ℚ) := z ^ 3 - 3 * z ^ 2 / 2 + z / 2
     (bernoulli ((1 - s) / 2) - bernoulli (s / 2)) / 3) =
      -s * (1 - s) * (1 - 2 * s) / 24 := by
  dsimp
  ring

/-- Rational coefficients of the two trace-formula volumes and their
shortfall from the predicted sixth-moment constant. -/
theorem balanced_sixth_moment_fractions :
    (2651 / 148635648 : ℚ) + 28177 / 1486356480 + 35197 / 1486356480 =
      22471 / 371589120 ∧
    8640 * ((22471 / 371589120 : ℚ) + 61 / 1161216) = 13997 / 14336 ∧
    (1 / 8640 : ℚ) - (22471 / 371589120 + 61 / 1161216) =
      113 / 41287680 := by
  norm_num

/-- Rational volumes for the fourth-moment audit and the negative
zero-Poisson sector of the sixth-moment projection. -/
theorem zero_poisson_moment_fractions :
    (2 : ℚ) * (1 / 24) * 6 = 1 / 2 ∧
      (8640 : ℚ) * (13997 / 123863040 + 1 / 387072) = 14317 / 14336 ∧
      (1 / 8640 : ℚ) - (13997 / 123863040 + 1 / 387072) =
        19 / 123863040 := by
  norm_num

end JJSLPostRH.ResearchSprint
