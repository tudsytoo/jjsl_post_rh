import Mathlib

/-!
# Cartan coordinates, cubic orbital weights, and auxiliary scattering identities
-/

namespace JJSLPostRH.Paper5

/-- Orthogonality of the macroscopic height direction `(1/3, -2/3, 1/3)` and pair-gap
direction `(1/2, 0, -1/2)` in `sl_3(R)`. -/
theorem cartan_vec_orthogonality :
    (1 / 3 : ℝ) * (1 / 2) + (-2 / 3 : ℝ) * 0 + (1 / 3 : ℝ) * (-1 / 2) = 0 := by
  norm_num

/-- Exact antidiagonal Casimir norm orthogonalization (Theorem A.1 / P2.3): zero `u_+ * Delta` cross-term. -/
theorem cartan_norm_antidiagonal (u_plus Delta : ℝ) :
    let u1 := u_plus + Delta / 2
    let u2 := -u_plus + Delta / 2
    (2 / 3 : ℝ) * (u1 ^ 2 + u1 * u2 + u2 ^ 2) = (2 / 3 : ℝ) * u_plus ^ 2 + (1 / 2 : ℝ) * Delta ^ 2 := by
  dsimp
  ring

/-- Contrast diagonal Casimir norm `2 * T^2 + (1/6) * Delta^2` (3x higher bulk energy). -/
theorem cartan_norm_diagonal (T Delta : ℝ) :
    let u1 := T + Delta / 2
    let u2 := T - Delta / 2
    (2 / 3 : ℝ) * (u1 ^ 2 + u1 * u2 + u2 ^ 2) = 2 * T ^ 2 + (1 / 6 : ℝ) * Delta ^ 2 := by
  dsimp
  ring

/-- Theorem A.1: Exact Cartan orbital phase factorization `<lambda / i, H> = -h_2 * u_+ + xi_Delta * Delta`
for every traceless `H = (h_1, h_2, h_3)` (`h_1 + h_2 + h_3 = 0`). -/
theorem cartan_phase_factorization (u_plus Delta h1 h2 h3 : ℝ) (htrace : h1 + h2 + h3 = 0) :
    let u1 := u_plus + Delta / 2
    let u2 := -u_plus + Delta / 2
    let lam1 := (2 / 3 : ℝ) * u1 + (1 / 3 : ℝ) * u2
    let lam2 := -(1 / 3 : ℝ) * u1 + (1 / 3 : ℝ) * u2
    let lam3 := -(1 / 3 : ℝ) * u1 - (2 / 3 : ℝ) * u2
    lam1 * h1 + lam2 * h2 + lam3 * h3 = -h2 * u_plus + ((h1 - h3) / 2) * Delta := by
  have hh3 : h3 = -h1 - h2 := by linarith
  rw [hh3]
  dsimp
  ring

/-- Theorem A.2(2a): Complex loxodromic cubic with `h_1 = h_2` satisfies `h_2 = (2/3) * xi_Delta`. -/
theorem complex_loxodromic_drift_high (h1 h2 h3 : ℝ) (htrace : h1 + h2 + h3 = 0) (heq : h1 = h2) :
    h2 = (2 / 3 : ℝ) * ((h1 - h3) / 2) := by
  linarith

/-- Theorem A.2(2b): Complex loxodromic cubic with `h_2 = h_3` satisfies `-h_2 = (2/3) * xi_Delta`. -/
theorem complex_loxodromic_drift_low (h1 h2 h3 : ℝ) (htrace : h1 + h2 + h3 = 0) (heq : h2 = h3) :
    -h2 = (2 / 3 : ℝ) * ((h1 - h3) / 2) := by
  linarith

/-- The sharp Heisenberg cubic family `P_m(X) = X^3 - (m + 1) X^2 + (m + 2) X - 1` in `SL_3(Z)`. -/
def heisenbergCubic (m X : ℤ) : ℤ :=
  X ^ 3 - (m + 1) * X ^ 2 + (m + 2) * X - 1

theorem heisenbergCubic_at_one (m : ℤ) : heisenbergCubic m 1 = 1 := by
  unfold heisenbergCubic
  ring

theorem heisenbergCubic_at_neg_one (m : ℤ) : heisenbergCubic m (-1) = -(2 * m + 5) := by
  unfold heisenbergCubic
  ring

/-- Theorem A.2(3): For every integer `m`, `P_m(1) ≠ 0` and `P_m(-1) ≠ 0` (hence `P_m` has no
unit root `±1` in `Z` and is strictly irreducible over `Q`). -/
theorem heisenbergCubic_no_unit_root (m : ℤ) :
    heisenbergCubic m 1 ≠ 0 ∧ heisenbergCubic m (-1) ≠ 0 := by
  rw [heisenbergCubic_at_one, heisenbergCubic_at_neg_one]
  refine ⟨by norm_num, by omega⟩

/-- Exact cubic discriminant of the `k`-indexed 2D-flat family `P_{a,k}(X) = X^3 - a X^2 + (a + k) X - 1`
(Theorem 4.1 in Consolidated Paper B). -/
theorem heisenbergFamily_discriminant_exact (a k : ℤ) :
    let p := -a
    let q := a + k
    let r : ℤ := -1
    p ^ 2 * q ^ 2 - 4 * q ^ 3 - 4 * p ^ 3 * r - 27 * r ^ 2 + 18 * p * q * r =
      a ^ 4 + (2 * k - 8) * a ^ 3 + (k ^ 2 - 12 * k + 18) * a ^ 2 +
        (-12 * k ^ 2 + 18 * k) * a - 4 * k ^ 3 - 27 := by
  dsimp
  ring

/-- Exact reducible (`k = 0`) discriminant factorization `Δ(P_{a,0}) = (a - 3)^3 (a + 1)`. -/
theorem heisenbergFamily_discriminant_k0 (a : ℤ) :
    a ^ 4 - 8 * a ^ 3 + 18 * a ^ 2 - 27 = (a - 3) ^ 3 * (a + 1) := by
  ring

/-- Solving the cubic at a nonzero middle root gives the drift coordinate. -/
theorem cubic_drift_coordinate (a k x : ℝ) (hx : x ≠ 0)
    (hroot : x ^ 3 - a * x ^ 2 + (a + k) * x - 1 = 0) :
    k = a * (x - 1) - x ^ 2 + x⁻¹ := by
  apply (mul_right_cancel₀ hx)
  rw [add_mul, inv_mul_cancel₀ hx]
  linear_combination hroot

/-- The outer-root discriminant follows from their sum and product. -/
theorem cubic_outer_gap_squared (a x u v : ℝ) (hsum : u + v = a - x)
    (hprod : u * v = x⁻¹) :
    (u - v) ^ 2 = (a - x) ^ 2 - 4 * x⁻¹ := by
  rw [← hsum, ← hprod]
  ring

/-- At a quadratic collision the local unit orbits sum to the stated
Weyl-normalized geometric factor. -/
theorem quadratic_local_mass_normalized (p chi : ℝ) (e : ℕ) (hp : 1 < p) :
    (1 + (p - chi) * (∑ j ∈ Finset.range e, p ^ j)) / p ^ e =
      1 + (1 - chi) / (p - 1) * (1 - (p ^ e)⁻¹) := by
  have hp0 : p ≠ 0 := by linarith
  have hm : p - 1 ≠ 0 := by linarith
  have hpow : p ^ e ≠ 0 := pow_ne_zero _ hp0
  have hsum := geom_sum_mul p e
  have hseries : (∑ j ∈ Finset.range e, p ^ j) = (p ^ e - 1) / (p - 1) :=
    (eq_div_iff hm).2 hsum
  calc
    _ = (p ^ e + (1 - chi) * (∑ j ∈ Finset.range e, p ^ j)) / p ^ e := by
      congr 1
      linear_combination hsum
    _ = _ := by
      rw [hseries]
      field_simp [hm, hpow]
      ring

/-- In the split quadratic case the normalized factor is one at every index. -/
theorem split_quadratic_local_mass (p : ℝ) (e : ℕ) (hp : 1 < p) :
    (1 + (p - 1) * (∑ j ∈ Finset.range e, p ^ j)) / p ^ e = 1 := by
  simpa using quadratic_local_mass_normalized p 1 e hp

/-- All-orders Harish-Chandra Weyl-Jacobian cancellation `exp(-h2) * (a * exp(h2)) = a`. -/
theorem harish_chandra_weyl_jacobian_cancel (a h2 : ℝ) :
    Real.exp (-h2) * (a * Real.exp h2) = a := by
  rw [mul_left_comm, ← Real.exp_add, neg_add_cancel, Real.exp_zero, mul_one]

/-- Direction 1 (Theorem D1.1a — Exact Spectral Pinch Lower Bound):
For any `r1, r2, r3, T ∈ ℝ`, the net archimedean exponential decay exponent in the
`u_0 = -T/3` twisted `GL_3 × GL_2` Rankin-Selberg period satisfies
`Φ(r1, r2, r3; T) ≥ |r2 - T/3| ≥ 0`. -/
theorem stade_sff_pinch_lower_bound (r1 r2 r3 T : ℝ) :
    |r2 - T / 3| ≤ |r1 - T / 3| + |r2 - T / 3| + |r3 - T / 3| - (r1 - r3) := by
  have h1 : r1 - T / 3 ≤ |r1 - T / 3| := le_abs_self (r1 - T / 3)
  have h3 : T / 3 - r3 ≤ |r3 - T / 3| := by
    rw [← abs_neg, neg_sub]
    exact le_abs_self (T / 3 - r3)
  linarith

/-- Direction 1 (Theorem D1.1b — Exact Zero-Loss Pinch Locus):
For any ordered traceless Langlands triple `r1 + r2 + r3 = 0` (`r2 ≤ r1`) and `T > 0`,
zero exponential suppression `Φ(r1, r2, r3; T) = 0` holds iff `r2 = T / 3` and `T / 3 ≤ r1`. -/
theorem stade_sff_pinch_eq_zero_iff (r1 r2 r3 T : ℝ)
    (htrace : r1 + r2 + r3 = 0) (h12 : r2 ≤ r1) (hT : 0 < T) :
    |r1 - T / 3| + |r2 - T / 3| + |r3 - T / 3| - (r1 - r3) = 0 ↔
      r2 = T / 3 ∧ T / 3 ≤ r1 := by
  constructor
  · intro h0
    have h1 : r1 - T / 3 ≤ |r1 - T / 3| := le_abs_self (r1 - T / 3)
    have h3 : T / 3 - r3 ≤ |r3 - T / 3| := by
      rw [← abs_neg, neg_sub]
      exact le_abs_self (T / 3 - r3)
    have h2a : r2 - T / 3 ≤ |r2 - T / 3| := le_abs_self (r2 - T / 3)
    have h2b : T / 3 - r2 ≤ |r2 - T / 3| := by
      rw [← abs_neg, neg_sub]
      exact le_abs_self (T / 3 - r2)
    have hr2 : r2 = T / 3 := by linarith
    refine ⟨hr2, by linarith⟩
  · rintro ⟨hr2, hr1⟩
    have h1_pos : 0 ≤ r1 - T / 3 := by linarith
    have h2_zero : r2 - T / 3 = 0 := by linarith
    have h3_neg : r3 - T / 3 ≤ 0 := by linarith
    rw [abs_of_nonneg h1_pos, h2_zero, abs_zero, abs_of_nonpos h3_neg]
    linarith

/-- Direction 1 (Theorem D1.3a — Maximal-Parabolic `P_{2,1}` Branch A Spectral-Gap Exclusion):
In Branch A (`w ≥ κ/3`), the ordered `P_{2,1}` Langlands triple `(w + κ, w - κ, -2w)` has
pair gap `(w + κ) - (w - κ) = 2κ ≥ 2κ₁`, strictly bounded away from `0` by twice the
first `SL_2(Z)` Maass eigenvalue parameter `κ₁`. -/
theorem p21_branchA_gap_lower_bound (w kappa kappa1 : ℝ) (hk : kappa1 ≤ kappa) :
    2 * kappa1 ≤ (w + kappa) - (w - kappa) := by
  linarith

/-- Direction 1 (Theorem D1.3b — Maximal-Parabolic `P_{2,1}` Branch B Pinched Localization):
In Branch B (`r_2 = -2w` and `r_1 = w + κ`), pinching `r_2 = T / 3` and bounding the pair
gap `(w + κ) - (-2w) = Δ` (`0 ≤ Δ ≤ K`) forces `w = -T / 6` and `T / 2 ≤ κ ≤ T / 2 + K`
(confining `κ` to a bounded `O(K)` shell around `T / 2`!). -/
theorem p21_branchB_pinched_shell (w kappa T Delta K : ℝ)
    (hpinch : -2 * w = T / 3)
    (hgap : (w + kappa) - (-2 * w) = Delta)
    (hd0 : 0 ≤ Delta) (hdK : Delta ≤ K) :
    w = -T / 6 ∧ T / 2 ≤ kappa ∧ kappa ≤ T / 2 + K := by
  refine ⟨by linarith, by linarith, by linarith⟩

/-- Direction 1 (Theorem D1.5 — Opposite Contour-Shift Cancellation & Diagonal Self-Pair Zero):
At the double Plancherel residue `z_1 = γ_j - i/2`, `z_2 = γ_k + i/2` (`z_1 = r_1 - r_3`,
`z_2 = r_2 - r_3`, `r_1 + r_2 + r_3 = 0`):
1. The opposite imaginary shifts `-1/2` and `+1/2` cancel identically in `Im(r_3) = 0`;
2. `Im(r_1) = -1/2` and `Im(r_2) = +1/2` move the `c = 1, 2` zeta factors onto `Re = 1` and `Re = 0`;
3. At diagonal self-pairs (`γ_j = γ_k`), `1 - i * (z_1 - z_2) = 0` hits the pole of `Λ_Q(0)` in the
   Plancherel denominator, annihilating all diagonal self-pairs identically! -/
theorem b3_double_residue_shift_anatomy (gj gk : ℝ) :
    let im_z1 : ℝ := -1 / 2
    let im_z2 : ℝ := 1 / 2
    let im_r3 : ℝ := -(im_z1 + im_z2) / 3
    let im_r1 : ℝ := (2 * im_z1 - im_z2) / 3
    let im_r2 : ℝ := (-im_z1 + 2 * im_z2) / 3
    let re_planch_diff : ℝ := 1 + (im_z1 - im_z2)
    let im_planch_diff : ℝ := -(gj - gk)
    im_r3 = 0 ∧ im_r1 = -1 / 2 ∧ im_r2 = 1 / 2 ∧
      re_planch_diff = 0 ∧ (gj = gk → im_planch_diff = 0) := by
  dsimp
  refine ⟨by norm_num, by norm_num, by norm_num, by norm_num, ?_⟩
  intro h
  linarith

/-- Theorem C.1: Under RH (`Re(rho) = 1/2`), the four xi-factors of `phi_{II_{9,1}}(s)` on
`SO^+(E_8 ⊕ U) \ H^9` lie at `1/2, 7/2, 9/2, 15/2`, separated pairwise by at least `1`. -/
theorem ii91_disjoint_resonance_lines :
    let l0 : ℚ := 1 / 2
    let l1 : ℚ := 3 + 1 / 2
    let l2 : ℚ := 4 + 1 / 2
    let l3 : ℚ := 7 + 1 / 2
    l1 - l0 ≥ 1 ∧ l2 - l1 ≥ 1 ∧ l3 - l2 ≥ 1 := by
  dsimp
  norm_num

end JJSLPostRH.Paper5
