import Mathlib

/-!
# Paper 6 Formalization: All-Rank (n!)^2 -> 1 Borel-Bergman Collapse, Siegel Cusp Calibration, & GL_n Squeeze
-/

open scoped BigOperators

namespace JJSLPostRH.Paper6

/-- Theorem S1.1 (Abstract All-Rank `(n!)^2 -> 1` Maass-Selberg Collapse):
Over any commutative ring `R` and finite Weyl group `W`, if all non-identity intertwining
scalars `M₁ w` and `M₂ w` (`w ≠ e`) vanish while `M₁ e = 1` and `M₂ e = 1`, then the
`|W|^2`-term Maass-Selberg double sum collapses identically to the single `(e, e)` Bergman kernel. -/
theorem borel_maass_selberg_collapse {W R : Type*} [Fintype W] [DecidableEq W] [CommRing R]
    (e : W) (M₁ M₂ : W → R) (K : W → W → R)
    (hId₁ : M₁ e = 1) (hId₂ : M₂ e = 1)
    (hVan₁ : ∀ w : W, w ≠ e → M₁ w = 0)
    (hVan₂ : ∀ w : W, w ≠ e → M₂ w = 0) :
    (∑ w₁ : W, ∑ w₂ : W, M₁ w₁ * M₂ w₂ * K w₁ w₂) = K e e := by
  rw [Finset.sum_eq_single e]
  · rw [Finset.sum_eq_single e]
    · simp [hId₁, hId₂]
    · intro w₂ _ hw₂
      simp [hVan₂ w₂ hw₂]
    · intro he
      exact absurd (Finset.mem_univ e) he
  · intro w₁ _ hw₁
    apply Finset.sum_eq_zero
    intro w₂ _
    simp [hVan₁ w₁ hw₁]
  · intro he
    exact absurd (Finset.mem_univ e) he

/-- The two real components of a same-sign chamber denominator cannot both vanish.
The sign convention is that the second spectral parameter is conjugated. -/
theorem same_sign_chamber_denominator
    (a b x y r s : ℝ) (ha : a ≠ 0) (hx : 0 < x) (hy : 0 < y)
    (hr : 0 < r) (hs : 0 < s) :
    ¬ (a * x + b * y = 0 ∧ a * r - b * s = 0) := by
  rintro ⟨hreal, himag⟩
  have hnonzero := mul_ne_zero ha
    (ne_of_gt (add_pos (mul_pos hx hs) (mul_pos hy hr)))
  apply hnonzero
  calc
    a * (x * s + y * r) = (a * x + b * y) * s + (a * r - b * s) * y := by ring
    _ = 0 := by rw [hreal, himag]; ring

/-- The degree-six confluent Vandermonde block with entries `1 / (k-j)!`,
for rows `k = 3,4,5` and columns `j = 0,1,2`. -/
theorem balanced_sixth_shift_coefficient :
    (1 / 6 : ℚ) * ((1 / 6) * (1 / 6) - (1 / 2) * (1 / 24)) -
      (1 / 2 : ℚ) * ((1 / 24) * (1 / 6) - (1 / 2) * (1 / 120)) +
      ((1 / 24) * (1 / 24) - (1 / 6) * (1 / 120)) = 1 / 8640 := by
  norm_num

/-- Auxiliary first-power finite sum `2 * ∑_{k=0}^{j-1} k = j * (j - 1)` in `ℝ`. -/
lemma sum_range_id_real (j : ℕ) :
    2 * (∑ k ∈ Finset.range j, (k : ℝ)) = (j : ℝ) * ((j : ℝ) - 1) := by
  induction j with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, mul_add, ih]
    push_cast
    ring

/-- Auxiliary partial sum of squared `sl_n` Weyl coordinates for fixed `n` and arbitrary `j`. -/
lemma sln_weyl_partial_sq (n j : ℕ) :
    12 * (∑ k ∈ Finset.range j, (((n : ℝ) - 1 - 2 * (k : ℝ)) / 2) ^ 2) =
      (j : ℝ) * (3 * ((n : ℝ) - 1) ^ 2 - 6 * ((n : ℝ) - 1) * ((j : ℝ) - 1) +
        2 * ((j : ℝ) - 1) * (2 * (j : ℝ) - 1)) := by
  induction j with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, mul_add, ih]
    push_cast
    ring

/-- Symbolic `sl_n` fundamental coweight evaluation `ϖ_j^∨(ρ_{B_n}) = j(n - j)/2` (Theorem S1.1). -/
theorem sln_coweight_sum (n j : ℕ) :
    (∑ k ∈ Finset.range j, ((n : ℝ) - 1 - 2 * (k : ℝ)) / 2) = (j : ℝ) * ((n : ℝ) - (j : ℝ)) / 2 := by
  induction j with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, ih]
    push_cast
    ring

/-- Symbolic Freudenthal-de Vries Weyl norm `12 * ‖ρ_{B_n}‖^2 = n * (n^2 - 1)` (Theorem D.2). -/
theorem freudenthal_de_vries_sln (n : ℕ) :
    12 * (∑ k ∈ Finset.range n, (((n : ℝ) - 1 - 2 * (k : ℝ)) / 2) ^ 2) =
      (n : ℝ) * ((n : ℝ) ^ 2 - 1) := by
  rw [sln_weyl_partial_sq n n]
  ring

/-- Theorem S6.1/S6.2: Exterior-wedge Siegel cusp sum `∑_{j=0}^{n-1} (j / n) = (n - 1) / 2`. -/
theorem siegel_cusp_tau_cancellation (n : ℕ) (hn : (n : ℝ) ≠ 0) :
    (∑ j ∈ Finset.range n, (j : ℝ) / (n : ℝ)) = ((n : ℝ) - 1) / 2 := by
  rw [← Finset.sum_div]
  have h1 := sum_range_id_real n
  have hsum : (∑ j ∈ Finset.range n, (j : ℝ)) = (n : ℝ) * ((n : ℝ) - 1) / 2 := by linarith
  rw [hsum]
  field_simp [hn]
  ring

/-- Ingham-Hölder and Halász-Hölder zero-density exponents and crossover abscissa (Theorem S2.1-S2.2). -/
noncomputable def B_IH (n sigma : ℝ) : ℝ :=
  2 * (n + 1) * (1 - sigma) / (n + 2 - 2 * sigma)

noncomputable def B_HH (n sigma : ℝ) : ℝ :=
  2 * (1 - sigma) / (2 * (1 - sigma) + n * (4 * sigma - 3))

noncomputable def sigmaCross (n : ℝ) : ℝ :=
  (3 * n + 2) / (4 * n + 2)

/-- At `sigmaCross n`, `B_IH` evaluates identically to `1 / 2`. -/
lemma b_ih_at_sigmaCross (n : ℝ) (hn : 0 < n) :
    B_IH n (sigmaCross n) = 1 / 2 := by
  have hd1 : 4 * n + 2 ≠ 0 := by linarith
  have hd2 : n + 2 - 2 * sigmaCross n ≠ 0 := by
    unfold sigmaCross
    intro h
    have : (n + 2) * (4 * n + 2) - 2 * (3 * n + 2) = 0 := by
      field_simp [hd1] at h
      linarith
    nlinarith
  unfold B_IH
  rw [div_eq_iff hd2]
  unfold sigmaCross
  field_simp [hd1]
  ring

/-- At `sigmaCross n`, `B_HH` evaluates identically to `1 / 2`. -/
lemma b_hh_at_sigmaCross (n : ℝ) (hn : 0 < n) :
    B_HH n (sigmaCross n) = 1 / 2 := by
  have hd1 : 4 * n + 2 ≠ 0 := by linarith
  have hd3 : 2 * (1 - sigmaCross n) + n * (4 * sigmaCross n - 3) ≠ 0 := by
    unfold sigmaCross
    intro h
    field_simp [hd1] at h
    nlinarith
  unfold B_HH
  rw [div_eq_iff hd3]
  unfold sigmaCross
  field_simp [hd1]
  ring

/-- Theorem S2.2a: `B_IH` and `B_HH` intersect identically at `sigmaCross n = (3n + 2)/(4n + 2)`. -/
theorem gln_squeeze_crossover_eq (n : ℝ) (hn : 0 < n) :
    B_IH n (sigmaCross n) = B_HH n (sigmaCross n) := by
  rw [b_ih_at_sigmaCross n hn, b_hh_at_sigmaCross n hn]

/-- Theorem S2.2b: At `sigmaCross n`, the normalized zero-density slope equals `2 + 1/n` identically. -/
theorem gln_squeeze_peak_slope (n : ℝ) (hn : 0 < n) :
    B_IH n (sigmaCross n) / (1 - sigmaCross n) = 2 + 1 / n := by
  rw [b_ih_at_sigmaCross n hn]
  have hn0 : n ≠ 0 := ne_of_gt hn
  have hd1 : 4 * n + 2 ≠ 0 := by linarith
  have h1s : 1 - sigmaCross n ≠ 0 := by
    unfold sigmaCross
    intro h
    field_simp [hd1] at h
    linarith
  rw [div_eq_iff h1s]
  unfold sigmaCross
  field_simp [hn0, hd1]
  ring

end JJSLPostRH.Paper6
