import JJSLPostRH.Paper6BorelBergmanAndMoments

/-!
# Algebra for alternating Rankin–Selberg blocks

The global intertwining, Maass--Selberg and packet-unfolding identities are
the analytic inputs in Paper A. Here we check the permutation argument for
both orientations of the mixed factor, the exponent normalization for any two
block sizes, and the local geometric sum in the Maass example.
-/

open scoped BigOperators

namespace JJSLPostRH.PaperAAlternatingBlocks

/-- A nonidentity permutation of an ordered block list has an adjacent descent. -/
theorem adjacent_descent {n : ℕ} (w : Equiv.Perm (Fin (n + 1)))
    (hw : w ≠ Equiv.refl _) :
    ∃ j : Fin n, w j.succ < w j.castSucc := by
  by_contra! h
  have hm : StrictMono w := Fin.strictMono_iff_lt_succ.mpr fun j =>
    lt_of_le_of_ne (h j) (fun heq =>
      (ne_of_lt (Fin.castSucc_lt_succ j)) (w.injective heq))
  have hid : StrictMono (id : Fin (n + 1) → Fin (n + 1)) := strictMono_id
  have hrange : Set.range (w : Fin (n + 1) → Fin (n + 1)) = Set.range (id : Fin (n + 1) → Fin (n + 1)) :=
    w.surjective.range_eq.trans Set.range_id.symm
  letI : WellFoundedLT (Fin (n + 1)) := ⟨(measure (Fin.val : Fin (n + 1) → ℕ)).wf⟩
  have heq : (w : Fin (n + 1) → Fin (n + 1)) = id :=
    (hm.range_inj hid).mp hrange
  apply hw
  exact Equiv.ext fun i => congrFun heq i

/-- Neighboring positions carry opposite types in the alternating block list. -/
theorem adjacent_block_parities {n : ℕ} (i : Fin n) :
    (i.castSucc.val % 2) ≠ (i.succ.val % 2) := by
  change i.val % 2 ≠ (i.val + 1) % 2
  omega

/-- If each adjacent descent has a vanishing factor, then the block product
vanishes for every nonidentity permutation. -/
theorem product_vanishes_at_descent {n : ℕ} {R : Type*} [CommMonoidWithZero R]
    (w : Equiv.Perm (Fin (n + 1))) (hw : w ≠ Equiv.refl _)
    (factor : Fin (n + 1) → Fin (n + 1) → R)
    (hinv : ∀ j : Fin n, w j.succ < w j.castSucc → factor j.castSucc j.succ = 0) :
    (∏ i : Fin (n + 1), ∏ j : Fin (n + 1), factor i j) = 0 := by
  obtain ⟨i, hi⟩ := adjacent_descent w hw
  apply Finset.prod_eq_zero (Finset.mem_univ i.castSucc)
  exact Finset.prod_eq_zero (Finset.mem_univ i.succ) (hinv i hi)

/-- Both orientations of the mixed factor vanish on adjacent pairs, so a
nonidentity permutation has zero product over its inversions. -/
theorem alternating_inversion_product_zero {n : ℕ} {R : Type*} [CommMonoidWithZero R]
    (w : Equiv.Perm (Fin (n + 1))) (hw : w ≠ Equiv.refl _)
    (factor : Fin (n + 1) → Fin (n + 1) → R)
    (hπσ : ∀ j : Fin n, j.val % 2 = 0 → factor j.castSucc j.succ = 0)
    (hσπ : ∀ j : Fin n, j.val % 2 = 1 → factor j.castSucc j.succ = 0) :
    (∏ i : Fin (n + 1), ∏ j : Fin (n + 1),
      if i < j ∧ w j < w i then factor i j else 1) = 0 := by
  apply product_vanishes_at_descent w hw
  intro j hj
  rw [if_pos ⟨Fin.castSucc_lt_succ j, hj⟩]
  rcases Nat.mod_two_eq_zero_or_one j.val with h | h
  · exact hπσ j h
  · exact hσπ j h

/-- Subtracting the block-size-weighted mean from the indices gives trace zero. -/
theorem block_weighted_trace {n : ℕ} (size : Fin n → ℝ)
    (hsize : (∑ j, size j) ≠ 0) :
    (∑ i, size i * ((∑ j, size j * (j.val : ℝ)) / (∑ j, size j) - (i.val : ℝ))) = 0 := by
  simp only [mul_sub, Finset.sum_sub_distrib]
  rw [← Finset.sum_mul, mul_comm (∑ j, size j), div_mul_cancel₀ _ hsize, sub_self]

/-- Unit-spaced exponents centered at `m + b / (a + b)` have weighted trace
zero on an alternating list of block sizes `a, b`. -/
theorem alternating_weighted_trace_general (m : ℕ) (a b : ℝ) (hab : a + b ≠ 0) :
    (∑ j ∈ Finset.range m,
      (a * ((m : ℝ) + b / (a + b) - 2 * (j : ℝ) - 1) +
        b * ((m : ℝ) + b / (a + b) - 2 * (j : ℝ) - 2))) = 0 := by
  have hcenter : (a + b) * (b / (a + b)) = b := by
    rw [mul_comm, div_mul_cancel₀ _ hab]
  calc
    _ = ∑ j ∈ Finset.range m, (a + b) * ((m : ℝ) - 1 - 2 * (j : ℝ)) := by
      apply Finset.sum_congr rfl
      intro j _
      linear_combination hcenter
    _ = (a + b) * ∑ j ∈ Finset.range m, ((m : ℝ) - 1 - 2 * (j : ℝ)) := by
      rw [Finset.mul_sum]
    _ = 0 := by
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum]
      simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
      have hsum := JJSLPostRH.Paper6.sum_range_id_real m
      have hrefl : (m : ℝ) * ((m : ℝ) - 1) - 2 * (∑ j ∈ Finset.range m, (j : ℝ)) = 0 := by
        nlinarith
      rw [hrefl, mul_zero]

/-- The weighted trace identity for the Maass and trivial block example. -/
theorem alternating_weighted_trace (m : ℕ) :
    (∑ j ∈ Finset.range m,
      (2 * ((m : ℝ) - 2 * (j : ℝ) - 2 / 3) +
        ((m : ℝ) - 2 * (j : ℝ) - 5 / 3))) = 0 := by
  convert alternating_weighted_trace_general m 2 1 (by norm_num) using 1
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- At the last maximal cusp of GL6 the exponent per unit height is
the negative of the last block exponent. -/
theorem gl6_last_cusp_exponent (z : ℂ) :
    (2 * ((4 : ℂ) / 3 * z) + 1 / 3 * z + 2 * (-2 / 3 * z)) / 6
      - 5 / 6 * (-5 / 3 * z) = 5 / 3 * z := by
  ring

/-- Cusp translation is canceled by the alternating-block Gram normalization. -/
theorem gl6_height_cancels (beta height offset : ℝ) :
    (Real.exp ((5 / 3 : ℝ) * beta * height) /
      Real.exp (beta * ((5 / 3 : ℝ) * height + offset))) = Real.exp (-beta * offset) := by
  rw [← Real.exp_sub]
  congr 1
  ring

/-- The finite local factor differs from its geometric limit by a single tail. -/
theorem prime_geometric_tail (x a : ℂ) (m : ℕ) (hx : 1 - x ^ 2 ≠ 0) :
    (1 + a * x) / (1 - x ^ 2) -
        (1 + a * x) * (∑ j ∈ Finset.range m, (x ^ 2) ^ j) =
      (1 + a * x) * (x ^ 2) ^ m / (1 - x ^ 2) := by
  have hsum := geom_sum_mul_neg (x ^ 2) m
  apply (sub_eq_iff_eq_add).mpr
  apply (div_eq_iff hx).mpr
  rw [add_mul, div_mul_cancel₀ _ hx, mul_assoc, hsum]
  ring

end JJSLPostRH.PaperAAlternatingBlocks
