# `JJSLPostRH`: Lean 4 Formalization of the JJSL Automorphic Ladders & Post-RH Theorems

This Lean 4 + Mathlib4 (`v4.14.0`) library formalizes the algebraic, root-theoretic, Diophantine, $p$-adic congruence, and structural deductions proved across Papers 5--8 of the JJSL Automorphic Ladders Research Program.

## Design Discipline (`0` `sorry`s, `0` Unjustified `axiom`s)
- **Zero `sorry`s / Zero `admit`s:** Every theorem in `JJSLPostRH/` carries a complete tactic proof (`ring`, `linear_combination`, `nlinarith`, `linarith`, `field_simp`, `norm_num`, `omega`, `Finset.sum_eq_single`, and `Nat` induction).
- **Explicit Hypothesis Structures:** External analytic inputs not yet in Mathlib4 (such as Levent Alpöge's November 2026 proof of $\mathrm{GL}_1$-RH / Dirichlet GRH, or Arthur's analytic Maass--Selberg kernel) are passed cleanly as explicit Lean `structure` parameters rather than global `axiom` declarations.

## Module Map
1. `JJSLPostRH/Paper5HeisenbergAndBlaschke.lean` (**Paper 5 — Directions A & C**):
   - Orthogonal $\mathfrak{sl}_3$ Cartan decomposition (`cartan_vec_orthogonality`), antidiagonal vs.\ diagonal Casimir norms (`cartan_norm_antidiagonal`, `cartan_norm_diagonal`), and orbital phase split $\langle\lambda/i, H\rangle = -h_2 u_+ + \xi_\Delta\Delta$ (`cartan_phase_factorization`);
   - Complex loxodromic identity $|h_2| = \frac{2}{3}\xi_\Delta$ (`complex_loxodromic_drift_high`, `complex_loxodromic_drift_low`);
   - Non-reducibility at $\pm 1$ for all $m \in \mathbb{Z}$ of the sharp Heisenberg cubic family $P_m(X) = X^3 - (m+1)X^2 + (m+2)X - 1$ (`heisenbergCubic_no_unit_root`);
   - Cubic drift coordinate and outer-root gap (`cubic_drift_coordinate`, `cubic_outer_gap_squared`), and the normalized quadratic local mass (`quadratic_local_mass_normalized`).
   - Pairwise gap $\ge 1$ of the four $\mathrm{SO}^+(E_8\oplus U)\backslash\mathbb{H}^9$ critical lines $\{\frac{1}{2}, \frac{7}{2}, \frac{9}{2}, \frac{15}{2}\}$ (`ii91_disjoint_resonance_lines`).
2. `JJSLPostRH/Paper6BorelBergmanAndMoments.lean` (**Paper 6 — All-Rank Borel--Bergman & Moments**):
   - Same-sign chamber denominators and the rational sixth-order shift coefficient.
   - Abstract all-rank $(n!)^2 \to 1$ Maass--Selberg vanishing collapse over any finite Weyl group $W$ (`borel_maass_selberg_collapse`);
   - Symbolic $\mathfrak{sl}_n$ coweight sum (`sln_coweight_sum`), Freudenthal--de Vries strange-formula norm $12\|\rho_{B_n}\|^2 = n(n^2-1)$ (`freudenthal_de_vries_sln`), and exterior-wedge Siegel cusp cancellation $\sum_{j=0}^{n-1} \frac{j}{n} = \frac{n-1}{2}$ (`siegel_cusp_tau_cancellation`);
   - Exact two-regime $\mathrm{GL}_n(\mathbb{Z})$ zero-density crossover $\sigma_{\mathrm{cross}}(n) = \frac{3n+2}{4n+2}$ (`gln_squeeze_crossover_eq`) and evaluation of the normalized slope at the crossover $A_n^* = 2 + \frac{1}{n}$ (`gln_squeeze_peak_slope`).
3. `JJSLPostRH/Paper7PostRHGL2AndDwork.lean` (**Maass scattering and arithmetic identities**):
   - Abelian scattering coordinates (`abelian_scattering_abscissae`), the affine Maass strip (`maass_pole_abscissa`), and the nonzero rescaled Maass limit (`maass_rescaled_pole`).
   - $\mathrm{SL}_3$ Weyl-chamber volume inequality $(2\rho_{B_3}(H))^2 \le 8\|H\|^2$ (`sl3_weyl_volume_cauchy_schwarz`);
   - Non-GRC isobaric $\mathrm{GL}_7$ Landau square non-negativity $(2 + 2(a+b) + (a^2+1+b^2))\log p = (1+a+b)^2\log p \ge 0$ (`isobaric_gl7_landau_nonneg`);
   - General critical-slope Hecke $p$-stabilization eigenvector identity (`critical_slope_hecke_eigen`) and exact $11^{13}$-modular certificate of $11^{11}$-divisibility on Ramanujan's $\Delta_{12}$ (`ramanujan_delta_11adic_cert`).
4. `JJSLPostRH/Paper8SystolesAndLieBarriers.lean` (**Paper 8 — $\mathrm{SL}_4(\mathbb{Z})$ & $\mathrm{SL}_5(\mathbb{Z})$ Systoles, Mahler–Systole Bound & Universal GK Barrier**):
   - Vieta trace/symmetric bounds on $\mathrm{SL}_4(\mathbb{Z})$ characteristic quartics (`sl4_vieta_trace_bound`), exact discriminant $+229$ of $X^4 + X + 1$ (`sl4_systole_quartic_disc`), traceless coweight Cauchy–Schwarz Vieta cutoff on $\mathrm{SL}_n(\mathbb{Z})$ (`sln_traceless_subset_vieta_bound`), unconditional Mahler-measure to $L^2$ systole lower bound $4(\log M)^2 \le n R(P)^2$ (`mahler_l2_systole_lower_bound`), $\mathrm{SL}_5(\mathbb{Z})$ systole quintic irreducibility/discriminant certificate (`sl5_systole_quintic_cert`), and the Universal Gindikin--Karpelevich String-Length Barrier $\operatorname{Re}(z_{\mathrm{pole}}) < 0$ for all string lengths $\ell \ge 1$ (`universal_gk_string_length_barrier`).
   - Type-A denominator shifts and the sum of squared pair coordinates.

5. `JJSLPostRH/PaperAAlternatingBlocks.lean` (**Alternating Rankin–Selberg blocks and rank-six packets**):
   - Adjacent descent and vanishing of the inversion product from the two mixed-factor orientations (`alternating_inversion_product_zero`).
   - Weighted trace-zero exponents for any block list (`block_weighted_trace`) and for paired alternating lists (`alternating_weighted_trace_general`), the last-cusp exponent and its normalization cancellation, and the local geometric-sum tail.

6. `JJSLPostRH/ResearchSprint.lean` checks supporting identities for the sprint supplements.

## Building Locally (Requires `elan` / Lean `v4.14.0`)
```bash
cd lean_jjsl_post_rh
lake exe cache get
lake build
```
