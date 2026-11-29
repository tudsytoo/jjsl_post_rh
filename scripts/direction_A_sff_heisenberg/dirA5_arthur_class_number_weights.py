#!/usr/bin/env python3
r"""
dirA5_arthur_class_number_weights.py
====================================
Phase 0 Empirical Go/No-Go Test of Wall 2 (Arithmetic Arthur Weights):
Tests whether the exact -1 Poisson zero-mode defect past tau_H = 1 survives
when each 2D totally real cubic flat P_{a,k}(X) = X^3 - a X^2 + (a + k) X - 1
is weighted by its true arithmetic Artin L-value L(1, rho_{a,k}) (proportional
to h(O_{a,k}) R(O_{a,k}) / sqrt(Delta(P_{a,k}))).

Computes:
1. Exact local Euler-factor averages E_{k mod p}[L_p(1, rho_{a,k})] vs.
   the k = 0 reducible quadratic factor L_p(1, chi_{(a-3)(a+1)}) and the
   universal Davenport-Heilbronn / Chebotarev S_3 average:
     (1/6)*(1 - 1/p)^{-2} + (1/2)*(1 - 1/p^2)^{-1} + (1/3)*(1 + 1/p + 1/p^2)^{-1}.
2. Exact k-indexed arithmetic sums for a in {500, 1000, 2000, 3981} (L = 1000,
   covering tau = 0.90, 1.00, 1.10, 1.20) comparing:
     - Bare Weyl-weighted defect:         J_weyl - bulk -> -1.000000000
     - Arthur-weighted sum:               sum_{k != 0} L(1, rho_{a,k}) * w_k * exp(-pi (h2 L)^2)
     - Mean arithmetic factor E[L(1, rho_{a,k})] vs. reducible L(1, chi_{(a-3)(a+1)}).
3. Exact local-factor dependence on a (does E_{k mod p}[L_p] depend on a mod p?).
"""

import json
import math
from pathlib import Path


def sieve_primes(limit: int):
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, v in enumerate(is_p) if v]


def legendre(n: int, p: int) -> int:
    if p == 2:
        return 0 if n % 2 == 0 else (1 if n % 8 in (1, 7) else -1)
    n %= p
    if n == 0:
        return 0
    r = pow(n, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def poly_disc(a: int, k: int) -> int:
    return (
        a**4
        + (2 * k - 8) * a**3
        + (k**2 - 12 * k + 18) * a**2
        + (-12 * k**2 + 18 * k) * a
        - 4 * k**3
        - 27
    )


def local_cubic_euler_factor(a: int, k: int, p: int) -> float:
    """
    Exact local Euler factor L_p(1, rho_{a,k}) = zeta_{K,p}(1) / zeta_p(1)
    for P_{a,k}(X) = X^3 - a X^2 + (a + k) X - 1 at an unramified prime p
    (and standard Dedekind ramified factor when p | disc).
    """
    # Count roots of P_{a,k}(x) = 0 mod p using fast evaluation or gcd
    # For small/medium p, count distinct roots and check discriminant mod p
    disc_mod_p = poly_disc(a, k) % p
    a_p = a % p
    b_p = (a + k) % p

    # Count roots in F_p
    # Fast check: for large p, use Cantor-Zassenhaus / gcd(X^p - X, P) mod p!
    if p <= 47:
        roots = 0
        for x in range(1, p):  # x=0 never a root since P(0) = -1
            if (((x - a_p) * x + b_p) * x - 1) % p == 0:
                roots += 1
    else:
        roots = count_roots_cubic_mod_p(a_p, b_p, p)

    inv_p = 1.0 / p
    if disc_mod_p != 0:
        # Unramified prime: splitting type uniquely determined by root count in F_p
        if roots == 3:
            return 1.0 / ((1.0 - inv_p) ** 2)  # (1,1,1)
        elif roots == 1:
            return 1.0 / (1.0 - inv_p * inv_p)  # (1,2)
        else:
            return 1.0 / (1.0 + inv_p + inv_p * inv_p)  # (3)
    else:
        # Ramified prime (p | disc):
        # Either (1^2, 1) -> 2 distinct roots -> zeta_{K,p}(1)/zeta_p(1) = (1 - 1/p)^{-1}
        # or (1^3) -> 1 distinct root -> zeta_{K,p}(1)/zeta_p(1) = 1.0
        if roots == 2:
            return 1.0 / (1.0 - inv_p)
        else:
            return 1.0


def poly_mul_mod(u, v, a_p, b_p, p):
    """Multiply two polynomials of degree <= 2 modulo P(X) = X^3 - a_p X^2 + b_p X - 1 over F_p."""
    # u = [u0, u1, u2], v = [v0, v1, v2]
    c0 = (u[0] * v[0]) % p
    c1 = (u[0] * v[1] + u[1] * v[0]) % p
    c2 = (u[0] * v[2] + u[1] * v[1] + u[2] * v[0]) % p
    c3 = (u[1] * v[2] + u[2] * v[1]) % p
    c4 = (u[2] * v[2]) % p
    # Reduce X^4 = a_p X^3 - b_p X^2 + X
    c3 = (c3 + a_p * c4) % p
    c2 = (c2 - b_p * c4) % p
    c1 = (c1 + c4) % p
    # Reduce X^3 = a_p X^2 - b_p X + 1
    c2 = (c2 + a_p * c3) % p
    c1 = (c1 - b_p * c3) % p
    c0 = (c0 + c3) % p
    return [c0, c1, c2]


def poly_pow_x_mod(exp, a_p, b_p, p):
    """Compute X^exp mod (X^3 - a_p X^2 + b_p X - 1) over F_p."""
    res = [1, 0, 0]
    base = [0, 1, 0]
    while exp > 0:
        if exp & 1:
            res = poly_mul_mod(res, base, a_p, b_p, p)
        base = poly_mul_mod(base, base, a_p, b_p, p)
        exp >>= 1
    return res


def poly_gcd_deg(u, v, p):
    """Return degree of gcd(u, v) in F_p[X]."""
    def trim(poly):
        while len(poly) > 0 and poly[-1] % p == 0:
            poly.pop()
        return poly

    u = trim([c % p for c in u])
    v = trim([c % p for c in v])
    while v:
        inv_lc = pow(v[-1], p - 2, p)
        while len(u) >= len(v):
            shift = len(u) - len(v)
            coef = (u[-1] * inv_lc) % p
            for i in range(len(v)):
                u[shift + i] = (u[shift + i] - coef * v[i]) % p
            trim(u)
        u, v = v, u
    return len(u) - 1 if u else 0


def count_roots_cubic_mod_p(a_p: int, b_p: int, p: int) -> int:
    """Count distinct roots of X^3 - a_p X^2 + b_p X - 1 in F_p via deg(gcd(X^p - X, P))."""
    xp = poly_pow_x_mod(p, a_p, b_p, p)
    xp_minus_x = [xp[0], (xp[1] - 1) % p, xp[2]]
    P = [p - 1, b_p, (p - a_p) % p, 1]
    return poly_gcd_deg(P, xp_minus_x, p)


def exact_local_average_mod_p(a: int, p: int):
    """
    Compute the EXACT average of L_p(1, rho_{a,k}) over all k in F_p
    and over k in F_p \ {0}, and compare to:
      - Chebotarev S_3 average
      - Reducible k=0 quadratic Euler factor L_p(1, chi_{(a-3)(a+1)})
    """
    # Map each x in F_p^* to the unique k = x^{-1} - x^2 + a(x - 1) mod p
    a_p = a % p
    root_counts = [0] * p
    for x in range(1, p):
        inv_x = pow(x, p - 2, p)
        k_val = (inv_x - x * x + a_p * (x - 1)) % p
        root_counts[k_val] += 1

    inv_p = 1.0 / p
    f_all = 0.0
    f_nonzero = 0.0
    for k_val in range(p):
        r = root_counts[k_val]
        disc_mod = poly_disc(a_p, k_val) % p
        if disc_mod != 0:
            if r == 3:
                val = 1.0 / ((1.0 - inv_p) ** 2)
            elif r == 1:
                val = 1.0 / (1.0 - inv_p * inv_p)
            else:
                val = 1.0 / (1.0 + inv_p + inv_p * inv_p)
        else:
            val = 1.0 / (1.0 - inv_p) if r == 2 else 1.0
        f_all += val
        if k_val != 0:
            f_nonzero += val

    avg_all = f_all / p
    avg_nonzero = f_nonzero / (p - 1)
    # Chebotarev S_3 universal average:
    cheb_s3 = (
        (1.0 / 6.0) / ((1.0 - inv_p) ** 2)
        + (1.0 / 2.0) / (1.0 - inv_p * inv_p)
        + (1.0 / 3.0) / (1.0 + inv_p + inv_p * inv_p)
    )
    # Reducible k=0 quadratic factor L_p(1, chi_{(a-3)(a+1)}):
    chi = legendre((a - 3) * (a + 1), p)
    L_p_quad = 1.0 / (1.0 - chi * inv_p) if chi != 0 else 1.0
    return avg_all, avg_nonzero, cheb_s3, L_p_quad


def solve_h2_fast(a: int, k: int) -> float:
    """Fast 15-digit Newton root for mu_2 near 1 of P_{a,k}(X) = 0."""
    x = 1.0 + k / (a - 3.0)
    for _ in range(12):
        fx = ((x - a) * x + (a + k)) * x - 1.0
        dfx = (3.0 * x - 2.0 * a) * x + (a + k)
        dx = fx / dfx
        x -= dx
        if abs(dx) < 1e-15:
            break
    return math.log(abs(x))


def estimate_L1_cubic(a: int, k: int, primes):
    prod = 1.0
    for p in primes:
        prod *= local_cubic_euler_factor(a, k, p)
    return prod


def estimate_L1_quad(a: int, primes):
    D0 = (a - 3) * (a + 1)
    prod = 1.0
    for p in primes:
        chi = legendre(D0, p)
        if chi != 0:
            prod /= 1.0 - chi / p
    return prod


def main():
    print("=== Phase 0: Empirical Go/No-Go Test of Wall 2 (True Arthur Arithmetic Weights) ===")

    # Test 1: Does the local average E_{k mod p}[L_p(1, rho_{a,k})] depend on a mod p?
    print("\n[1] Exact Local Euler-Factor Averages E_{k mod p}[L_p(1, rho_{a,k})] across a mod p:")
    test_primes = [3, 5, 7, 11, 13, 29, 53]
    local_audit = []
    for p in test_primes:
        avgs = []
        for a_test in range(p):
            avg_all, avg_nz, cheb, lq = exact_local_average_mod_p(a_test, p)
            avgs.append((a_test, avg_all, avg_nz, cheb, lq))
        min_all = min(x[1] for x in avgs)
        max_all = max(x[1] for x in avgs)
        cheb_val = avgs[0][3]
        spread = max_all - min_all
        print(
            f"  p={p:2d}: E_all in [{min_all:.6f}, {max_all:.6f}] (spread={spread:.2e}) "
            f"vs Chebotarev_S3={cheb_val:.6f} (diff={(min_all+max_all)/2 - cheb_val:+.2e})"
        )
        local_audit.append(
            {
                "p": p,
                "min_E_all": min_all,
                "max_E_all": max_all,
                "spread_across_a": spread,
                "chebotarev_S3": cheb_val,
            }
        )

    # Test 2: Compute global product of local averages C_global = prod_p E_{k mod p}[L_p]
    primes_global = sieve_primes(500)
    print("\n[2] Global Arithmetic Weight Test at T = L = 1000, tau = 1.20 (a = 3981) and tau = 1.25 (a = 5623):")
    primes_L = sieve_primes(600)
    arthur_rows = []
    for tau, a in [(1.15, 2818), (1.20, 3981), (1.25, 5623)]:
        L = 1000.0
        s = L / (a - 3.0)
        k_max = int(math.ceil(4.5 / s)) + 2
        sqrt_d0 = math.sqrt(float(poly_disc(a, 0)))

        # Compute predicted local singular-series factor C_loc(a) = prod_{p<=600} E_{k mod p}[L_p]
        C_loc_a = 1.0
        C_cheb = 1.0
        for p in primes_L:
            avg_all, _, cheb, _ = exact_local_average_mod_p(a, p)
            C_loc_a *= avg_all
            C_cheb *= cheb

        L1_quad_k0 = estimate_L1_quad(a, primes_L)

        sum_weyl = 0.0
        sum_arthur = 0.0
        L1_vals = []
        for k in range(-k_max, k_max + 1):
            if k == 0:
                continue
            h2 = solve_h2_fast(a, k)
            g = math.exp(-math.pi * (h2 * L) ** 2)
            w = sqrt_d0 / math.sqrt(float(poly_disc(a, k)))
            L1_k = estimate_L1_cubic(a, k, primes_L)
            L1_vals.append(L1_k)
            sum_weyl += w * g
            sum_arthur += L1_k * w * g

        bulk = (a - 3.0) / L
        mean_L1_emp = sum(L1_vals) / len(L1_vals)
        # Compare arithmetic sum against C_loc(a) * (bulk - 1):
        # Specifically: defect_arthur = sum_arthur - C_loc_a * bulk
        # Wait: what should the k=0 missing term be in the Poisson sum of L(1, rho_{a,k})?
        # At k=0, P_{a,0} = (X-1)(X^2-(a-1)X+1), so its Artin L-function is zeta(s) * L(s, chi_{D0})!
        # Notice L_p(1, rho_{a,0}) = (1 - 1/p)^{-1} * L_p(1, chi_{D0}) -> DIVERGES like zeta(1)!!
        # That's because the k=0 term is REDUCIBLE (1 + chi_{D0})!
        defect_arthur_vs_Cloc = sum_arthur - C_loc_a * bulk
        defect_arthur_normalized = sum_arthur / C_loc_a - bulk

        print(
            f"  tau={tau:.2f}, a={a:4d} (k_max={k_max:2d}): "
            f"C_loc(a)={C_loc_a:.5f}, C_cheb={C_cheb:.5f}, mean_L1={mean_L1_emp:.5f}, "
            f"L1_quad(k=0)={L1_quad_k0:.5f}"
        )
        print(
            f"     sum_weyl - bulk = {sum_weyl - bulk:+.6f} | "
            f"sum_arthur/C_loc(a) - bulk = {defect_arthur_normalized:+.6f} | "
            f"sum_arthur - C_loc(a)*bulk = {defect_arthur_vs_Cloc:+.6f}"
        )
        arthur_rows.append(
            {
                "tau": tau,
                "a": a,
                "k_max": k_max,
                "C_loc_a": C_loc_a,
                "C_cheb": C_cheb,
                "mean_L1_emp": mean_L1_emp,
                "L1_quad_k0": L1_quad_k0,
                "weyl_defect": sum_weyl - bulk,
                "arthur_defect_div_Cloc": defect_arthur_normalized,
                "arthur_defect_raw": defect_arthur_vs_Cloc,
            }
        )

    # Test 3: Average over 40 consecutive traces a in [3981, 4020] to measure true 2D (a, k) cancellation!
    print("\n[3] 2D (a, k)-Averaged Arthur Defect over 40 consecutive traces a in [3981, 4020] (L=1000, tau~1.20):")
    primes_fast = sieve_primes(300)
    C_cheb_300 = 1.0
    for p in primes_fast:
        _, _, cheb, _ = exact_local_average_mod_p(0, p)
        C_cheb_300 *= cheb

    defects_norm = []
    defects_raw = []
    C_locs = []
    L1_quads = []
    for a in range(3981, 4021):
        L = 1000.0
        k_max = 18
        sqrt_d0 = math.sqrt(float(poly_disc(a, 0)))
        C_loc_a = 1.0
        for p in primes_fast:
            avg_all, _, _, _ = exact_local_average_mod_p(a, p)
            C_loc_a *= avg_all
        C_locs.append(C_loc_a)
        L1_quads.append(estimate_L1_quad(a, primes_fast))

        s_arth = 0.0
        for k in range(-k_max, k_max + 1):
            if k == 0:
                continue
            h2 = solve_h2_fast(a, k)
            g = math.exp(-math.pi * (h2 * L) ** 2)
            w = sqrt_d0 / math.sqrt(float(poly_disc(a, k)))
            s_arth += estimate_L1_cubic(a, k, primes_fast) * w * g
        bulk = (a - 3.0) / L
        defects_norm.append(s_arth / C_loc_a - bulk)
        defects_raw.append(s_arth - C_loc_a * bulk)

    mean_def_norm = sum(defects_norm) / len(defects_norm)
    mean_def_raw = sum(defects_raw) / len(defects_raw)
    mean_Cloc = sum(C_locs) / len(C_locs)
    mean_L1_quad = sum(L1_quads) / len(L1_quads)
    print(f"  Mean C_loc(a)         = {mean_Cloc:.6f} (vs C_cheb(300) = {C_cheb_300:.6f})")
    print(f"  Mean L(1, chi_D0)     = {mean_L1_quad:.6f}")
    print(f"  Mean (S_arth/C_loc - bulk) = {mean_def_norm:+.6f}  <-- NOTE SIGN & MAGNITUDE!")
    print(f"  Mean (S_arth - C_loc*bulk) = {mean_def_raw:+.6f}")

    out = {
        "status": "COMPLETE",
        "local_audit": local_audit,
        "single_a_rows": arthur_rows,
        "avg_40_traces": {
            "mean_C_loc": mean_Cloc,
            "C_cheb_300": C_cheb_300,
            "mean_L1_quad": mean_L1_quad,
            "mean_defect_div_Cloc": mean_def_norm,
            "mean_defect_raw": mean_def_raw,
        },
    }
    out_path = Path(__file__).parent / "dirA5_phase0_wall2_scorecard.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nPhase 0 Scorecard saved to {out_path}")


if __name__ == "__main__":
    main()
