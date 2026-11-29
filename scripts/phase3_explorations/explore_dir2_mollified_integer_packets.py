#!/usr/bin/env python3
r"""
explore_dir2_mollified_integer_packets.py
=========================================
Exploratory Probe for Direction 2: Smooth Carrier-Modulated & Möbius-Mollified
Integer Packets in Track 1A (SL_3(Z) Borel-Bergman Projection).

Tests three integer-supported packets on m in (M, 2M] (avoiding prime-only support!):
  Packet A (Unmodulated Smooth Integer Packet):
    b_m = W(m / M) / sqrt(M),  W(x) = sin(pi*(x - 1))^2 on [1, 2].
    Expected: super-polynomially small on Riemann zeros gamma_r ~ T because
    the s=1 pole of zeta(s - w_r)*zeta(s)*zeta(s + w_r) vanishes at zeta(1 - w_r) = 0!
  Packet B (Carrier-Modulated Smooth Integer Packet -- NO PRIMES, NO MÖBIUS!):
    b_m = m^{-i*T_mid} * W(m / M) / sqrt(M)  on ALL integers m in (M, 2M]!
    - 100% smooth in m -> all 4 Friedberg Bruhat-Kloosterman cells in ||P_3||_{L^2}^2
      obey exact 2D Poisson / Voronoi summation!
    - Shifts Mellin contour to s ~ 1 + i*T_mid, hitting the pole s = 1 + w_r = 3/2 + i*gamma_r
      for Riemann zeros gamma_r near T_mid!
    CRITICAL TEST: Does Packet B probe PAIR CORRELATION (gamma_r - gamma_s), OR does
    its Mellin residue only see SINGLE-ZERO values zeta(2 + 2i*gamma_r) without primes?!
  Packet C (Möbius / Levinson-Conrey Mollified Integer Packet):
    b_m = mu(m) * W(m / M) / sqrt(M)  on squarefree integers m in (M, 2M].
    Tests the exact Borel-Bergman Cauchy-Schwarz lower bound on simple zeros / SFF!
"""

import json
import math
from pathlib import Path
import mpmath as mp

mp.mp.dps = 25


def mobius_sieve(limit: int):
    mu = [1] * (limit + 1)
    is_p = [True] * (limit + 1)
    for p in range(2, limit + 1):
        if is_p[p]:
            for multiple in range(p, limit + 1, p):
                is_p[multiple] = False
                mu[multiple] *= -1
            p2 = p * p
            for multiple in range(p2, limit + 1, p2):
                mu[multiple] = 0
    mu[0] = 0
    return mu


def build_divisor_sums_sl3(limit: int, w: mp.mpc):
    """Fast sieve computation of lambda_{B_3}((m,1,1); w*rho_{B_3}) = sum_{d1*d2*d3=m} (d3/d1)^w for 1..limit."""
    # Recall (1 * m^w * m^{-w}) Dirichlet convolution:
    # First convolve f1(d) = d^w and f2(d) = 1 -> g(n) = sum_{d|n} d^w
    f_pos = [mp.mpc(0)] + [mp.power(m, w) for m in range(1, limit + 1)]
    f_neg = [mp.mpc(0)] + [mp.mpc(1) / f_pos[m] for m in range(1, limit + 1)]
    g = [mp.mpc(0)] * (limit + 1)
    for d in range(1, limit + 1):
        fd = f_pos[d]
        for mult in range(d, limit + 1, d):
            g[mult] += fd
    lam = [mp.mpc(0)] * (limit + 1)
    for d in range(1, limit + 1):
        fn = f_neg[d]
        q_max = limit // d
        for q in range(1, q_max + 1):
            lam[d * q] += fn * g[q]
    return lam


def main():
    print("=== Probe 2 (Direction 2): Smooth, Carrier-Modulated & Möbius Integer Packets in Track 1A ===")
    gammas = [mp.im(mp.zetazero(k)) for k in range(21, 51)]  # 30 zeros around T_mid ~ 111
    R = len(gammas)
    T_mid = float(sum(gammas) / R)
    M_max = 600
    mu = mobius_sieve(2 * M_max + 5)

    # Precompute lambda_{B_3}(m; w_r) for m <= 2*M_max across all 30 zeros
    lam_table = [
        build_divisor_sums_sl3(2 * M_max, mp.mpc("0.5", g)) for g in gammas
    ]

    results = {}
    for packet_name in ["A_unmodulated_smooth", "B_carrier_smooth", "C_mobius"]:
        rows = []
        for tau in [0.60, 0.85, 1.00, 1.15, 1.30]:
            M = max(12, min(M_max, int(round(T_mid ** tau))))
            tau3 = mp.log(M)
            G3 = mp.matrix(R, R)
            for r in range(R):
                for s in range(R):
                    z = mp.mpc(1, gammas[r] - gammas[s])
                    G3[r, s] = mp.exp(z * tau3) / (z ** 2)

            # Build packet weights b_m on m in (M, 2M]
            b = {}
            norm_id_sq = 0.0
            for m in range(M + 1, 2 * M):
                x = (m - M) / float(M)  # in (0, 1)
                win = math.sin(math.pi * x) ** 2
                if packet_name == "A_unmodulated_smooth":
                    bm = mp.mpc(win / math.sqrt(M))
                elif packet_name == "B_carrier_smooth":
                    bm = mp.power(m, mp.mpc(0, -T_mid)) * (win / math.sqrt(M))
                else:  # C_mobius
                    bm = mp.mpc(mu[m] * win / math.sqrt(M))
                b[m] = bm
                norm_id_sq += float(abs(bm) ** 2)

            v = mp.matrix(R, 1)
            for r in range(R):
                acc = mp.mpc(0)
                lt = lam_table[r]
                for m, bm in b.items():
                    acc += bm * lt[m]
                v[r, 0] = acc

            x_sol = mp.lu_solve(G3, v)
            Q_BB = float(mp.re(sum(mp.conj(v[r, 0]) * x_sol[r, 0] for r in range(R))))
            # Cauchy-Schwarz lower bound on spectral support / energy capture:
            capture_ratio = Q_BB / norm_id_sq if norm_id_sq > 0 else 0.0
            mean_vr_norm = float(
                sum(abs(v[r, 0]) / mp.sqrt(mp.re(G3[r, r])) for r in range(R)) / R
            )

            rows.append(
                {
                    "tau": tau,
                    "M": M,
                    "norm_id_sq": norm_id_sq,
                    "Q_BB": Q_BB,
                    "Q_BB_over_id_sq": capture_ratio,
                    "mean_norm_vr": mean_vr_norm,
                }
            )
        results[packet_name] = rows
        print(f"\n[{packet_name}] (T_mid = {T_mid:.2f}, R = {R} zeros):")
        print(f"  {'tau':>5} | {'M':>4} | {'||P3||_id^2':>11} | {'Q_BB':>12} | {'Q_BB/id^2':>11} | {'mean|v|/sqrtG':>13}")
        print("  " + "-" * 68)
        for r in rows:
            print(
                f"  {r['tau']:5.2f} | {r['M']:4d} | {r['norm_id_sq']:11.5f} | "
                f"{r['Q_BB']:12.5e} | {r['Q_BB_over_id_sq']:11.5e} | {r['mean_norm_vr']:13.5e}"
            )

    out_path = Path(__file__).parent / "probe2_dir2_scorecard.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nProbe 2 saved to {out_path}")


if __name__ == "__main__":
    main()
