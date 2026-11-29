#!/usr/bin/env python3
r"""
Attack 0: Symbolic Verification of JJSL Parabolic Root & Casimir Identities on SL_n(C)
======================================================================================
Verifies exact rational root/weight norms, \rho_{P_{n_1,n_2}} = n \omega_{n_1},
<\rho_{P_{n_1,n_2}}, \rho_{P_{n_1,n_2}}> = n n_1 n_2, <\rho_{G_n}, \rho_{G_n}> = n(n^2-1)/3,
and orthogonality <\rho_{G_P}, \rho_P> = 0 across SL_2(C), SL_3(C), SL_4(C).
"""

import sympy as sp


def check_sln_roots(n):
    def proj(v):
        m = sum(v) / sp.Rational(len(v))
        return [x - m for x in v]

    def inner(u, v):
        pu, pv = proj(u), proj(v)
        return sum(x * y for x, y in zip(pu, pv))

    alphas = []
    for i in range(n - 1):
        v = [0] * n
        v[i] = 1
        v[i + 1] = -1
        alphas.append(proj(v))

    omegas = []
    for i in range(n - 1):
        v = [1] * (i + 1) + [0] * (n - 1 - i)
        omegas.append(proj(v))

    for i in range(n - 1):
        for j in range(n - 1):
            assert inner(omegas[i], alphas[j]) == (1 if i == j else 0)

    rho_G = [sp.Rational(n + 1 - 2 * (k + 1)) for k in range(n)]
    assert rho_G == proj(rho_G)
    rho_G_from_omegas = [2 * sum(omegas[i][k] for i in range(n - 1)) for k in range(n)]
    assert rho_G == rho_G_from_omegas
    rho_G_sq = inner(rho_G, rho_G)
    assert rho_G_sq == sp.Rational(n * (n**2 - 1), 3)
    print(f"n={n}: rho_G = {rho_G}, <rho_G, rho_G> = {rho_G_sq}")
    return alphas, omegas, rho_G, inner


def main():
    for n in [2, 3, 4]:
        check_sln_roots(n)

    alphas, omegas, rho_G, inner = check_sln_roots(3)
    rho_GP = alphas[0]
    rho_P = [rho_G[k] - rho_GP[k] for k in range(3)]
    print("SL_3 P_{2,1}: rho_GP =", rho_GP, "rho_P =", rho_P)
    assert inner(rho_GP, rho_P) == 0
    assert inner(rho_GP, rho_GP) == 2
    assert inner(rho_P, rho_P) == 6

    for n1, n2 in [(2, 1), (1, 2), (3, 1), (2, 2)]:
        n = n1 + n2
        alphas, omegas, rho_G, inner = check_sln_roots(n)
        rho_GP = [sp.Rational(n1 + 1 - 2 * (k + 1)) for k in range(n1)] + [
            sp.Rational(n2 + 1 - 2 * (k + 1)) for k in range(n2)
        ]
        rho_P = [rho_G[k] - rho_GP[k] for k in range(n)]
        ratio = sp.simplify(rho_P[0] / omegas[n1 - 1][0])
        assert ratio == n
        assert all(sp.simplify(rho_P[k] - ratio * omegas[n1 - 1][k]) == 0 for k in range(n))
        assert inner(rho_P, rho_P) == n * n1 * n2
        print(
            f"P_{{{n1},{n2}}} on SL_{n}(C): rho_P = {ratio}*omega_{n1}, "
            f"<rho_P,rho_P> = {inner(rho_P, rho_P)} == {n*n1*n2}"
        )


if __name__ == "__main__":
    main()
