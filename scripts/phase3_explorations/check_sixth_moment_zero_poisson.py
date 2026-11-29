#!/usr/bin/env python3
"""Reproduce the fourth-moment and zero-Poisson coefficient checks."""

import json
from fractions import Fraction
from math import factorial, gcd, lcm

import sympy as sp


def ramanujan_sum(c, n):
    h = gcd(c, n)
    return sum(int(v * sp.mobius(c // v)) for v in sp.divisors(h))


def check_modulus_collapse():
    cases = 0
    for h in range(1, 41):
        divisors = [int(c) for c in sp.divisors(h)]
        period = lcm(*divisors)
        for n in range(2 * period + 1):
            assert sum(ramanujan_sum(c, n) for c in divisors) == h * (n % h == 0)
            cases += 1

    x = sp.Symbol("x")
    numerator = (1 + 4 * x + x**2) / (1 - x)**2
    direct = sum(
        x**k * sum(1 + j * (1 - x) for j in range(2 * k + 1))
        for k in range(8)
    )
    assert sp.series(direct - numerator, x, 0, 8).removeO().expand() == 0
    return cases


def leading_coefficients():
    u, b, c, v = sp.symbols("u b c v")
    deficit = 2 * u + b - 1
    integrand = b * c**2 / 2 * (
        (2 - b - 2 * c) * deficit**2 / 2 + deficit**3 / 3
    )
    negative_zero = Fraction(sp.integrate(
        integrand, (c, 0, 1 - u - b), (u, (1 - b) / 2, 1 - b), (b, 0, 1)
    ))
    fourth_each = Fraction(sp.integrate(v**2 / 2 * (1 - v), (v, 0, 1)))
    expected = Fraction(42, factorial(9))
    old_sum = Fraction(13997, 123863040)
    total = old_sum + negative_zero
    assert fourth_each == Fraction(1, 24)
    assert negative_zero == Fraction(1, 387072)
    assert total / expected == Fraction(14317, 14336)
    assert expected - total == Fraction(19, 123863040)
    return {
        "fourth_each_before_euler_factor": str(fourth_each),
        "sixth_negative_zero_poisson": str(negative_zero),
        "fraction_of_preceding_remainder": str(negative_zero / (expected - old_sum)),
        "fraction_of_conjecture": str(total / expected),
        "conjectural_nonzero_poisson_remainder": str(expected - total),
    }


def main():
    results = leading_coefficients()
    results["ramanujan_collapse_cases"] = check_modulus_collapse()
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
