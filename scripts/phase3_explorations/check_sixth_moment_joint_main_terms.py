#!/usr/bin/env python3
"""Check the arithmetic factor and the two joint leading volumes."""

import cmath
import json
from math import gcd

import sympy as sp


def arithmetic_check(symbol):
    expected = (1 + 4 * symbol + symbol**2) / (1 - symbol)**4
    through_degree = 9
    computed = [
        sum((2 * k + 1) * (degree + 1) for k in range(degree + 1))
        for degree in range(through_degree + 1)
    ]
    assert computed == [
        sp.expand(sp.series(expected, symbol, 0, through_degree + 1).removeO()).coeff(
            symbol, degree
        )
        for degree in range(through_degree + 1)
    ]
    return sp.factor(expected * (1 - symbol)**8)


def leading_volumes():
    x, b, q, z = sp.symbols("x b q z")
    integrand = x**2 * b * z * (2 - b - z - 2 * x) / 4
    upper_q = 1 - (b + q) / 2
    upper_z = 1 - (b + z) / 2
    half = sp.Rational(1, 2)

    def volume(upper_x, z_range, q_range):
        return sp.integrate(
            integrand, (x, 0, upper_x), (z, *z_range), (b, 0, q), (q, *q_range)
        )

    diagonal_pieces = [
        volume(upper_q, (0, q), (0, half)),
        volume(upper_z, (q, 1 - q), (0, half)),
        volume(upper_q, (0, 1 - q), (half, 1)),
    ]
    diagonal = sum(diagonal_pieces)
    zero_mode = volume(upper_q, (0, 1 - q), (0, 1))
    expected = sp.Rational(1, 8640)
    assert diagonal == sp.Rational(22471, 371589120)
    assert zero_mode == sp.Rational(61, 1161216)
    assert (diagonal + zero_mode) / expected == sp.Rational(13997, 14336)
    return {
        "diagonal_pieces": [str(value) for value in diagonal_pieces],
        "diagonal": str(diagonal),
        "voronoi_zero": str(zero_mode),
        "combined": str(diagonal + zero_mode),
        "fraction_of_conjecture": str((diagonal + zero_mode) / expected),
        "conjectural_nonzero_remainder": str(expected - diagonal - zero_mode),
    }


def check_poisson_congruence():
    checked = 0
    for modulus in range(1, 17):
        units = [a for a in range(modulus) if gcd(a, modulus) == 1]
        phases = [cmath.exp(2j * cmath.pi * a / modulus) for a in range(modulus)]
        for multiplier in range(1, 17):
            h = gcd(multiplier, modulus)
            reduced = modulus // h
            perpendicular = h
            while (common := gcd(perpendicular, reduced)) != 1:
                perpendicular //= common
            parallel = h // perpendicular
            for frequency in range(modulus):
                lifts = [a for a in units if multiplier * a % modulus == frequency]
                for divisor_index in range(modulus):
                    direct = sum(phases[(divisor_index * a) % modulus] for a in lifts)
                    predicted = 0
                    if gcd(frequency, modulus) == h and divisor_index % parallel == 0:
                        phase = 1
                        if reduced > 1:
                            base = pow(multiplier // h, -1, reduced) * (frequency // h)
                            exponent = divisor_index // parallel * pow(perpendicular, -1, reduced) * base
                            phase = cmath.exp(2j * cmath.pi * (exponent % reduced) / reduced)
                        ramanujan = sum(
                            cmath.exp(2j * cmath.pi * (a * divisor_index % perpendicular) / perpendicular)
                            for a in range(perpendicular)
                            if gcd(a, perpendicular) == 1
                        )
                        predicted = parallel * phase * ramanujan
                    assert abs(direct - predicted) < 1e-11
                    checked += 1
    return checked


def main():
    arithmetic = arithmetic_check(sp.Symbol("p_inv"))
    output = {
        "local_arithmetic_factor": str(arithmetic),
        **leading_volumes(),
        "poisson_congruence_cases": check_poisson_congruence(),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
