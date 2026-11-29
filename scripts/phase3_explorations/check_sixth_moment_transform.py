#!/usr/bin/env python3
"""Check the central main-term coefficients and coalescing limit."""

import json
from fractions import Fraction
from itertools import product

import mpmath as mp


def signed_triples(ray):
    for signs in product((-1, 1), repeat=3):
        yield tuple(sign * value for sign, value in zip(signs, ray))


def pair_sums(triple):
    x, y, z = triple
    return x + y, x + z, y + z


def rational_cubic_sums(ray):
    values = [Fraction(0), Fraction(0), Fraction(0)]
    for triple in signed_triples(ray):
        total = sum(triple)
        square_sum = sum(value**2 for value in triple)
        cube_sum = sum(value**3 for value in triple)
        first, second, third = pair_sums(triple)
        denominator = first * second * third
        for index, numerator in enumerate((total**3, total * square_sum, cube_sum)):
            values[index] += Fraction(numerator, denominator)
    return values


def central_polynomial(r):
    z = mp.mpf(1) / 4 + mp.j * r / 2
    b = mp.re(mp.digamma(z)) - mp.log(mp.pi) + 2 * mp.euler
    third_derivative = mp.re(mp.polygamma(2, z)) / 4
    c2 = -mp.stieltjes(1) - mp.euler**2 / 2
    c3 = mp.stieltjes(2) / 2 + mp.euler * mp.stieltjes(1) + mp.euler**3 / 3
    return mp.mpf(8) / 3 * b**3 + 16 * c2 * b + 8 * c3 - mp.mpf(4) / 3 * third_derivative


def normalized_shifted_sum(r, ray, epsilon):
    z = mp.mpf(1) / 4 + mp.j * r / 2
    base = mp.loggamma(z) + mp.loggamma(z.conjugate())
    terms = []
    for triple in signed_triples(ray):
        shifts = tuple(mp.j * epsilon * value for value in triple)
        log_gamma_ratio = mp.fsum(
            mp.loggamma(z + u / 2)
            + mp.loggamma(z.conjugate() + u / 2)
            - base
            - u * mp.log(mp.pi)
            for u in shifts
        )
        zetas = mp.fprod(mp.zeta(1 + pair_sum) for pair_sum in pair_sums(shifts))
        terms.append(zetas * mp.exp(log_gamma_ratio))
    return mp.fsum(terms)


def main():
    mp.mp.dps = 85
    cases = []
    for ray, height in (((1, 2, -3), "0.25"), ((2, -5, 3), "31")):
        sums = rational_cubic_sums(ray)
        assert sums == [16, 0, -8]
        r = mp.mpf(height)
        limit = central_polynomial(r)
        errors = {}
        for step in ("1e-6", "1e-10", "1e-16"):
            epsilon = mp.mpf(step)
            value = normalized_shifted_sum(r, ray, epsilon)
            error = abs(value - limit) / max(1, abs(limit))
            assert error < 10000 * epsilon**2
            errors[step] = mp.nstr(error, 10)
        cases.append(
            {
                "ray": ray,
                "height": height,
                "cubic_sums": [int(value) for value in sums],
                "normalized_main_term": mp.nstr(limit, 18),
                "relative_errors": errors,
            }
        )
    print(json.dumps({"digits": mp.mp.dps, "coalescing_cases": cases}, indent=2))


if __name__ == "__main__":
    main()
