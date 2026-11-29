#!/usr/bin/env python3
"""Check the sharp drift family in degrees 3 through 8 at 80 digits."""

import json
from itertools import product

import mpmath as mp
from sympy import Poly, Symbol


X = Symbol("x")


def irreducible_binary_lift(degree):
    for middle in product((0, 1), repeat=degree - 1):
        coefficients = (1, *middle, (-1) ** degree)
        if Poly.from_list(coefficients, X, modulus=2).is_irreducible:
            return coefficients
    raise ValueError(f"No irreducible binary polynomial in degree {degree}")


def evaluate_family(degree, scale):
    coefficients = irreducible_binary_lift(degree)
    interior_count = degree - 2
    scale = mp.mpf(scale)

    def scaled_polynomial(y):
        x = 1 + y / scale
        h = 1 + mp.fprod(y - 4 * j for j in range(interior_count))
        return mp.polyval(coefficients, x) - x * (sum(coefficients) + h)

    middle = []
    half_width = 2 if interior_count == 1 else 1
    for j in range(interior_count):
        left, right = 4 * j - half_width, 4 * j + half_width
        assert scaled_polynomial(left) * scaled_polynomial(right) < 0
        y = mp.findroot(scaled_polynomial, (left, right), solver="bisect", maxsteps=300)
        middle.append(1 + y / scale)

    outer_sum = scale**interior_count - coefficients[1] - sum(middle)
    outer_product = 1 / mp.fprod(middle)
    larger = (outer_sum + mp.sqrt(outer_sum**2 - 4 * outer_product)) / 2
    smaller = outer_product / larger
    assert 0 < smaller < min(middle) <= max(middle) < larger
    ratio = mp.sqrt(larger / smaller) * mp.fprod(abs(mp.log(x)) for x in middle)
    assert abs(ratio - 1) < mp.mpf("0.001")
    return mp.nstr(ratio, 55)


def main():
    with mp.workdps(80):
        results = [
            {
                "degree": degree,
                "even_scale": scale,
                "exp_xi_times_product_of_middle_drifts": evaluate_family(degree, scale),
            }
            for degree in range(3, 9)
            for scale in (100_000, 1_000_000)
        ]
    print(json.dumps({"status": "PASS", "decimal_precision": 80, "results": results}, indent=2))


if __name__ == "__main__":
    main()
