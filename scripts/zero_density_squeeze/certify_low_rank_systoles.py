#!/usr/bin/env python3
"""Certify the rank-two and rank-three positive length minima in Paper A."""

from itertools import product

from sympy import Poly, Rational, Symbol, cyclotomic_poly, im, re, sqf_list

X = Symbol("x")
ISOLATION_WIDTH = Rational(1, 10**7)
CYCLOTOMIC = {
    Poly(cyclotomic_poly(index, X), X).as_expr()
    for index in (1, 2, 3, 4, 5, 6, 8, 10, 12)
}


def square_bounds(lower, upper):
    minimum = 0 if lower <= 0 <= upper else min(lower**2, upper**2)
    return minimum, max(lower**2, upper**2)


def half_log_bounds(value):
    """Enclose log(value)/2 with a rational atanh series and its tail."""
    ratio = (value - 1) / (value + 1)
    partial = sum(ratio**(2 * index + 1) / (2 * index + 1) for index in range(16))
    tail = abs(ratio)**33 / (33 * (1 - ratio**2))
    return partial - tail, partial + tail


def root_modulus_square_bounds(polynomial):
    for factor, multiplicity in sqf_list(polynomial)[1]:
        real_roots, complex_roots = factor.intervals(all=True, eps=ISOLATION_WIDTH)
        for (lower, upper), count in real_roots + complex_roots:
            real_lower, real_upper = square_bounds(re(lower), re(upper))
            imag_lower, imag_upper = square_bounds(im(lower), im(upper))
            yield real_lower + imag_lower, real_upper + imag_upper, count * multiplicity


def squared_length_bounds(polynomial, cutoff):
    """Return None when a single root already excludes the candidate."""
    lower_bound, upper_bound = 0, 0
    roots = list(root_modulus_square_bounds(polynomial))
    assert sum(multiplicity for _, _, multiplicity in roots) == polynomial.degree()
    for squared_lower, squared_upper, multiplicity in roots:
        if squared_lower >= 2 or squared_upper <= Rational(1, 2):
            assert half_log_bounds(Rational(2))[0] > cutoff
            return None

        assert squared_lower > 0
        left = half_log_bounds(squared_lower)[0]
        right = half_log_bounds(squared_upper)[1]
        lower, upper = square_bounds(left, right)
        lower_bound += multiplicity * lower
        upper_bound += multiplicity * upper
    return lower_bound, upper_bound


def certify(coefficient_ranges, constant, cutoff, expected, length_interval):
    unit_count = 0
    winners = set()
    for coefficients in product(*coefficient_ranges):
        polynomial = Poly.from_list([1, *coefficients, constant], X)
        if all(factor.as_expr() in CYCLOTOMIC for factor, _ in polynomial.factor_list()[1]):
            unit_count += 1
            continue
        bounds = squared_length_bounds(polynomial, cutoff)
        if bounds is None or bounds[0] > cutoff**2:
            continue
        assert bounds[1] < cutoff**2, (coefficients, bounds)
        assert length_interval[0]**2 < bounds[0] <= bounds[1] < length_interval[1]**2
        assert polynomial.is_irreducible
        winners.add(coefficients)
    assert winners == expected, winners
    return unit_count, sorted(winners)


def main():
    cubic = certify(
        [range(-3, 4)] * 2,
        -1, Rational("0.346"),
        {(0, -1), (1, 0)},
        (Rational("0.34439"), Rational("0.34441")),
    )
    quartic = certify(
        [range(-4, 5), range(-6, 7), range(-4, 5)],
        1, Rational("0.340"),
        {(0, 0, -1), (0, 0, 1), (-1, 0, 0), (1, 0, 0)},
        (Rational("0.33737"), Rational("0.33739")),
    )
    print(f"Cubics: {cubic[0]} cyclotomic products, minima at {cubic[1]}")
    print(f"Quartics: {quartic[0]} cyclotomic products, minima at {quartic[1]}")


if __name__ == "__main__":
    main()
