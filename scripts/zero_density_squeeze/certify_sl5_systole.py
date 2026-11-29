#!/usr/bin/env python3
"""Certify the positive SL(5,Z) length minimum in the log-root normalization."""

import json
from itertools import product
from math import gcd

from sympy import Poly, Rational, Symbol, im, re


X = Symbol("x")
CUTOFF = Rational(11, 40)
RADIUS_NUMERATOR, RADIUS_DENOMINATOR = 32, 25
WINNER = (1, 1, 0, -1, -1, -1)


def exp_upper(value):
    term = total = Rational(1)
    for index in range(1, 13):
        term *= value / index
        total += term
    next_term = term * value / 13
    return total + next_term / (1 - value / 14)


def reciprocal(coefficients):
    return tuple(-coefficient for coefficient in reversed(coefficients))


def inside_radius(coefficients):
    """Apply the strict Schur recursion to the rescaled polynomial."""
    degree = len(coefficients) - 1
    scaled = [
        value * RADIUS_NUMERATOR ** (degree - index) * RADIUS_DENOMINATOR**index
        for index, value in enumerate(coefficients)
    ]
    while len(scaled) > 1:
        leading, constant = scaled[0], scaled[-1]
        if abs(constant) >= abs(leading):
            return False
        reduced = [
            leading * value - constant * reflected
            for value, reflected in zip(scaled[:-1], reversed(scaled))
        ]
        divisor = gcd(*reduced)
        scaled = [value // divisor for value in reduced]
    return True


def square_interval(lower, upper):
    minimum = 0 if lower <= 0 <= upper else min(lower**2, upper**2)
    return minimum, max(lower**2, upper**2)


def half_log_interval(value):
    """Bound log(value)/2 by an exact rational atanh series."""
    ratio = (value - 1) / (value + 1)
    partial = sum(ratio**(2 * index + 1) / (2 * index + 1) for index in range(16))
    tail = abs(ratio)**33 / (33 * (1 - ratio**2))
    return partial - tail, partial + tail


def squared_length_interval(factors):
    lower = upper = 0
    counted_roots = 0
    for factor, multiplicity in factors:
        real_intervals, complex_rectangles = factor.intervals(all=True, eps=Rational(1, 10**9))
        for (left, right), count in real_intervals + complex_rectangles:
            re_lower, re_upper = square_interval(re(left), re(right))
            im_lower, im_upper = square_interval(im(left), im(right))
            log_lower = half_log_interval(re_lower + im_lower)[0]
            log_upper = half_log_interval(re_upper + im_upper)[1]
            lo, hi = square_interval(log_lower, log_upper)
            lower += lo * count * multiplicity
            upper += hi * count * multiplicity
            counted_roots += count * multiplicity
    if counted_roots != 5:
        raise ValueError(f"Expected five roots, counted {counted_roots}")
    return lower, upper


def certify():
    radius = Rational(RADIUS_NUMERATOR, RADIUS_DENOMINATOR)
    root_projection = Rational(179, 200)
    pair_projection = Rational(11, 10)
    assert root_projection**2 > Rational(4, 5)
    assert pair_projection**2 > Rational(6, 5)
    assert exp_upper(root_projection * CUTOFF) < radius
    assert 5 * radius < 7
    assert 10 * exp_upper(pair_projection * CUTOFF) < 14

    ranges = (range(-6, 7), range(-13, 14), range(-13, 14), range(-6, 7))
    checked = small_annulus = cyclotomic = 0
    winners = []
    length_interval = (Rational("0.2745268"), Rational("0.2745271"))
    for coefficients in product(*ranges):
        checked += 1
        polynomial = (1, *coefficients, -1)
        dual = reciprocal(polynomial)
        if polynomial > dual or not inside_radius(polynomial) or not inside_radius(dual):
            continue
        small_annulus += 1
        poly = Poly.from_list(polynomial, X, domain="ZZ")
        factors = poly.factor_list()[1]
        if all(factor.is_cyclotomic for factor, _ in factors):
            cyclotomic += 1
            continue
        lower, upper = squared_length_interval(factors)
        if lower > CUTOFF**2:
            continue
        assert length_interval[0]**2 < lower <= upper < length_interval[1]**2 < CUTOFF**2
        assert poly.is_irreducible and poly.discriminant() == 1649
        winners.append(polynomial)
    assert winners == [WINNER], winners
    return {
        "status": "PASS",
        "degree": 5,
        "coefficients_in_box": checked,
        "reciprocal_classes_in_annulus": small_annulus,
        "zero_length_classes_in_annulus": cyclotomic,
        "winning_coefficients": [WINNER, reciprocal(WINNER)],
        "length_interval": ["0.2745268", "0.2745271"],
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
