#!/usr/bin/env python3
"""Numerical checks of local residues and the continuous sixth-moment test."""

import json
from itertools import product

import mpmath as mp


def gamma_real(s):
    return mp.pi ** (-s / 2) * mp.gamma(s / 2)


def completed_zeta(s):
    return gamma_real(s) * mp.zeta(s)


def xi(s):
    if s in (0, 1):
        return mp.mpf("0.5")
    return s * (s - 1) * completed_zeta(s) / 2


def reciprocal_pair(z):
    left, right = 1 - mp.j * z, 1 + mp.j * z
    if left in (0, 1) or right in (0, 1):
        return mp.mpf(0)
    return 1 / (completed_zeta(left) * completed_zeta(right))


def polynomial_gap(d):
    return d**2 * (1 + d**2) / (4 * xi(0) * xi(2))


def numerator(z1, z2, height, offset, regularized):
    mean, gap = (z1 + z2) / 2, z1 - z2
    coordinates = (mean / 3 + gap / 2, mean / 3 - gap / 2, -2 * mean / 3)
    arguments = (mp.mpf("0.5") + mp.j * (-height / 3 + sign * offset + r)
                 for sign in (-1, 1) for r in coordinates)
    if regularized:
        return mp.fprod(1 if s == 1 else (s - 1) * mp.zeta(s) for s in arguments)
    return mp.fprod(mp.zeta(s) for s in arguments)


def window(mean, gap, height):
    return mp.exp(-((mean - height) / 5) ** 2 - (gap / 4) ** 2) * 11 ** (-mp.j * gap)


def kernel(z1, z2, height, offset, regularized):
    mean, gap = (z1 + z2) / 2, z1 - z2
    mixed = polynomial_gap(gap) if regularized else reciprocal_pair(gap)
    return (numerator(z1, z2, height, offset, regularized) * window(mean, gap, height)
            * reciprocal_pair(z1) * reciprocal_pair(z2) * mixed)


def check_contours():
    first, second = (mp.im(mp.zetazero(index)) for index in (1, 2))
    height, mean, offset = mp.mpf(20), mp.mpf(18), mp.mpf("0.37")
    epsilon = mp.mpf("1e-19")
    rho = mp.mpf("0.5") + mp.j * first
    mixed_pole = -first - mp.j / 2
    za, zb = mean + mixed_pole / 2, mean - mixed_pole / 2
    expected_mixed = (mp.j * numerator(za, zb, height, offset, False)
                      * window(mean, mixed_pole, height) * reciprocal_pair(za)
                      * reciprocal_pair(zb) / (mp.diff(completed_zeta, rho) * completed_zeta(2 - rho)))
    observed_mixed = mp.fsum(
        shift * kernel(za + shift / 2, zb - shift / 2, height, offset, False) / 2
        for shift in (-epsilon, epsilon)
    )
    mixed_error = abs(observed_mixed / expected_mixed - 1)
    assert abs(expected_mixed) > 0 and mixed_error < mp.mpf("1e-31")

    a, b = first - mp.j / 2, second + mp.j / 2
    gap = a - b
    expected_double = (numerator(a, b, height, offset, True)
                       * window((a + b) / 2, gap, height) * polynomial_gap(gap)
                       / (mp.diff(completed_zeta, 1 - mp.j * a)
                          * mp.diff(completed_zeta, 1 + mp.j * b)
                          * completed_zeta(1 + mp.j * a) * completed_zeta(1 - mp.j * b)))

    def symmetric_double(right):
        return mp.fsum(x * y * kernel(a + x, right + y, height, offset, True) / 4
                       for x, y in product((-epsilon, epsilon), repeat=2))

    double_error = abs(symmetric_double(b) / expected_double - 1)
    diagonal_relative = abs(symmetric_double(first + mp.j / 2) / expected_double)
    gap_factor = xi(1 - mp.j * gap) * xi(1 + mp.j * gap) / (xi(0) * xi(2))
    polynomial_error = abs(reciprocal_pair(gap) * gap_factor / polynomial_gap(gap) - 1)
    assert double_error < mp.mpf("1e-31")
    assert diagonal_relative < mp.mpf("1e-31")
    assert polynomial_error < mp.mpf("1e-65")
    return {
        "mixed_residue_abs": mp.nstr(abs(expected_mixed), 55),
        "mixed_residue_relative_error": mp.nstr(mixed_error, 8),
        "modified_double_residue_relative_error": mp.nstr(double_error, 8),
        "modified_diagonal_relative_size": mp.nstr(diagonal_relative, 8),
        "gap_polynomial_relative_error": mp.nstr(polynomial_error, 8),
    }


def test_polynomial(mu, height):
    return mu**2 * (mu**2 - mp.mpf("0.25")) ** 3 / height**8


def gaussian_pair(mu, height, width):
    return mp.exp(((mu - mp.j * height) / width) ** 2) + mp.exp(((mu + mp.j * height) / width) ** 2)


def kwan_test(mu, height, width):
    return (gaussian_pair(mu, height, width) * test_polynomial(mu, height)
            * completed_zeta(1 + 2 * mu) * completed_zeta(1 - 2 * mu)
            / (gamma_real(mp.mpf("0.5") + mu) * gamma_real(mp.mpf("0.5") - mu)) ** 3)


def check_kwan():
    height, width, mu = mp.mpf(8), mp.mpf(2), mp.j * mp.mpf("7.5")
    plus, minus = mp.mpf("0.5") + mu, mp.mpf("0.5") - mu
    continuous = (kwan_test(mu, height, width) * (completed_zeta(plus) * completed_zeta(minus)) ** 3
                  / (completed_zeta(1 + 2 * mu) * completed_zeta(1 - 2 * mu)))
    target = gaussian_pair(mu, height, width) * test_polynomial(mu, height) * abs(mp.zeta(plus)) ** 6
    relative_error = abs(continuous / target - 1)
    h = mp.mpf("1e-18")
    order_ratio = abs(kwan_test(mp.mpf("0.5") + h, height, width)
                      / kwan_test(mp.mpf("0.5") + h / 2, height, width))
    assert relative_error < mp.mpf("1e-65")
    assert abs(order_ratio - 32) < mp.mpf("1e-14")
    return {
        "continuous_normalization_relative_error": mp.nstr(relative_error, 8),
        "half_unit_quotient_for_order_five_zero": mp.nstr(order_ratio, 55),
    }


if __name__ == "__main__":
    with mp.workdps(75):
        scorecard = {"status": "PASS", "decimal_precision": 75,
                     "contours": check_contours(), "kwan": check_kwan()}
    print(json.dumps(scorecard, indent=2))
