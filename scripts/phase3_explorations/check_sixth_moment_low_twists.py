#!/usr/bin/env python3
"""Numerically check the smoothed mean square on Re(s) = 1."""

import json

import mpmath as mp


def gaussian_panel_moments(height, width, order):
    nodes, weights = mp.gauss_quadrature(order, "legendre")
    lower = height - 11 * width
    upper = height + 11 * width
    measured = mp.mpf(0)
    correction = mp.mpf(0)
    for start in range(lower, upper):
        center = start + mp.mpf(1) / 2
        for node, coefficient in zip(nodes, weights):
            r = center + node / 2
            density = mp.exp(-((r - height) / width) ** 2) / height**2
            factor = coefficient * density / 2
            zeta = mp.fp.zeta(complex(1, 2 * float(r)))
            measured += factor * r**2 * abs(zeta) ** 2
            correction += factor * r * mp.coth(2 * mp.pi * r)
    diagonal = mp.zeta(2) * mp.sqrt(mp.pi) * width * (
        1 + mp.mpf(width)**2 / (2 * height**2)
    )
    return measured, diagonal, -mp.pi * correction / 2


def main():
    mp.mp.dps = 35
    cases = []
    for height, width in ((24, 12), (54, 21)):
        moment, diagonal, correction = gaussian_panel_moments(height, width, 12)
        finer, _, _ = gaussian_panel_moments(height, width, 16)
        estimated_error = abs(finer - moment)
        observed_residual = finer - diagonal - correction
        assert estimated_error < mp.mpf("1e-9"), mp.nstr(estimated_error)
        assert abs(observed_residual) < abs(correction) / 1000
        cases.append(
            {
                "height": height,
                "width": width,
                "zeta_mean_square": mp.nstr(finer, 13),
                "dirichlet_diagonal": mp.nstr(diagonal, 13),
                "smooth_secondary_term": mp.nstr(correction, 13),
                "residual": mp.nstr(observed_residual, 10),
                "quadrature_change": mp.nstr(estimated_error, 8),
            }
        )
    print(json.dumps({"zeta_precision": "double", "gaussian_cases": cases}, indent=2))


if __name__ == "__main__":
    main()
