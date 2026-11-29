#!/usr/bin/env python3
"""Check the balanced gamma expansion and translated Gaussian packets."""

import json

import mpmath as mp


def gamma_real(s):
    return mp.pi ** (-s / 2) * mp.gamma(s / 2)


def gamma_checks():
    s = -2 + mp.j * mp.mpf("0.7")
    coefficient = -s * (1 - s) * (1 - 2 * s) / 24
    results = []
    for r in (80, 160, 320):
        shift = 2 * mp.j * r
        ratio = (
            gamma_real(1 - s + shift)
            * gamma_real(1 - s - shift)
            / (gamma_real(s + shift) * gamma_real(s - shift))
            / (r / mp.pi) ** (1 - 2 * s)
        )
        scaled_error = abs(ratio - 1 - coefficient / r**2) * r**4
        assert scaled_error < 10
        results.append({"spectral_height": r, "error_times_r_four": mp.nstr(scaled_error, 10)})
    return results


def packet_check(branch, center):
    height = 10000
    width = 1000
    phase_functions = {"cosh": (mp.cosh, mp.sinh), "sinh": (mp.sinh, mp.cosh)}
    function, derivative = phase_functions[branch]
    alpha = mp.mpf("0.65")
    argument = (2 * height - alpha * width) / (4 * mp.pi * derivative(center))
    beta = -2 * mp.pi * argument * function(center) / width**2
    constant = function(center)

    def integrand(u):
        phase = 2 * height * u / width - 4 * mp.pi * argument * (
            function(center + u / width) - constant
        )
        return mp.exp(-u**2 + mp.j * phase)

    direct = mp.quad(integrand, [-12, -6, -3, 0, 3, 6, 12])
    state = 1 - mp.j * beta
    quadratic = mp.sqrt(mp.pi / state) * mp.exp(-alpha**2 / (4 * state))
    relative_error = abs(quadratic - direct) / abs(direct)
    assert relative_error < mp.mpf("1e-4")
    return {
        "branch": branch,
        "translation": str(center),
        "curvature": mp.nstr(beta, 9),
        "relative_packet_error": mp.nstr(relative_error, 9),
    }


def main():
    mp.mp.dps = 55
    packet_cases = [
        packet_check(branch, mp.mpf(center))
        for branch, center in [("cosh", "0.007"), ("cosh", "0.2"), ("sinh", "1")]
    ]
    print(json.dumps({"digits": mp.mp.dps, "gamma": gamma_checks(), "packets": packet_cases}, indent=2))


if __name__ == "__main__":
    main()
