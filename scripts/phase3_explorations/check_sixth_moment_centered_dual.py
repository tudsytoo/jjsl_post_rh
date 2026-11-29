#!/usr/bin/env python3
"""Check the Pfaff change of coordinates for the centered dual estimate."""

import json

import mpmath as mp


def relative_difference(left, right):
    return abs(left - right) / max(mp.mpf(1), abs(left), abs(right))


def check_case(y, x, distance):
    eta = mp.pi / 2 - distance
    v = x + mp.j * eta
    theta = mp.atan(mp.sinh(v))
    a = mp.mpf(1) / 4 + mp.j * y / 2
    conjugate_a = a.conjugate()

    def transformed(u):
        return mp.sqrt(mp.cos(u)) * mp.hyp2f1(a, conjugate_a, mp.mpf(1) / 2, mp.sin(u)**2)

    direct = (
        mp.sqrt(mp.cosh(v))
        * mp.hyp2f1(a, a, mp.mpf(1) / 2, -mp.sinh(v)**2)
        * mp.hyp2f1(conjugate_a, conjugate_a, mp.mpf(1) / 2, -mp.sinh(v)**2)
    )
    value = transformed(theta)
    pfaff_error = relative_difference(direct, mp.sqrt(mp.cosh(v)) * value**2)
    second_derivative = mp.diff(transformed, theta, 2)
    ode_error = relative_difference(second_derivative, (y**2 - 1 / (4 * mp.cos(theta)**2)) * value)
    angle_error = relative_difference(mp.re(theta), mp.atan(mp.sinh(x) / mp.cos(eta)))
    assert max(pfaff_error, ode_error, angle_error) < mp.mpf("1e-42")
    return {
        "dual_ordinate": y,
        "real_coordinate": str(x),
        "strip_distance": str(distance),
        "pfaff_error": mp.nstr(pfaff_error, 5),
        "ode_error": mp.nstr(ode_error, 5),
        "angle_error": mp.nstr(angle_error, 5),
    }


def main():
    mp.mp.dps = 60
    cases = [
        check_case(y, mp.mpf(x), mp.mpf(distance))
        for y, x, distance in [(1, "0.2", "0.05"), (8, "1", "0.05"), (40, "5", "0.03"), (90, "0.25", "0.01")]
    ]
    print(json.dumps({"digits": mp.mp.dps, "checks": cases}, indent=2))


if __name__ == "__main__":
    main()
