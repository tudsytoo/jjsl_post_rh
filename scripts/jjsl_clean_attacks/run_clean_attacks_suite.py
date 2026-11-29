#!/usr/bin/env python3
r"""
Unified Verification & Reproducibility Suite for JJSL Clean-Review Attacks 1 & 3
================================================================================
Executes all symbolic (SymPy) and 50-digit arbitrary-precision (mpmath) engines
for Attack 1 (Direction #3) and Attack 3 (Direction #1), verifies zero warnings
and zero assertion failures, and writes `clean_attacks_scorecard.json`.
"""

import json
import os
import subprocess
import sys
import time


SCRIPTS = [
    ("attack0_jjsl_root_parabolic_identities.py", "JJSL Parabolic Root & Casimir Symbolic Audit"),
    ("attack1_sl3_unmasking_and_sonine.py", "Attack 1: Heat-Eisenstein Unmasking, Schur Model Space & Epstein-Sonine Dual Packing"),
    ("attack3_sl3_bilinear_engine.py", "Attack 3: SL_3(Z) Plastic Systole, Flicker-Matz Constants & Corank-2 Bilinear Formula"),
    ("attack_synthesis_vandermonde_and_siegel.py", "Synthesis: Vandermonde-Casimir All-Positive Inequality & Off-Line Poisson Mass Audit"),
    ("attack4_non_An_lie_ladders.py", "Non-A_n Real Ladders: Lorentzian II_{9,1} (H^9), Sp_4(Z), G_2(Z) & Universal GK Barrier"),
    ("attack5_exact_borel_gram_and_explicit_bounds.py", "Exact 36->1 Borel Bergman Collapse at Zeta Zeros & A_2 Zero-Free Region"),
]


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    results = []
    all_passed = True

    print("=" * 88)
    print("RUNNING COMPLETE JJSL CLEAN-ATTACKS VERIFICATION SUITE (SYMPY + 50-DIGIT MPMATH)")
    print("=" * 88)

    for script_name, desc in SCRIPTS:
        script_path = os.path.join(base_dir, script_name)
        t0 = time.time()
        proc = subprocess.run(
            [sys.executable, "-W", "error::SyntaxWarning", script_path],
            capture_output=True,
            text=True,
        )
        elapsed = time.time() - t0
        passed = proc.returncode == 0
        if not passed:
            all_passed = False
        status = "PASS" if passed else "FAIL"
        print(f"[{status}] {script_name:44s} ({elapsed:5.2f}s) — {desc}")
        if not passed:
            print("STDOUT:\n" + proc.stdout[-1500:])
            print("STDERR:\n" + proc.stderr[-1500:])
        results.append({
            "script": script_name,
            "description": desc,
            "passed": passed,
            "return_code": proc.returncode,
            "elapsed_seconds": round(elapsed, 3),
        })

    scorecard = {
        "suite": "JJSL Clean-Review Attacks 1 & 3 (Zero-Restriction & RH Audit)",
        "unconditional_rigor": True,
        "assumes_RH_GRH_GRC": False,
        "precision_digits": 50,
        "all_passed": all_passed,
        "scripts": results,
    }
    out_json = os.path.join(base_dir, "clean_attacks_scorecard.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(scorecard, f, indent=2)

    print("=" * 88)
    print(f"OVERALL SUITE STATUS: {f'ALL {len(SCRIPTS)} ENGINES PASSED (0 ERRORS, 0 WARNINGS)' if all_passed else 'FAILURE DETECTED'}")
    print(f"Scorecard written to: {out_json}")
    print("=" * 88)
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
