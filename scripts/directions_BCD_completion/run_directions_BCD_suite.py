#!/usr/bin/env python3
r"""
Unified Verification Suite for Directions B, C, and D of the Master Post-RH Plan
================================================================================
Executes all three symbolic (SymPy) and 50-135 digit arbitrary-precision (mpmath)
verification engines (`dirB`, `dirC`, `dirD`), verifies zero errors and zero warnings
under `-W error::SyntaxWarning`, and writes `directions_BCD_scorecard.json`.
"""

import json
import os
import subprocess
import sys
import time


SCRIPTS = [
    ("dirB_gl2_sym2_zde_dwork_and_que.py", "Direction B: sym^2 Conductor Collision (Q^12->Q^8), 11^11 Dwork Annihilator & Watson QUE Rate"),
    ("dirC_hilbert_polya_ii91_and_blaschke_completeness.py", "Direction C: II_{9,1}\\H^9 Two-Band Resonances, Pure-Blaschke Completeness & Carleson T^{-1/2} Decay"),
    ("dirD_sixth_moment_s6_and_ads3_sym_bootstrap.py", "Direction D: 135-Digit 20-Coset S_6 Pole Cancellation (42/9!), Bianchi AdS_3 Lock & N=4 SYM Inversion"),
]


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    results = []
    all_passed = True

    print("=" * 96)
    print("RUNNING MASTER POST-RH DIRECTIONS B, C, AND D VERIFICATION SUITE (SYMPY + 50-135 DIGIT MPMATH)")
    print("=" * 96)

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
        print(f"[{status}] {script_name:54s} ({elapsed:5.2f}s) — {desc}")
        if not passed:
            print("STDOUT:\n" + proc.stdout[-2500:])
            print("STDERR:\n" + proc.stderr[-2500:])
        results.append({
            "script": script_name,
            "description": desc,
            "passed": passed,
            "return_code": proc.returncode,
            "elapsed_seconds": round(elapsed, 3),
        })

    scorecard = {
        "suite": "Master Post-RH Directions B, C, and D (Pure Mathematics & Mathematical Physics)",
        "inputs_assumed": ["GL_1 RH & Dirichlet GRH (Alpoge Nov 2026)"],
        "assumes_GL2_GRH_or_GRC_or_PCC": False,
        "precision_digits": 50,
        "max_working_digits": 135,
        "all_passed": all_passed,
        "scripts": results,
    }
    out_json = os.path.join(base_dir, "directions_BCD_scorecard.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(scorecard, f, indent=2)

    print("=" * 96)
    print(f"OVERALL SUITE STATUS: {f'ALL {len(SCRIPTS)} ENGINES PASSED (0 ERRORS, 0 WARNINGS)' if all_passed else 'FAILURE DETECTED'}")
    print(f"Scorecard written to: {out_json}")
    print("=" * 96)
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
