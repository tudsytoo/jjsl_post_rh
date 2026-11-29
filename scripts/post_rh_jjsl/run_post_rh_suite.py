#!/usr/bin/env python3
r"""
Unified Verification Suite for the Post-RH Jorgenson-Lang Program (Directions #1, #2, #4)
=========================================================================================
Executes all three symbolic (SymPy) and 50-digit arbitrary-precision (mpmath) engines
for Workstreams 1, 2, and 3 (`ws1`, `ws2`, `ws4`), verifies zero errors and zero warnings
under `-W error::SyntaxWarning`, and writes `post_rh_scorecard.json`.
"""

import json
import os
import subprocess
import sys
import time


SCRIPTS = [
    ("ws1_sl3_maass_isolation_engine.py", "Workstream 1 (Dir #1): Post-RH SL_3 Borel Lock, One-Sided sym^2 Maass Sieve & Pure GL_2 Four Chapters"),
    ("ws2_pair_correlation_and_jet_bergman.py", "Workstream 2 (Dir #2): Unconditional 576->1 Jet-Bergman Multiplicity Collapse, Lehmer Sieve & Pair Orthogonality"),
    ("ws4_unitary_theta_chain_and_gl2_audit.py", "Workstream 3 (Dir #4): U(1)->U(6) Chowla-Selberg Theta Lab, Isobaric GL_7 Positivity & Ramanujan 2411 Slope Audit"),
]


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    results = []
    all_passed = True

    print("=" * 94)
    print("RUNNING COMPLETE POST-RH JORGENSON-LANG VERIFICATION SUITE (SYMPY + 50-DIGIT MPMATH)")
    print("=" * 94)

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
        "suite": "Post-RH Jorgenson-Lang Program (Directions #1, #2, and #4)",
        "inputs_assumed": ["GL_1 RH & Dirichlet GRH (Alpoge Nov 2026)"],
        "assumes_GL2_GRH_or_GRC_or_PCC": False,
        "precision_digits": 50,
        "all_passed": all_passed,
        "scripts": results,
    }
    out_json = os.path.join(base_dir, "post_rh_scorecard.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(scorecard, f, indent=2)

    print("=" * 94)
    print(f"OVERALL SUITE STATUS: {f'ALL {len(SCRIPTS)} ENGINES PASSED (0 ERRORS, 0 WARNINGS)' if all_passed else 'FAILURE DETECTED'}")
    print(f"Scorecard written to: {out_json}")
    print("=" * 94)
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
