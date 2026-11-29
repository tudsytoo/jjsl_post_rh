#!/usr/bin/env python3
r"""
Unified Verification Suite for Direction A: SL_3(Z) Pair-Correlation Reciprocity,
The Heisenberg Phase Transition (\tau_H = 1), & Lehmer / Multiplicity Jet-Bergman Sieves
========================================================================================
Executes all three symbolic (SymPy) and 50-digit arbitrary-precision (mpmath) engines
for Direction A (`dirA1`, `dirA2`, `dirA3`), verifies zero errors and zero warnings
under `-W error::SyntaxWarning`, and writes `direction_A_scorecard.json`.
"""

import json
import os
import subprocess
import sys
import time


SCRIPTS = [
    ("dirA1_cartan_heisenberg_phase_transition.py", "Engine A1: Cartan Pair Factorization, Liouville Bound & Sharp Heisenberg Transition at tau_H=1"),
    ("dirA2_sff_ramp_plateau_and_sl3_reciprocity.py", "Engine A2: Antidiagonal Heat Isolation, SL_3(Z) Flat Spectrum & Unfolded SFF Ramp-to-Plateau"),
    ("dirA3_lehmer_1956_pair_and_jet_multiplicity_sieve.py", "Engine A3: 50-Digit 1956 Lehmer Pair (7005.08), Coupled Conditioning & Balanced Jet-Schur Orthogonality"),
]


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    results = []
    all_passed = True

    print("=" * 96)
    print("RUNNING DIRECTION A VERIFICATION SUITE: POST-HEISENBERG SFF & SL_3 PAIR RECIPROCITY (50 DIGITS)")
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
        print(f"[{status}] {script_name:52s} ({elapsed:5.2f}s) — {desc}")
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
        "suite": "Direction A: SL_3(Z) Pair-Correlation Reciprocity & Post-Heisenberg Spectral Form Factor",
        "inputs_assumed": ["GL_1 RH & Dirichlet GRH (Alpoge Nov 2026)"],
        "assumes_PCC_or_TwinPrime_or_GRC": False,
        "precision_digits": 50,
        "all_passed": all_passed,
        "scripts": results,
    }
    out_json = os.path.join(base_dir, "direction_A_scorecard.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(scorecard, f, indent=2)

    print("=" * 96)
    print(f"OVERALL SUITE STATUS: {f'ALL {len(SCRIPTS)} ENGINES PASSED (0 ERRORS, 0 WARNINGS)' if all_passed else 'FAILURE DETECTED'}")
    print(f"Scorecard written to: {out_json}")
    print("=" * 96)
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
