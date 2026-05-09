"""
D_reg empirical measurement for Poseidon-31 CICO instances.

t=2 measurement: exact degree via finite differences over GF(p).
  For a polynomial f of degree d over GF(p), the d-th finite difference
  is constant (= d! * leading_coeff). So we evaluate at d+1 points and
  take iterated differences to find the exact degree without full interpolation.
  This is O(d) evaluations + O(d^2) differences — fast even for d=3^8=6561.

t=16 structural bounds: variable counts and Macaulay bound (no GB needed on laptop).
  Full F4 runs on cluster are Month 1 deliverable.
"""

import time
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))

from poseidon31 import P, D, T
from cico import variable_count, dreg_macaulay_bound, perm_t2, rc_simple


def measure_dreg_t2(RF, RP, p=32749):
    """
    Measure exact degree of CICO output polynomial for t=2.
    CICO: fix input[0]=0, find degree of output[0] as function of input[1].

    Method: iterated finite differences over GF(p).
    For a degree-d polynomial, the d-th differences are constant (nonzero).
    We evaluate at d+1 points and iterate until constant.
    O(d^2) time, O(d) space.
    """
    expected = D ** (RF + RP)

    if expected + 2 >= p:
        return "overflow", expected

    # Evaluate at exactly expected+2 points (enough to detect degree up to expected)
    evals = [perm_t2(0, x, RF, RP, p)[0] for x in range(expected + 2)]

    diffs = evals[:]
    for d in range(1, expected + 2):
        diffs = [(diffs[i+1] - diffs[i]) % p for i in range(len(diffs) - 1)]
        if all(x == diffs[0] for x in diffs):
            return d, expected

    return expected, expected


def measure_t2_instances():
    results = []
    print(f"\n{'RF':>4} {'RP':>4} | {'D_reg':>8} | {'Bezout_3^(RF+RP)':>16} | {'ratio':>7} | {'time_s':>8}")
    print("-" * 65)

    # Feasible on laptop: RF=2 RP<=3 (~0.01s each), RF=4 RP<=2 (~2s each)
    # RF=4 RP=3 = 2187 pts = ~30s, RF=4 RP=4 = 6561 pts = ~5min → cluster
    configs = [(2,1),(2,2),(2,3),
               (4,1),(4,2),
               (6,1)]

    for RF, RP in configs:
        t0 = time.time()
        actual, expected = measure_dreg_t2(RF, RP, p=32749)
        elapsed = time.time() - t0

        if isinstance(actual, str):
            ratio_str = "N/A"
            ratio_f = None
        else:
            ratio_f = actual / expected if expected > 0 else 0
            ratio_str = f"{ratio_f:.5f}"

        print(f"{RF:>4} {RP:>4} | {str(actual):>8} | {expected:>16,} | {ratio_str:>7} | {elapsed:>8.4f}")

        results.append({
            "RF": RF, "RP": RP, "t": 2,
            "D_reg": actual if not isinstance(actual, str) else "overflow",
            "Bezout_bound": expected,
            "macaulay_bound": "",
            "variable_count": 1,
            "nonlinear_fraction": "",
            "ratio_dreg_bezout": ratio_f,
            "method": "finite_differences_exact",
            "wall_time_s": round(elapsed, 4),
            "peak_mem_mb": "N/A",
            "note": f"t=2 exact via finite differences, GF(32749)"
        })

    return results


def measure_t16_bounds():
    results = []
    print(f"\n{'RF':>4} {'RP':>4} | {'vars':>6} | {'macaulay_bound':>14} | {'nonlin_frac':>11} | {'feasibility'}")
    print("-" * 75)

    for RF in [2, 4, 6]:
        for RP in range(1, 13):
            v = variable_count(RF, RP, 16)
            mb = dreg_macaulay_bound(RF, RP, 16)
            frac = round(1.0 / 16, 4)
            bezout = 3 ** (RF + RP)

            if RF == 2 and RP <= 3:
                note = "cluster:weeks"
            elif RF == 4 and RP <= 6:
                note = "cluster:hours"
            else:
                note = "extrapolate_only"

            print(f"{RF:>4} {RP:>4} | {v:>6} | {mb:>14} | {frac:>11} | {note}")

            results.append({
                "RF": RF, "RP": RP, "t": 16,
                "D_reg": "pending_cluster_F4",
                "Bezout_bound": bezout,
                "macaulay_bound": mb,
                "variable_count": v,
                "nonlinear_fraction": frac,
                "ratio_dreg_bezout": "",
                "method": "structural_bound",
                "wall_time_s": "N/A",
                "peak_mem_mb": "N/A",
                "note": note
            })

    return results


def analyze_scaling(t2_results):
    print("\n--- Degree Localization Analysis ---")
    print("t=2: Bezout bound 3^(RF+RP) — checking if tight")
    valid = [(r["RF"], r["RP"], r["D_reg"], r["Bezout_bound"])
             for r in t2_results if isinstance(r["D_reg"], int)]

    all_tight = True
    for RF, RP, dreg, bezout in valid:
        tight = dreg == bezout
        if not tight:
            all_tight = False
        print(f"  RF={RF} RP={RP}: D_reg={dreg:,}  Bezout={bezout:,}  tight={'YES' if tight else 'NO'}")

    if all_tight:
        print("\nResult: Bezout bound IS TIGHT for t=2 — D_reg = 3^(RF+RP)")
        print("Prediction: t=16 should show D_reg < 3^(RF+RP) due to 1/16 partial-round sparsity")
        print("Reduction factor formula = primary Month 2 deliverable (requires cluster F4)")
    else:
        print("\nResult: Bezout NOT tight for all instances — degree localization observed at t=2")


def write_csv(t2_results, t16_results, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fieldnames = ["RF","RP","t","D_reg","Bezout_bound","macaulay_bound",
                  "variable_count","nonlinear_fraction","ratio_dreg_bezout",
                  "method","wall_time_s","peak_mem_mb","note"]
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(t2_results + t16_results)
    print(f"\nWrote {len(t2_results)+len(t16_results)} rows to {path}")


if __name__ == "__main__":
    print("=" * 65)
    print("Poseidon-31 / KoalaBear — D_reg Empirical Measurement")
    print(f"p = 2^31 - 2^24 + 1 = {P}, d=3, t=2 exact / t=16 structural")
    print("=" * 65)

    print("\n[1] t=2 CICO degree measurements (exact, finite differences)")
    t2_results = measure_t2_instances()

    print("\n[2] t=16 variable counts and structural bounds (cluster F4 pending)")
    t16_results = measure_t16_bounds()

    analyze_scaling(t2_results)

    csv_path = os.path.join(os.path.dirname(__file__), "..", "data", "dreg_table.csv")
    write_csv(t2_results, t16_results, csv_path)
    print("\nDone.")
