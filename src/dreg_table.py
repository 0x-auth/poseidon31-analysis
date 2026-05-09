"""
D_reg measurement via Gröbner basis (requires SageMath + Singular).

Usage: sage dreg_table.py

This script runs F4 GB computation for feasible (RF, RP) instances
and records the degree of regularity, GB size, timing, and memory.

Feasibility:
  RF=2, RP=1..4  — laptop (< 1 min each)
  RF=4, RP=1..6  — server (< 1 hr each)
  RF=6, RP=1..6  — cluster (hours each, funded by grant)

Output: data/dreg_table.csv
"""

# NOTE: This script requires SageMath. Run with: sage dreg_table.py
# Python-only stub included for repo completeness.

import os
import csv
import time

SAGE_AVAILABLE = False
try:
    from sage.all import GF, PolynomialRing, ideal
    SAGE_AVAILABLE = True
except ImportError:
    pass


P = 2130706433  # KoalaBear prime

def build_poseidon_ideal_sage(RF, RP, t_small, p, seed=42):
    """
    Build the Poseidon polynomial ideal in SageMath for F4 computation.
    Uses intermediate S-box variables to keep each equation degree <= 3.

    Variable naming:
      x_i        : free input variables (i = 1..t-1, x_0 = 0 fixed)
      sb_{r}_{i} : S-box output at round r, element i

    Returns: (ring, ideal)
    """
    if not SAGE_AVAILABLE:
        raise RuntimeError("SageMath required. Install via: conda install -c conda-forge sage")

    from sage.all import GF, PolynomialRing, ideal as sage_ideal

    # Build variable list
    var_names = [f"x{i}" for i in range(1, t_small)]
    r = 0
    for _ in range(RF // 2):
        for i in range(t_small):
            var_names.append(f"sb{r}_{i}")
        r += 1
    for _ in range(RP):
        var_names.append(f"sb{r}_0")
        r += 1
    for _ in range(RF // 2):
        for i in range(t_small):
            var_names.append(f"sb{r}_{i}")
        r += 1

    F = GF(p)
    R = PolynomialRing(F, var_names, order='degrevlex')
    v = {name: R(name) for name in var_names}

    def rc_val(round_idx, elem_idx):
        return (seed * (round_idx * 100 + elem_idx + 1) * 7919) % p

    polys = []
    # State at each round as polynomial expressions
    # Initial state: [0, x1, x2, ..., x_{t-1}]
    state = [R(0)] + [v[f"x{i}"] for i in range(1, t_small)]

    MDS2 = [[2, 1], [1, 2]] if t_small == 2 else None

    def mds_apply(s):
        if t_small == 2:
            return [(2*s[0] + s[1]) % p, (s[0] + 2*s[1]) % p]
        # For larger t, use circulant MDS
        from poseidon31 import MDS_ROW
        row = MDS_ROW[:t_small]
        mds = [[row[(j-i) % t_small] for j in range(t_small)] for i in range(t_small)]
        return [sum(mds[i][j] * s[j] for j in range(t_small)) for i in range(t_small)]

    rnd = 0
    # First RF/2 full rounds
    for _ in range(RF // 2):
        state = [s + rc_val(rnd, i) for i, s in enumerate(state)]
        sb_vars = [v[f"sb{rnd}_{i}"] for i in range(t_small)]
        for i in range(t_small):
            # sb = state^3  =>  sb - state^3 = 0
            polys.append(sb_vars[i] - state[i]**3)
        state = mds_apply(sb_vars)
        rnd += 1

    # RP partial rounds
    for _ in range(RP):
        state = [s + rc_val(rnd, i) for i, s in enumerate(state)]
        sb0 = v[f"sb{rnd}_0"]
        polys.append(sb0 - state[0]**3)
        state[0] = sb0
        state = mds_apply(state)
        rnd += 1

    # Last RF/2 full rounds
    for _ in range(RF // 2):
        state = [s + rc_val(rnd, i) for i, s in enumerate(state)]
        sb_vars = [v[f"sb{rnd}_{i}"] for i in range(t_small)]
        for i in range(t_small):
            polys.append(sb_vars[i] - state[i]**3)
        state = mds_apply(sb_vars)
        rnd += 1

    # CICO constraint: output[0] = 0
    polys.append(state[0])

    I = sage_ideal(R, polys)
    return R, I


def measure_dreg(RF, RP, t_small=2, p=P):
    """Run F4 and return D_reg, timing, GB size."""
    if not SAGE_AVAILABLE:
        print("SageMath not available. Returning stub.")
        return None

    R, I = build_poseidon_ideal_sage(RF, RP, t_small, p)
    t0 = time.time()
    # F4 via Singular
    gb = I.groebner_basis(algorithm='libsingular:groebner')
    elapsed = time.time() - t0

    # D_reg = max degree in GB
    d_reg = max(f.degree() for f in gb)
    return {
        'RF': RF, 'RP': RP, 't': t_small,
        'D_reg': d_reg,
        'GB_size': len(gb),
        'time_s': round(elapsed, 2)
    }


def run_table(instances, output_path="data/dreg_table.csv"):
    os.makedirs("data", exist_ok=True)
    results = []
    for RF, RP, t in instances:
        print(f"Running RF={RF}, RP={RP}, t={t}...", end=" ", flush=True)
        result = measure_dreg(RF, RP, t)
        if result:
            results.append(result)
            print(f"D_reg={result['D_reg']}, time={result['time_s']}s")
        else:
            print("skipped (no SageMath)")

    if results:
        with open(output_path, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=results[0].keys())
            writer.writeheader()
            writer.writerows(results)
        print(f"\nSaved to {output_path}")

    return results


# Feasible instances for local runs (laptop/server)
LAPTOP_INSTANCES = [
    (2, 1, 2), (2, 2, 2), (2, 3, 2), (2, 4, 2),
    (4, 1, 2), (4, 2, 2), (4, 3, 2), (4, 4, 2),
]

# Cluster instances (require significant compute, funded by grant)
CLUSTER_INSTANCES = [
    (4, 4, 4), (4, 6, 4), (4, 8, 4),
    (6, 2, 4), (6, 4, 4), (6, 6, 4),
    (6, 4, 8), (6, 6, 8), (6, 8, 8),
    (6, 6, 16), (6, 8, 16),  # full instance targets
]

if __name__ == "__main__":
    print("Poseidon-31 D_reg measurement harness")
    print("Laptop instances (RF=2,4; t=2):")
    run_table(LAPTOP_INSTANCES)
