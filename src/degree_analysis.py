"""
Structural degree bound analysis for Poseidon-31 partial rounds.

Key quantities:
  - Naive bound: d^(RF+RP)                    [Bezout, too loose]
  - Macaulay bound: 1 + 2*(RF*t + RP)         [tighter, still loose]
  - D_reg empirical: measured via F4           [exact, deliverable]
  - Partial round nonlinear fraction: 1/t      [the structural handle]

The Diffusion-Boundary Hypothesis:
  D_reg(RF, RP, t) ≈ 1 + 2 * (RF*t + RP) * f(t)
  where f(t) is a correction factor that accounts for partial round
  sparsity. For t=2: f(2)=1 (no correction). For t=16: f(16) < 1.
  Finding f(t) analytically is the research question.
"""

import numpy as np

D = 3   # S-box degree
T = 16  # default state size


def naive_bound(RF, RP):
    return D**(RF + RP)


def macaulay_bound(RF, RP, t=T):
    return 1 + 2 * (RF * t + RP)


def variable_count(RF, RP, t=T):
    return (t - 1) + RF * t + RP


def partial_nonlinear_fraction(t=T):
    return 1.0 / t


def complexity_from_dreg(d_reg, p=2130706433):
    """
    Estimate attack complexity from D_reg.
    F4: O(D_reg^omega) where omega ~ 2.37 (matrix mult exponent)
    Plus basis conversion and root-finding.
    Returns log2 of total field operations.
    """
    log2_p = np.log2(p)
    omega = 2.37
    f4_log2 = omega * np.log2(d_reg) + log2_p
    basisconv_log2 = 3 * np.log2(d_reg)  # FGLM: O(D_reg^3)
    rootfind_log2 = np.log2(d_reg) + np.log2(np.log2(d_reg)) * 2
    total_log2 = np.log2(2**f4_log2 + 2**basisconv_log2 + 2**rootfind_log2)
    return {
        'f4': f4_log2,
        'basis_conv': basisconv_log2,
        'root_find': rootfind_log2,
        'total': total_log2
    }


def print_complexity_table():
    """Print full complexity table for grant deliverable."""
    print(f"{'RF':>4} {'RP':>4} {'t':>4} | "
          f"{'naive_deg':>12} | {'macaulay_D':>10} | "
          f"{'vars':>6} | {'1/t':>6} | {'log2_F4':>9}")
    print("-" * 75)

    for t in [2, 4, 8, 16]:
        for RF, RP in [(2, 2), (4, 4), (6, 6), (6, 8), (6, 10)]:
            nd = naive_bound(RF, RP)
            md = macaulay_bound(RF, RP, t)
            vc = variable_count(RF, RP, t)
            nf = partial_nonlinear_fraction(t)
            cx = complexity_from_dreg(md)
            print(f"{RF:>4} {RP:>4} {t:>4} | "
                  f"{nd:>12,} | {md:>10} | "
                  f"{vc:>6} | {nf:>6.4f} | {cx['f4']:>9.1f}")
        print()


if __name__ == "__main__":
    print("Poseidon-31 Degree Bound Analysis")
    print("="*75)
    print_complexity_table()
    print()
    print("Note: D_reg (empirical, from F4) is the key missing quantity.")
    print("The Macaulay bound is an upper bound; actual D_reg may be lower")
    print("due to partial round sparsity. Measuring this gap is the deliverable.")
