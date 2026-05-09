"""
CICO (Constrained Input, Constrained Output) problem for Poseidon-31.

CICO setup (capacity=1):
  Fix input[0]  = C_in  (capacity input, e.g. 0)
  Fix output[0] = C_out (capacity output, e.g. 0)
  Find input[1..t-1] such that Perm(C_in, input[1..t-1])[0] = C_out

For the bounty targets:
  RF=6, RP=6  ($6k  — CLAIMED April 10)
  RF=6, RP=8  ($10k — OPEN)
  RF=6, RP=10 ($15k — OPEN)

Degree of the CICO polynomial (univariate after elimination):
  t=2: exactly d^(RF+RP) — confirmed by interpolation
  t=16: D_reg < d^(RF+RP) due to partial round sparsity
        exact formula = deliverable of this research
"""

from poseidon31 import permutation, round_constants, P, D, T


def rc_simple(r, i, p, seed=42):
    """Lightweight RC for small-prime testing."""
    return (seed * (r * 100 + i + 1) * 7919) % p


def perm_t2(x0, x1, RF, RP, p, d=3, seed=42):
    """t=2 permutation for fast small-field experiments."""
    s = [x0 % p, x1 % p]
    r = 0
    for _ in range(RF // 2):
        s = [(s[i] + rc_simple(r, i, p, seed)) % p for i in range(2)]
        s = [pow(s[i], d, p) for i in range(2)]
        s = [(2*s[0] + s[1]) % p, (s[0] + 2*s[1]) % p]
        r += 1
    for _ in range(RP):
        s = [(s[i] + rc_simple(r, i, p, seed)) % p for i in range(2)]
        s[0] = pow(s[0], d, p)
        s = [(2*s[0] + s[1]) % p, (s[0] + 2*s[1]) % p]
        r += 1
    for _ in range(RF // 2):
        s = [(s[i] + rc_simple(r, i, p, seed)) % p for i in range(2)]
        s = [pow(s[i], d, p) for i in range(2)]
        s = [(2*s[0] + s[1]) % p, (s[0] + 2*s[1]) % p]
        r += 1
    return s


def cico_degree_t2(RF, RP, p=101):
    """
    Measure actual degree of CICO univariate polynomial for t=2
    via Lagrange interpolation over small GF(p).

    Returns (actual_degree, expected_degree=d^(RF+RP))
    """
    expected = D**(RF + RP)
    n_pts = min(expected + 1, p - 1)

    xs = list(range(1, n_pts + 1))
    ys = [perm_t2(0, x, RF, RP, p)[0] for x in xs]

    if n_pts < expected + 1:
        return (f">{p-2}", expected)

    # Lagrange interpolation
    coeffs = [0] * n_pts
    for i in range(n_pts):
        num = [1]
        den = 1
        for j in range(n_pts):
            if j == i:
                continue
            new_num = [0] * (len(num) + 1)
            for k, c in enumerate(num):
                new_num[k] = (new_num[k] + c) % p
                new_num[k+1] = (new_num[k+1] - c * xs[j]) % p
            num = new_num
            den = (den * (xs[i] - xs[j])) % p
        den_inv = pow(den, p-2, p)
        for k in range(n_pts):
            coeffs[k] = (coeffs[k] + ys[i] * den_inv * num[k]) % p

    # Find actual degree
    for i in range(len(coeffs)-1, -1, -1):
        if coeffs[i] != 0:
            return (i, expected)
    return (0, expected)


def variable_count(RF, RP, t):
    """Count variables in the intermediate-variable polynomial system."""
    n_input_free = t - 1
    n_sbox_full = RF * t
    n_sbox_partial = RP * 1
    return n_input_free + n_sbox_full + n_sbox_partial


def dreg_macaulay_bound(RF, RP, t):
    """
    Macaulay upper bound on D_reg.
    Each degree-3 S-box equation contributes (d-1)=2 to the sum.
    """
    n_eqs_d3 = RF * t + RP * 1
    return 1 + n_eqs_d3 * 2


def nonlinear_fraction(RP, t):
    """
    Fraction of S-box equations that are active per partial round.
    Full round: 1.0 (all t elements)
    Partial round: 1/t (element 0 only)
    """
    return 1.0 / t


if __name__ == "__main__":
    print("CICO degree measurements (t=2, small GF(p)):")
    print(f"{'RF':>4} {'RP':>4} | {'actual':>8} | {'3^(RF+RP)':>10} | {'tight?':>7}")
    print("-" * 50)
    for RF in [2, 4]:
        for RP in range(1, 5):
            actual, expected = cico_degree_t2(RF, RP, p=101)
            tight = "YES" if actual == expected else f"NO({actual})"
            print(f"{RF:>4} {RP:>4} | {str(actual):>8} | {expected:>10,} | {tight:>7}")
        print()

    print("\nVariable counts for t=16 instances (the real target):")
    print(f"{'RF':>4} {'RP':>4} | {'vars':>6} | {'D_reg_bound':>12} | {'1/t nonlin':>10}")
    print("-" * 50)
    for RF, RP in [(6, 6), (6, 8), (6, 10)]:
        v = variable_count(RF, RP, 16)
        b = dreg_macaulay_bound(RF, RP, 16)
        f = nonlinear_fraction(RP, 16)
        print(f"{RF:>4} {RP:>4} | {v:>6} | {b:>12} | {f:>10.4f}")
