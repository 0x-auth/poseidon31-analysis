"""
Poseidon-31 / KoalaBear permutation implementation.

Field: GF(p), p = 2^31 - 2^24 + 1 = 2130706433
S-box: x^3 (d=3)
State: t=16
Round structure: RF/2 full | RP partial | RF/2 full
  Full round:    x^3 to all 16 elements, then circulant MDS, then add RC
  Partial round: x^3 to element[0] only, then MDS, then add RC

Reference: https://eprint.iacr.org/2019/458.pdf
           https://github.com/khovratovich/poseidon-tools
"""

import hashlib

# KoalaBear prime
P = 2**31 - 2**24 + 1  # = 2130706433
D = 3                   # S-box degree
T = 16                  # state size

# Plonky3 circulant MDS first row for t=16
MDS_ROW = [2, 1, 2, 3, 4, 6, 7, 14, 12, 9, 15, 5, 3, 10, 1, 8]


def build_mds(t=T, first_row=MDS_ROW):
    return [[first_row[(j - i) % t] for j in range(t)] for i in range(t)]


MDS = build_mds()


def mds_multiply(state, mds=MDS, p=P):
    return [sum(mds[i][j] * state[j] for j in range(len(state))) % p
            for i in range(len(state))]


def round_constants(RF, RP, t=T, p=P, seed=b"poseidon_koalabear_2024"):
    """Deterministic round constants."""
    rc = []
    for r in range(RF + RP):
        row = []
        for i in range(t):
            h = hashlib.sha256(seed + r.to_bytes(4, 'big') + i.to_bytes(4, 'big')).digest()
            row.append(int.from_bytes(h[:4], 'big') % p)
        rc.append(row)
    return rc


def permutation(state, RF, RP, rc=None, mds=MDS, p=P, d=D):
    """
    Poseidon-31 permutation.

    Args:
        state: list of t integers in [0, p)
        RF:    number of full rounds (must be even)
        RP:    number of partial rounds
        rc:    round constants (generated if None)

    Returns:
        list of t integers in [0, p)
    """
    if rc is None:
        rc = round_constants(RF, RP)

    s = [x % p for x in state]
    r = 0

    # First RF/2 full rounds
    for _ in range(RF // 2):
        s = [(s[i] + rc[r][i]) % p for i in range(len(s))]
        s = [pow(x, d, p) for x in s]
        s = mds_multiply(s, mds, p)
        r += 1

    # RP partial rounds (S-box on element 0 only)
    for _ in range(RP):
        s = [(s[i] + rc[r][i]) % p for i in range(len(s))]
        s[0] = pow(s[0], d, p)
        s = mds_multiply(s, mds, p)
        r += 1

    # Last RF/2 full rounds
    for _ in range(RF // 2):
        s = [(s[i] + rc[r][i]) % p for i in range(len(s))]
        s = [pow(x, d, p) for x in s]
        s = mds_multiply(s, mds, p)
        r += 1

    return s


if __name__ == "__main__":
    rc_66 = round_constants(6, 6)
    out = permutation(list(range(T)), 6, 6, rc_66)
    print(f"Poseidon-31 (RF=6, RP=6) test vector:")
    print(f"  input:  {list(range(T))}")
    print(f"  output: {out}")
    print(f"  output[0]: {out[0]}")
