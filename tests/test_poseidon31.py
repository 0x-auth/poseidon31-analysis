"""Basic tests for Poseidon-31 implementation."""
import sys
sys.path.insert(0, '../src')
from poseidon31 import permutation, round_constants, P, T


def test_deterministic():
    rc = round_constants(6, 6)
    out1 = permutation(list(range(T)), 6, 6, rc)
    out2 = permutation(list(range(T)), 6, 6, rc)
    assert out1 == out2, "Permutation must be deterministic"
    print("PASS: deterministic")


def test_output_in_field():
    rc = round_constants(6, 6)
    out = permutation(list(range(T)), 6, 6, rc)
    assert all(0 <= x < P for x in out), "All outputs must be in GF(p)"
    print("PASS: outputs in GF(p)")


def test_zero_input():
    rc = round_constants(6, 6)
    out = permutation([0]*T, 6, 6, rc)
    assert len(out) == T
    assert out[0] != 0, "Non-trivial output expected for zero input"
    print("PASS: zero input produces non-zero output")


def test_different_rf_rp():
    for RF, RP in [(4, 4), (6, 6), (6, 8)]:
        rc = round_constants(RF, RP)
        out = permutation(list(range(T)), RF, RP, rc)
        assert len(out) == T
        assert all(0 <= x < P for x in out)
    print("PASS: multiple (RF, RP) configurations")


if __name__ == "__main__":
    test_deterministic()
    test_output_in_field()
    test_zero_input()
    test_different_rf_rp()
    print("\nAll tests passed.")
