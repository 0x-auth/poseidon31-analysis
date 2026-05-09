# poseidon31-analysis

**Empirical D_reg characterization for Poseidon-31/KoalaBear via Diffusion-Boundary Analysis**

> EF Poseidon Initiative — Short Term Grant application, June 2026  
> Applicant: Abhishek Srivastava (github.com/0x-auth)

## What This Is

This repository delivers the empirical complexity scaling analysis for
Gröbner basis (GB) preimage attacks on Poseidon-31/KoalaBear — the specific
deliverable requested by the Ethereum Foundation Poseidon Group (EFPG) in
their 2026 Short Term Grants.

## Structure

```
src/
  poseidon31.py      — KoalaBear permutation (t=16, x^3, circulant MDS)
  cico.py            — CICO problem setup and polynomial degree analysis
  dreg_table.py      — D_reg measurement harness (requires SageMath)
  degree_analysis.py — Structural degree bounds and complexity estimates
tests/
  test_poseidon31.py — Basic correctness tests
data/
  dreg_table.csv     — Empirical D_reg measurements (updated as runs complete)
docs/
  methodology.md     — Detailed methodology and the Diffusion-Boundary framework
```

## Quick Start

```bash
# Run permutation tests
python3 tests/test_poseidon31.py

# Run structural analysis
python3 src/degree_analysis.py

# Run CICO degree measurements (small instances)
python3 src/cico.py

# Run F4 D_reg measurements (requires SageMath)
sage src/dreg_table.py
```

## The Core Hypothesis

Poseidon partial rounds apply x^3 to **1 of 16** state elements.
This creates a degree-localization analogous to the Keccak Double-Shadow:
one high-degree chain (element 0) surrounded by 15 linearly-mixed elements.

The partial round nonlinear fraction is **1/16 = 6.25%** vs 100% for full rounds.

The formula D_reg = f(RF, RP, t) that captures this reduction is the deliverable.

## Field / Parameters

- Prime: p = 2^31 - 2^24 + 1 = 2130706433 (KoalaBear)
- S-box: x^3 (d=3)
- State: t = 16
- MDS: circulant, first row = [2,1,2,3,4,6,7,14,12,9,15,5,3,10,1,8]

## License

MIT
