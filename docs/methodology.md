# Poseidon-31 D_reg Characterization: Methodology

## Overview

This repository implements the empirical complexity scaling analysis for
Gröbner basis attacks on Poseidon-31/KoalaBear, submitted to the
Ethereum Foundation Poseidon Initiative Short Term Grants (June 2026).

## The Research Question

The CICO (Constrained Input, Constrained Output) problem: find inputs to
Poseidon such that specific output elements are zero. The complexity of
solving CICO via Gröbner basis (GB) depends on the degree of regularity
D_reg — a quantity that current papers estimate imprecisely.

**We want a formula: D_reg = f(RF, RP, t, d)**

## The Diffusion-Boundary Framework

Poseidon's partial rounds apply the S-box (x^d) to **one element only**
(element 0) out of t=16. The other 15 elements pass through the linear
MDS layer unchanged. This creates a degree asymmetry:

- **Element 0**: accumulates algebraic degree d^RP over RP partial rounds  
- **Elements 1–15**: receive only linear (degree-1) mixing of element 0

This is structurally analogous to the **Keccak Double-Shadow** pattern:
a localized nonlinear chain surrounded by linearly-mixed state elements.
In Keccak, this structure was characterized by measuring the chi survival
probability (5.99%/round). In Poseidon, it corresponds to the partial
round nonlinear fraction 1/t = 1/16.

The D_reg formula should capture this: partial rounds contribute less to
D_reg than full rounds by a factor related to 1/t.

## Measurement Protocol

1. Build polynomial ideal with intermediate S-box variables
2. Run F4 (via SageMath/Singular) — record D_reg = max degree in GB
3. Run basis conversion DRL→LEX (FGLM) — record separately
4. Run root-finding on univariate polynomial — record separately
5. Fit formula to D_reg(RF, RP, t) table

## Feasibility

| RF | RP | t  | Estimate     | Hardware     |
|----|----|----|-------------|--------------|
| 2  | 1–4| 2  | < 1 min     | Laptop       |
| 4  | 1–6| 2  | < 10 min    | Laptop       |
| 4  | 1–8| 4  | < 2 hr      | Server       |
| 6  | 1–6| 4  | < 12 hr     | Cluster      |
| 6  | 1–8| 16 | Days        | Cluster      |

## References

- Poseidon paper: https://eprint.iacr.org/2019/458.pdf  
- Yang et al. (resultant attacks): https://eprint.iacr.org/2024/886  
- Khovratovich poseidon-tools: https://github.com/khovratovich/poseidon-tools  
- EF Poseidon Initiative: https://www.poseidon-initiative.info/
