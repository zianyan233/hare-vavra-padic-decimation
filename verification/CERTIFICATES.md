# Exact Computational Verification Certificates

- Python: `3.15.2` (stdlib only, exact `int`/`Fraction`, zero floats)
- Elapsed: `0.723` s

## Summary

- **Suite T1 (Eq. (14) phase formula vs exact Perron–Frobenius):** `177` `(graph, j, k)` checks passed (max `k_0 = 11`); empty acyclic graph rejected cleanly.
- **Suite T2 (Small-stride forbidden-word test vs exact PF):** `239` `(graph, j, k)` checks passed; `S_L` forward-invariance and `t ≡ j (mod k)` equivalence verified.
- **Suite T3 (Exact `h_n` cover costs & literal p.247 counterexamples):** `0`-isolated `Z_2` set has `h_n = [2, 2, 3, 3]`; `0 U {3^k}` has `h_n = [2, 2, 2, 2]`; `2 + C_{0,1}` signed costs verified (`[2, 2, 4, 8]`, `[3, 6, 12, 24]`, `[2, 2, 2, 2]`).
- **Suite T4 (Saturated carry & unknown-exponent switch automaton):** `522` carry transitions verified; `4` positive Condition (C) IFS synthesized with exact `Fraction` translations verified mod `p^7`; `2` negative non-self-similar decimations rejected across all sign tuples; isolated-point regression `0 U {3^k}` accepted without `σ=1^N` (`m=[1, None]`) and rejected with `σ=1^N`.
- **Suite T5 (`A_0 + p^L C_D` finite cycle criterion):** `11` cases verified including non-minimal `L`, `p=5` modular-symmetry trap (parameter pairs `{'2': 30, '3': 15, '4': 0}`, distinct subsets `{'2': 3, '3': 3, '4': 0}`, `h_n = {'2': 3, '3': 3}`), and step-2 symmetric `D={1,3}`; all acyclic cases synthesized explicit rational Condition (C) IFS verified mod `p^n`.
- **Suite T6 (Fourier decimation exact identities):** `75` phase-factorization/`p|h` checks, `36` Condition (C) `A_j + pZ_p` checks (incl. `|A_j|=1`), `3390` Remark 6.3 witness character checks, and `δ=0` counterexample verified.

Note: Finite exact checks validate theorems on concrete instances and catch implementation/hypothesis errors; they do not substitute for the general proofs in `PROOF.md` and `paper/main.pdf`.
