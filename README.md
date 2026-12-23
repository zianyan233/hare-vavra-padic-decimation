# Decimation, Maximal Dimension, and Self-Similarity of $p$-adic Path Sets

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25557614.svg)](https://doi.org/10.5281/zenodo.25557614)
[![License: All Rights Reserved + No Claude](https://img.shields.io/badge/License-All%20Rights%20Reserved%20%2B%20No%20Claude-red)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0002--0915--1481-A6CE39)](https://orcid.org/0009-0002-0915-1481)

**Author:** Yuanhongde Wang (ORCID: [0009-0002-0915-1481](https://orcid.org/0009-0002-0915-1481))  
**Paper PDF:** [`paper/main.pdf`](paper/main.pdf) · **LaTeX Source:** [`paper/main.tex`](paper/main.tex) · **Standalone Proof:** [`PROOF.md`](PROOF.md) · **中文说明:** [`paper/CHINESE_EXPLANATION.md`](paper/CHINESE_EXPLANATION.md)

## Summary of Results

This repository studies the two unnumbered open decimation questions in Section~8 (pp. 284–285) of Kevin George Hare and Tomáš Vávra, *Self-similar sets and self-similar measures in the $p$-adics*, *Journal of Fractal Geometry* **11** (2024), 247–287 (DOI: [10.4171/JFG/154](https://doi.org/10.4171/JFG/154)):

1. **Maximal decimation dimension (Q1):** Under what more general conditions does the arithmetic decimation $\psi_{j,k}(K)$ of a $p$-adic path set fractal achieve maximal Hausdorff dimension?
2. **Self-similarity under decimation (Q2):** Under what conditions is the decimation $\psi_{j,k}(K)$ of a $p$-adic self-similar set again a $p$-adic self-similar set?

All results are proved in a self-contained 17-page manuscript ([`paper/main.pdf`](paper/main.pdf)) and summarized below:

| Result | Statement |
|---|---|
| **Theorem 3.1** (Exact phase formula) | Complete resolution of (Q1) for every nonempty $p$-adic path set fractal presented by an accessible finite NDFA $G$: exact phase-class formula for $\dim_{\mathrm{H},p} \psi_{j,k}(K)$ valid for all $j \ge 0$ and all $k \ge k_0(G)$ (independent of $j$), removing the coprime return-length assumption of Hare–Vávra Theorem 7.1. |
| **Theorem 3.4** (Small-stride maximality) | Finite forbidden-word / subset-construction test deciding maximality of $\dim_{\mathrm{H},p} \psi_{j,k}(K)$ at every fixed $j \ge 0$ and $k \ge 1$. |
| **Theorem 4.1 & Remark 4.2** (Quotient boundedness) | Distinguishes Hare–Vávra's literal p. 247 contractions (allowing constant maps $a_i = 0$) from injective linear contractions ($a_i \in p\mathbb{Z}_p \setminus \{0\}$), signed contractions, and condition (C). Characterizes finite-quotient self-similarity by $\sup_n h_n < \infty$ (plus absence of isolated points in the injective case, shown necessary by explicit counterexamples). |
| **Theorem 4.3** (Saturated carry automaton) | For every nonsingleton $p$-adic path set fractal, signed self-similarity with arbitrary $\mathbb{Z}_p$ translations automatically forces rational translations $b_i \in \mathbb{Z}_p \cap \mathbb{Q}$, hence condition (C). |
| **Theorem 4.4 & Remark 4.5** (Fixed-arity decision) | Replaces the fixed clock with permanent activation switches to decide existence of a condition (C) IFS of any prescribed arity $N \ge 2$ with unknown exponents $m_i \ge 1$, requiring a reachable cycle in the all-active stratum $\sigma = 1^N$ (tested against the isolated-point regression $\{0\} \cup \{3^k\}$). |
| **Lemma 5.1 & Theorem 5.3** (Affine rigidity & cycle test) | Exact affine rigidity of homogeneous Cantor sets $C_D$ ($D \subseteq \{0,\dots,p-1\}$, $2 \le |D| < p$) and a complete terminating de Bruijn cycle criterion for $Y = A_0 + p^L C_D$, yielding explicit condition (C) sets with non-self-similar maximal-dimension decimations (Example 5.4) and a $p=5$ modular-symmetry trap (Example 5.5). |
| **Theorem 6.2 & Remark 6.3** (Fourier-decay decimation) | Self-contained finite discrete Fourier inversion proof on $\mathbb{Z}/p^N\mathbb{Z}$: any Borel probability measure $\mu$ on $\mathbb{Z}_p$ with primitive Fourier decay $O(p^{-\delta n})$ ($\delta > 0$) satisfies $\psi_{j,k}(\operatorname{supp}\mu) = A_j + p\mathbb{Z}_p$ with continuous Haar density for all $j \ge 0$ and large $k$, achieving dimension $1$ and condition (C). |

**Scope note:** For (Q2), general decidability of condition (C) when the number of maps $N$ is unbounded remains open; Theorem 4.4 gives a fixed-arity decision procedure (semi-decision in unbounded $N$), and Theorem 5.3 gives a complete finite decision procedure on the eventually homogeneous subclass $A_0 + p^L C_D$.

## Exact Computational Verification (`verification/`)

[`verification/verify_hare_vavra.py`](verification/verify_hare_vavra.py) (Python standard library only, exact `int` and `Fraction` arithmetic, zero floating point, ~0.72 s runtime) independently checks six test suites:

- **Suite T1:** 177 `(graph, j, k)` checks of Theorem 3.1 against exact Perron–Frobenius spectral radii (plus empty acyclic graph rejection).
- **Suite T2:** 239 `(graph, j, k)` checks of the Theorem 3.4 small-stride forbidden-word test against exact Perron–Frobenius.
- **Suite T3:** Exact minimal mod-$p^n$ cover counts $h_n$ and literal p. 247 isolated-point counterexamples (`{0} ∪ (1 + 2Z_2)`, `{0} ∪ {3^k}`).
- **Suite T4:** 522 saturated carry transitions, full unknown-exponent switch automaton (4 positive condition (C) IFS with exact `Fraction` translations verified mod $p^7$, 2 non-self-similar rejections, and the `{0} ∪ {3^k}` $\sigma = 1^N$ regression).
- **Suite T5:** 11 `A_0 + p^L C_D` finite cycle criterion cases, including non-minimal $L$, the $p=5$ modular-symmetry trap (`pairs={2:30, 3:15, 4:0}`, `subsets={2:3, 3:3, 4:0}`, `h_2=h_3=3`), and step-2 symmetric $D = \{1, 3\}$.
- **Suite T6:** 75 phase-factorization / $p \mid h$ checks, 36 condition (C) `A_j + pZ_p` checks, 3,390 Remark 6.3 witness character checks, and the $\delta = 0$ counterexample.

See [`verification/CERTIFICATES.md`](verification/CERTIFICATES.md) and [`verification/certificates.json`](verification/certificates.json).

## Reproduction Commands

### 1. Exact Python Verification
```bash
python3 -B verification/verify_hare_vavra.py
```

### 2. Recompile the LaTeX Manuscript
```bash
cd paper && tectonic -X compile main.tex
```

### 3. Integrity Checksums
```bash
shasum -a 256 -c SHA256SUMS
```

## Transparency & Trust-Boundary Disclosure

- This work was produced with AI-assisted mathematical exploration, proof auditing, LaTeX typesetting, and Python verification scripting.
- The finite exact Python computations corroborate concrete instances and test edge cases; they do not substitute for the general proofs in [`paper/main.pdf`](paper/main.pdf) and [`PROOF.md`](PROOF.md).
- This manuscript has **not** been externally peer reviewed and is **not** formally verified in a proof assistant (Lean 4 / Coq). Corrections and feedback are welcome via GitHub issues.

## License

**All Rights Reserved — No Claude / No Anthropic Exclusion** (`LicenseRef-AllRightsReserved-NoClaude`). See [`LICENSE`](LICENSE). Academic fair citation and independent scholarly verification are permitted; unauthorized copying, modification, redistribution, derivative works, and any Anthropic/Claude or EU DSM Art. 4(3) TDM use are expressly excluded.
