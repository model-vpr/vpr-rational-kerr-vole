# VPR-Rational-Kerr & VOLE-in-the-Head Signature Prototype (`v1.0`)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25161438.svg)](https://doi.org/10.5281/zenodo.25161438)

**VPR-Rational-Kerr** is an optics-inspired Arithmetization-Oriented (AO) permutation and feed-forward one-way function over $\mathbb{F}_Q[i] = \mathbb{F}_Q[X]/(X^2 + 1) \cong \mathbb{F}_{Q^2}$ for the Mersenne prime $Q = 2^{61} - 1 \equiv 3 \pmod 4$, paired with a compact Fiat–Shamir signature scheme built via **VOLE-in-the-Head** over $\mathbb{F}_{Q^3} = \mathbb{F}_Q[Y]/(Y^3 - 5)$.

> *Note:* This repository contains an experimental research prototype intended for cryptanalytic study and reproducibility; it has not undergone formal third-party audit for production deployment.

---

## Key Contributions

* **Algebraic Design (`vpr_core_61.py`):** Translates paired diffraction gratings and Kerr self-phase modulation into an exact permutation combining optimal $4 \times 4$ Cauchy MDS mixing (linear differential branch number $5$) with the rational Cayley–Kerr rotation $v_j \mapsto v_j \frac{1 + i t_j}{1 - i t_j}$ ($t_j = \alpha_j |v_j|^2 + \beta_j$). Because $-1$ is a quadratic non-residue mod $Q$, $1 + t_j^2 \neq 0$ across the entire state space (branchless, zero-exception S-box with symmetric forward/inverse cost).
* **Division-Free R1CS Verification:** Clearing the denominator $(1 - i t_j)$ eliminates divisions in zero-knowledge and yields **three quadratic constraints per slit per round** ($L = 144$ witness elements, $M = 144$ constraints at $n = 4, R = 12$).
* **Compact VOLE-in-the-Head Signature (`vpr_vole_sig.py`):** Achieves **16,336-byte (15.95 KiB)** signatures with **64-byte public keys** (~488-bit secret key via `secrets.randbelow(Q)`), canonical `< Q` field-element parsing, salted GGM commitments, and **Theorem 1** interactive soundness $\varepsilon < 2^{-130.9}$ across arbitrary partitions of the $\tau = 11$ trees.
* **Cryptanalytic & Soundness Evaluation:** Includes F4 Gröbner scaling benchmarks (`msolve` / `Singular`), $\mathbb{F}_{p^2}$ conjugate-basis checks, differential and higher-order derivative scans, and an exhaustive $32{,}768$-challenge verification of partial-tree and partition-based cheating strategies.

---

## Protocol Overview

Round $r \in \{0, \dots, R-1\}$ updates $u^{(r)} \in (\mathbb{F}_Q[i])^4$ via:
1. $v^{(r)} = M_{\text{Cauchy}}(c_r \odot u^{(r)}) + b_r \pmod Q$, with $M_{i,j} = (i + n + j + 1)^{-1} \bmod Q$.
2. $u_j^{(r+1)} = v_j^{(r)} \cdot \dfrac{1 + i\, t_j}{1 - i\, t_j}$, where $t_j = \alpha_{r,j}\,|v_j^{(r)}|^2 + \beta_{r,j} \pmod Q$.
3. **Feed-forward OWF:** $Y = P(k) + k \pmod Q$.

### Fiat–Shamir Schedule (`vpr_vole_sig.py`)

| Step | Message | Derivation |
|---|---|---|
| 1 | `salt`, tree commitments, $d_1,\dots,d_{\tau-1}$, $d_w$ | Prover; hashed into `h1` (with `salt`, message, `pk`) |
| 2 | Consistency vectors $r^{(0..2)} \in \mathbb{F}_{Q^3}^{L+3}$ | `h1`, domain `VPR-FS1-R` |
| 3 | Masked projections $(u_{\text{cons}}^{(s)}, V_{\text{cons}}^{(s)})$ | Prover |
| 4 | Batch weights $\chi \in \mathbb{F}_{Q^3}^{M}$ | `h1b = SHA256("VPR-H1B" \|\| h1 \|\| u_cons \|\| V_cons)`, domain `VPR-FS1-CHI` |
| 5 | QuickSilver check pair $(\tilde A_0, \tilde A_1)$ | Prover |
| 6 | Challenge indices $\mathbf{i} \in \{0,\dots,4095\}^{11}$ ($\Delta$) | `h2 = SHA256("VPR-H2" \|\| h1b \|\| A0 \|\| A1)`, domain `VPR-FS2` |

Deriving $\chi$ after $(u_{\text{cons}}, V_{\text{cons}})$ fixes the consistency-passing challenge set prior to sampling $\chi$, as required by Theorem 1.

---

## Repository Contents

### Core
* **`vpr_core_61.py`** — $\mathbb{F}_Q[i]$ and $\mathbb{F}_{Q^3}$ arithmetic, `VPRRationalKerr61` ($n=4, R=12$, Cauchy MDS), symbolic R1CS builder.
* **`vpr_vole_sig.py`** — VOLE-in-the-Head signature ($\tau=11$, depth 12, 132-bit $\Delta \in \mathbb{F}_{Q^3}$), canonical parsing, key serialization, CLI (`--keygen`, `--sign`, `--verify`, `--kat`, `--challenge`).

### Verification and Analysis
* **`vpr_vole_soundness_toy.py`** — Exhaustive verifier over all $8^5 = 32{,}768$ challenges ($\tau=5, K=8$, fixed seed, $L+3$ consistency) testing five cheating strategies.
* **`vpr_param_study.py`** — Exact univariate rational degree recurrence $e_R = 6(2n+1)^{R-1}-2$ via GCD reduction over $\mathbb{F}_P$, concrete parameter profiles ($R=20, 22$), E2E tests, and algebraic comparison against $x^{17}$ Poseidon-like designs.
* **`vpr_msolve_dim.py`** — Automated `msolve` (F4, `-g 2`) affine variety quotient dimension extractor over $\mathbb{F}_p$, capturing the $\times 69.4$ solution explosion for $n=3$ under Cauchy MDS.
* **`vpr_phase4_attacks.py`** — Conjugate-basis comparison ($\mathbb{F}_p$ vs $\mathbb{F}_{p^2}$), `FWHT_4` vs `Cauchy_MDS_4`, truncated differentials, finite differences ($\Delta^1\text{–}\Delta^6$).
* **`vpr_groebner_bench.py`**, **`vpr_groebner_n4.py`** — Isolated and live-streaming Gröbner/F4 benchmarks (`Singular` and `msolve`).
---

## Measured Results (Pure Python 3.12, Intel Core i7)

| Metric | Value |
|---|---|
| Public / secret key | **64 B / 64 B** (~488-bit unseeded `keygen()`) |
| Signature size | **16,336 B (15.95 KiB)** |
| Sign / verify | **413.5 ms / 356.7 ms** |
| KAT & tamper suite | Empty & 1 MB messages OK; 9/9 signature sections, 4/4 non-canonical (`+Q`) encodings, message, and key rejected (100% PASS) |

Signature breakdown: `d_t` consistency vectors 12,480 B (76.4%), GGM paths and hidden commitments 2,464 B (15.1%), `d_w` 1,152 B, `salt` + `h2` + checks 240 B.

### Concrete Parameter Profiles

| Profile | Slits $n$ | Rounds $R$ | State Bits | 1D Deg-Bits | Constraints $L=M$ | Signature Size | Pure-Python Sign / Verify |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Compact Benchmark (`v1.0`)** | 4 | 12 | 488 | 37.5 | 144 | **16,336 B (15.95 KiB)** | 413.5 ms / 356.7 ms |
| **Full-Degree Profile** | 4 | 20 | 488 | **62.8** (> 61) | 240 | **24,784 B (24.20 KiB)** | 538 ms / 519 ms |
| **Conservative (+Margin) Profile** | 4 | 22 | 488 | **69.2** (> 61) | 264 | **26,896 B (26.27 KiB)** | 601 ms / 588 ms |

*Comparison against power maps:* Over $\mathbb{F}_{2^{61}-1}$, the smallest odd power permutation is $x^{17}$ (requiring 5 multiplications per S-box). At equivalent 488-bit state width, an $x^{17}$ Poseidon-like design requires $L = 378$ constraints (**36.06 KiB**), making our full-degree $R=20$ profile **32.9% smaller** in signature size.

### Analytical Size-Reduction Pathways

| Variant ($n=4$, $R=12$) | Depth / $\tau$ | Size (64-bit) | Size (61-bit packed) |
|---|---|---:|---:|
| Baseline `v1.0` (deg-2 R1CS, `ik` in $w$) | 12 / 11 | 16,336 B | 15,697 B |
| Deeper trees (C/AVX2 target) | 16 / 8 | 12,432 B | 11,961 B |
| Degree-3 QuickSilver (drop `ik`, $L=96$) | 12 / 11 | 12,376 B | 11,930 B |
| Degree-3 + 12-bit `h2` grinding | 12 / 10 | 11,264 B | 10,859 B |
| Degree-3 + depth 16 + BAVC/VSC (est.) | 16 / 8 | ~8.5–9.0 KiB | ~8.0–8.5 KiB |

---

## Cryptanalytic Summary

### F4 (`msolve`, $p=103$, 4 threads) & Conjugate Basis
* **$n=2$, $R=1,2,3$ (FWHT):** $11 \to 153 \to 2{,}099$ complex solutions ($\approx 13.8^R$, vs. $81^R$ generic cubic Bézout); F4 solving degree $3 \to 5 \to 7$; `msolve` wall time `0.00s` $\to$ `0.03s` $\to$ `42.39s` F4 (`86.44s` w/ FGLM, `32,231 x 25,826` peak matrix).
* **$n=4$, $R=1$ (FWHT vs. Cauchy MDS):** `0.056s` (`183` sols) vs. `0.085s` (`195` sols).
* **$n=4$, $R=2$ (16 vars, FWHT):** Reached degree 6 (`30,398 x 55,043` in `19.78s`), entered degree 7 (`117,835 x 167,464`) and exceeded the `300s` timeout.
* **Conjugate basis $(z,\bar z)$ in $\mathbb{F}_{103^2}$:** `5.100s` (`168` polys, deg 5) vs. `1.757s` (`165` polys, deg 5) in $\mathbb{F}_{103}$ — no shortcut observed.
* **Differentials & finite differences (`vpr_phase4_attacks.py`):** $4/4$ active slits from $R=1$, zero measurable intensity correlation ($N=2{,}000$), non-zero $\Delta^1\text{–}\Delta^6$.

### Exhaustive Toy Soundness (`vpr_vole_soundness_toy.py`)

| Strategy ($32{,}768$ challenges) | Consistency pass | Full pass |
|---|---:|---:|
| 0. Honest prover | 32,768 | 32,768 |
| 1. Invalid witness, 2 target $\Delta$ | 32,768 | **2** |
| 2. $\|S\|=1$ (pins $i_1=3$) | 4,096 | **2** |
| 3. $\|S\|=2$ (pins $i_1=3$, $i_2=5$) | 512 | **2** |
| 4. $\|S\|=4$ distinct $\delta_t$ | 8 | **2** |
| 5. $\|S\|=4$ same $\delta$ (pins $i_0=3$) | 4,096 | **2** |

---

## Usage

Core scripts require Python 3.10+ and `numpy`. Algebraic benchmarks additionally require `sagemath-singular` and `msolve` (`sudo apt install msolve`).

```bash
# Core self-test, KAT suite, and toy soundness
python3 vpr_core_61.py
python3 vpr_vole_sig.py --kat
python3 vpr_vole_soundness_toy.py

# Rational degree recurrence, profiles (R=20, 22), and x^17 comparison
python3 vpr_param_study.py
python3 vpr_param_study.py --e2e 4,20

# Multi-slit algebraic quotient dimension scaling (msolve)
python3 vpr_msolve_dim.py --p 103 --cases 2:1,2:2,3:1,3:2 --tmax 300

# Gröbner and differential checks
python3 vpr_phase4_attacks.py
python3 vpr_groebner_bench.py --p 103 --rounds 1,2,3 --algos groebner,slimgb,msolve --tmax 120
python3 vpr_groebner_n4.py --p 103 --tmax 300

# CLI signing workflow:
python3 vpr_vole_sig.py --keygen my.sk my.pk
python3 vpr_vole_sig.py --sign my.sk my.pk message.txt --out sig.bin
python3 vpr_vole_sig.py --verify my.pk message.txt sig.bin
```
---


## Open Exploratory Challenge

Generated via `python3 vpr_vole_sig.py --challenge` (`secrets.randbelow(Q)`; matching secret key kept offline, not committed). Challenge goal: find $k' \in \mathbb{F}_Q[i]^4$ with $P(k') + k' = Y$.

```text
1db702d4d7ec1418b5b4882b6468eb01f861fcd1a9779f18d76e7a125b06d108c1952e11541d3819243750925c6ae213d0722c0e7920b40a715c8186ba994a03
```
---

## Scope & Future Work

* **Quantum / QROM scaling:** Theorem 1 gives interactive soundness $\varepsilon < 2^{-130.9}$ with $132$-bit $\Delta$ and 16-byte seeds. Under the standard Fiat–Shamir heuristic (each hash query multiplies the soundness error by the query count), forging costs about $2^{131}$ hash queries, which together with the 128-bit seed and hash sizes targets 128-bit classical security. A formal ROM/QROM proof is left for future work; the Fiat–Shamir and QROM analysis of VOLE-in-the-Head signatures in the FAEST line of work (Baum et al., CRYPTO 2025) provides a framework for it. Full post-quantum Level 1/3/5 parameterization additionally involves expanding $\Delta$ (e.g., to $192$–$256$ bits over $\mathbb{F}_{Q^4}$ or $\mathbb{F}_{Q^5}$) and seeds against Grover-accelerated hash grinding or multi-target attacks, alongside formal HVZK and EUF-CMA proofs.
* **Algebraic & differential analysis:** Establishing asymptotic F4 solving-degree bounds for $R \ge 4$ (accounting for the norm-conservation syzygy $|\tilde{v}_j|^2 = |v_j|^2$ and $\mathbb{F}_{Q^3}$ preimage hardness under Theorem 1), formal differential uniformity bounds for the Cayley–Kerr S-box, and a constant-time C/AVX2 implementation.

---
## Credits and License

Conceptual design and optical/resonance analogy by **Stefka Georgieva** (VPR Research Ltd). Mathematical formalization, Red-Team cryptanalytic scripts, and code review were AI-assisted; all reported results derive directly from running the included scripts.

Released under the **MIT License**.
