# Zero-Idle Depth-5 Weight-5 and Multi-Block Non-CSS Quantum LDPC Codes

[![DOI](https://img.shields.io/badge/DOI-10.6084%2Fm9.figshare.35360629.v1-blue)](https://doi.org/10.6084/m9.figshare.35360629.v1)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

**High-efficiency, low-depth fault-tolerant quantum error-correcting codes discovered via algebraic synthesis, verified by exact SAT/Clifford provers, and benchmarked under calibrated circuit-level depolarizing noise.**

> **Published Preprint (DOI):** [https://doi.org/10.6084/m9.figshare.35360629.v1](https://doi.org/10.6084/m9.figshare.35360629.v1) | **PDF Release:** [v1.0.0](https://github.com/Andyi955/zero-idle-w5-qldpc/releases/tag/v1.0.0) | **Markdown Manuscript:** [PAPER.md](PAPER.md)
>
> **Drop-In Quantum Engineering SDK (`depth5-qec`):** [https://github.com/Andyi955/depth5-qec](https://github.com/Andyi955/depth5-qec) | **Live Interactive Biplanar & Schedule Explorer:** [https://andyi955.github.io/depth5-qec/](https://andyi955.github.io/depth5-qec/)

---

## Key Scientific Discoveries

1. **Analytic Weight-5 `LP-2x2` Family `[[4cL, 2(c-1), L]]` (`[[20L, 8, L]]` & `[[12L, 4, L]]`)**:
   - Breaks the prior 2025–2026 Weight-5 encoding efficiency ceiling ($Q = kd^2/n = 4.29$, BB5 / LLM-BB5) up to **`[[360, 8, 18]]` ($Q = 7.20$, +68%)**, with exact SAT-proven frontier breakthroughs including **`[[60, 4, 8]]`* ($Q = 4.27$)**, **`[[200, 8, 10]]`* ($Q = 4.00$)**, and **`[[220, 8, 11]]`* ($Q = 4.40$)**.
   - Every tested member of this family (`n = 60, 192, 200, 240, 300, 320, 360`) is **Clifford-verified to admit a Zero-Idle Depth-$D=5$ syndrome extraction circuit** (zero idle qubit/ancilla layers, 29% shallower than IBM Gross Code's proven minimum $D=7$, and maximum hook-error weight $\le 2$ vs. $3$).

2. **18x–47x Lower Circuit-Level Logical Error Rate than IBM Gross Code (*Nature* 2024)**:
   - Under calibrated 6-round circuit-level depolarizing noise decoded with Serial BP + OSD-CS (`src/bin/ft_bench.rs`, up to 50,000 shots/point), verified identically against Bravyi et al.'s published 7-round Gross schedule and canonical hook-oriented $Z$/$N$ Surface Code schedules ($d_{\text{circ}} = 7, 11$):
     - At **$p = 0.35\%$–$0.50\%$**: SAT-proven exact `[[200, 8, 10]]`* ($D=5$) beats IBM Gross by **$18.0\times$–$26.7\times$** ($1.65\times 10^{-5}$ vs. $3.57\times 10^{-4}$ / Bravyi exact $3.36\times 10^{-4}$ at $p=0.50\%$) and beats the canonical $d=11$ Surface Code (`1.00e-4`) by **$6.0\times$ at $4.84\times$ lower qubit overhead**.
     - At **$p = 0.40\%$–$0.60\%$**: `[[240, 8, 12]]` ($D=5$) beats IBM Gross by **$34.0\times$–$47.3\times$** ($30.0\times$–$35.3\times$ vs. Bravyi exact) and beats the canonical $d=11$ Surface Code by **$9.3\times$–$10.5\times$ at $4.03\times$ lower qubit overhead** (empirical power-law slope $\alpha = 9.06$ vs. $8.29$ for IBM Gross), while compact 60-qubit `[[60, 4, 8]]`* ($D=5$) beats IBM Gross ($p = 0.60\%$–$0.80\%$) and the canonical $d=7$ Surface Code ($p = 0.50\%$–$0.60\%$, $3.27\times$ lower overhead).
     - At **$p = 0.80\%$**: Monotonic distance suppression across `[[200,8,10]]* -> [[240,8,12]] -> [[360,8,18]]` (**$4.38\times 10^{-4}$, $17.0\times$–$22.1\times$ lower than IBM Gross** and **$4.5\times$ lower than $d=11$ Surface Code**) demonstrates a **circuit-level threshold $p_{\text{th}} > 0.85\%$**.

3. **Unconditionally Commuting Multi-Block Non-CSS Mirror Families (`2B-MB`, `2B-MB-Shift`, `3B-MB`)**:
   - Introduces 2-Block and $m$-Block Hankel-Circulant Mirror constructions that unconditionally satisfy symplectic commutativity over arbitrary finite Abelian groups while avoiding trivial weight-2 kernels.
   - Surpasses the March 2026 Non-CSS Weight-6 Mirror ceiling ($Q = 7.62$) with SAT-verified non-CSS check presentations (`LC_CSS_checks = False`), including **`[[120, 8, 12]]` ($Q = 9.60$, $D=7$)**, **`[[168, 7, 16]]` ($Q = 10.67$, odd $k=7$)**, **`[[216, 8, 18]]` ($Q = 12.00$)**, and **`[[378, 10, 23]]` ($Q = 13.99$, +84%)**.

4. **Hecke-Algebra Coset Lifted Codes (`HC-2BGA`, `HC-SGA`, `HC-LP`) & Non-Abelian Codes**:
   - Generalizes two-block and lifted-product codes to non-normal subgroup coset spaces $G/H$ via right-acting Hecke-algebra intertwiners, yielding Weight-5 `[[180, 4, 15]]` ($Q=5.00$, $S_3\times\mathbb{Z}_{30}/H_2$) and Non-Abelian Weight-5/6 champions `[[240, 4, 18]]` ($S_4\times\mathbb{Z}_5$), `[[360, 6, 19]]` ($\mathrm{Dic}_3\times\mathbb{Z}_{15}$), `[[360, 12, 22]]`, and `[[378, 24, 16]]` ($Q=16.25$).

---

## Repository Structure

```text
.
├── PAPER.md                     # Full publication-ready research manuscript
├── README.md                    # Reproduction guide (this file)
├── Cargo.toml                   # Native Rust engine (32-thread bit-parallel GF(2) & FT simulator)
├── src/
│   ├── bitset.rs                # 384-qubit bit-parallel symplectic GF(2) engine + Stern ISD
│   ├── groups.rs                # 230+ Abelian and Non-Abelian finite groups
│   ├── constructions.rs         # 2B-MB, Mirror, AT-Mirror, SGA, NA-2BGA, Lifted Products
│   ├── v2_search.rs             # Coset orbits, 2B-MB-Shift, 3B-MB Hankel-Circulant, LP-2x2x2
│   ├── v3_hecke_div.rs          # Hecke-algebra coset codes, divisor enumeration, surgical blitz
│   ├── main.rs                  # Discovery CLI (--selftest, --sweep-w5/w6, --v3-w5/w6, --blitz)
│   └── bin/ft_bench.rs          # Calibrated multi-round circuit-level noise + Serial BP-OSD-CS
├── scripts/
│   ├── certify_exact.py         # Independent GF(2) + HiGHS MILP exact verifier
│   ├── certify_sat.py           # Symmetry-broken Glucose42 SAT distance certifier
│   ├── prove_theorem.py         # CaDiCaL195 exact theorem prover with orbit symmetry breaking
│   ├── prove_bounds.py          # Progressive SAT lower-bound & exact prover for headline codes
│   ├── check_non_css.py         # Exact SAT 2-coloring prover for local-Clifford CSS equivalence
│   ├── find_schedule_fast.py    # Exact FT syndrome extraction circuit synthesizer + Clifford verifier
│   ├── export_baselines.py      # Rotated Surface Code and IBM Gross / Half-Gross exporters
│   └── make_figures.py          # Generates Figures 1–3 from raw benchmark and discovery data
└── results/
    ├── w5_sweep1/, w5_v2/, w5_v3/, blitz/   # Exported Weight-5 code JSONs & SAT certificates
    ├── w6_sweep1/, w6_v2/, w6_v3/           # Exported Weight-6 code JSONs
    ├── baselines/                           # Surface [[49,1,7]], [[121,1,11]], IBM Gross/Half-Gross
    ├── circuits/                            # 14 Clifford-verified syndrome extraction circuits
    ├── certificates/                        # SAT lower-bound and exact proof outputs
    ├── benchmarks/final_ft_bench.txt        # Raw 10-code 6-round Serial BP-OSD-CS Monte Carlo logs
    └── figures/                             # Publication figures (PNG, 240 DPI)
```

---

## Reproducing All Results

### Quick One-Command Verification (All 6 Theorems in ~15 Seconds)
```bash
python scripts/verify_all.py
```

### Prerequisites
- **Rust** (`rustc >= 1.80`, `cargo`)
- **Python 3.11+** with `numpy`, `scipy`, `python-sat` (for SAT verification) and `matplotlib` (for figures)

### 1. Build & Self-Test the Native Discovery Engine
```bash
cargo build --release
./target/release/qldpc_discover --selftest
```
This validates bit-parallel symplectic rank, commutativity, ISD, and algebraic constructions against Laflamme `[[5,1,3]]`, IBM Half-Gross `[[72,12,6]]`, and IBM Gross `[[144,12,12]]`.

### 2. Reproduce Exact SAT Distance Proofs & Non-CSS Certificates
```bash
# Independently verify Theorem 1 (Cyclotomic Determinant Law) & Theorem 2 (Universal Zero-Idle Depth-5 Schedule)
python scripts/verify_cyclotomic_theorem.py
python scripts/verify_depth5_theorem.py

# Prove exact distances and lower bounds on headline Weight-5 and Weight-6 codes
python scripts/prove_theorem.py results/w5_sweep1/w5_rank18_2B-MB_Z5xZ6_n60_k4_d8.json 30
python scripts/prove_theorem.py results/w5_sweep1/w5_rank40_LP-2x2_Z50_n200_k8_d10.json 60
python scripts/prove_bounds.py

# Verify local-Clifford non-CSS check presentation (LC_CSS_checks = False)
python scripts/check_non_css.py results/w6_sweep1/w6_rank14_2B-MB_Z2xZ2xZ15_n120_k8_d12.json
python scripts/check_non_css.py results/w6_v3/v3w6_rank15_3B-MB_Z7xZ18_n378_k10_d23.json
```

### 3. Synthesize & Clifford-Verify Minimum-Depth Circuits
```bash
python scripts/find_schedule_fast.py
```
Verifies that IBM Gross `[[144,12,12]]` requires depth $D=7$ ($D=6$ is proven UNSAT) while our Weight-5 `LP-2x2` codes achieve exact Zero-Idle Depth $D=5$, checking every circuit via full Pauli propagation.

### 4. Re-Run the Circuit-Level Depolarizing Noise Benchmark
```bash
./target/release/ft_bench results/circuits/ibm_gross_144_12_12.json circuit 6 2500 0.005,0.006,0.007,0.008
./target/release/ft_bench results/circuits/w5_200_8_10.json         circuit 6 2500 0.005,0.006,0.007,0.008
./target/release/ft_bench results/circuits/w5_240_8_12.json         circuit 6 1500 0.005,0.006,0.007,0.008
./target/release/ft_bench results/circuits/w5_360_8_18.json         circuit 6  800 0.005,0.006,0.007,0.008
```

### 5. Independently Verify Biplanarity (Theorem 5) & Fold-Transversal $\mathrm{SL}(2,\mathbb{F}_{2^{c-1}})$ Gates (Theorem 6)
```bash
python scripts/verify_biplanar_and_fold_cz.py
```

### 6. Regenerate Publication Figures (PNG + arXiv Vector PDF)
```bash
python scripts/make_arxiv_figures.py
```

---

## License & Citation
All code, verified parity-check matrices, syndrome extraction circuits, and benchmark logs are released for open scientific verification and downstream quantum hardware research.
