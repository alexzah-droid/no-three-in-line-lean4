# No-Three-in-Line: Lean 4 Formalization & an Unwarped Quadratic-Wavefront Certificate (`1.5297374`)

> **Status: active, ongoing research & formalization project.** Work continues on finer and warped wavefronts, fuller Lean formalization (including the external Theorem 2), and related no-three-in-line problems. Results and text here may change.

> **Note on the state of the art.** This repository does **not** hold the best known lower bound. Thomas Prellberg's stronger certificate of 12 December 2026 — *A wavefront certificate for the no-three-in-line problem*, https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate — proves $\liminf D(n)/n > 1.56400215$ using a warped square-root wavefront on a $40\times 40$ mesh with $41\times 41$ nodal clock corrections (342,858,098 boxes, independently reproduced by Will Kirschenman in `teorth/optimizationproblems#704`; see also the [Optimization Problems catalog entry 98a](https://teorth.github.io/optimizationproblems/constants/98a.html)).

This repository contains a Lean 4 formalization, an exact Python `fractions.Fraction` verifier, a multi-threaded Rust exact `i128` box-subdivision verifier (plus a separate single-threaded `f64` heuristic optimizer not used in certification), and a working technical note. Within the **unwarped quadratic-wavefront** framework, it improves Thomas Prellberg's 7 December 2026 $6\times 6$ construction ([arXiv:2612.12629v1](https://arxiv.org/abs/2612.12629v1), `> 1.5050371`) to

$$\liminf_{n\to\infty}\frac{D(n)}{n} \ge \frac{1566451108197}{1024000000000} = 1.5297374103486328125 > 1.5297374,$$

capturing over 99.04% of the gap between $3/2$ and the reported numerical lower bound `1.53002475` noted in Prellberg §1 (attributed to `radon_spectrist`, which is a reported lower bound rather than a proven upper bound of the quadratic-wavefront method).

---

## Trust Boundary / Границы доверия

1. **Lean 4 kernel (unconditional, 0 `sorry`, standard axioms only):** proves the grid/collinearity definitions, the classical $2n$ upper bound (`noThreeInLine_card_le_two_mul`), the decidable checker soundness, and the finite integer/rational predicates `ValidPrellbergCertificate` for all three matrices. In `ValidPrellbergCertificate`, `jNum/jDen` and `piLoNum/piLoDen` are finite rational parameters — neither $J(p)$ nor $\pi$ is defined inside the Lean kernel.
2. **Executable integer/rational verifiers:** the full box-subdivision bound $J(p) \le J_*$ is certified in exact integer arithmetic by the multi-threaded Rust `i128` verifier (`search/src/main.rs`), mirrored by the arbitrary-precision Lean 4 executable (`No3InLine/WavefrontVerifier.lean`, `Main.lean`), and re-checked in exact rationals by `search/verify_exact.py` (which enforces all checks without `assert`, so `python3 -O` cannot bypass them). All three implementations agree bit-for-bit on all depth-0 boxes and enforce strict input validation (rejecting odd/$d<2$ subdivisions, asymmetric matrices, and zero parameters/threads).
3. **External mathematics (on paper):** $\pi_{\mathrm{lo}} = 3.14159265 < \pi$, soundness of the Appendix A interval bound, the discrete-to-continuous transfer of eq. (11) to arbitrary fixed $K, D$ (sketched in `paper/working-draft.md`), and Prellberg's probabilistic Theorem 2 ([arXiv:2612.12629v1](https://arxiv.org/abs/2612.12629v1)).

---

## Summary of Certified Bounds / Сводка сертифицированных оценок

All decimal values of $J_*$ below are **rounded up** to 10 decimal places so they remain valid upper bounds; exact fractions are given alongside.

| Matrix | $K$ | $D$ | Exact $S(B)$ | Tested Nodes | Accepted Leaves | Unresolved | Exact $J_*$ (rounded-up upper bound) | Exact $s \cdot S(B)$ | Certified Bound |
|---|---:|---:|---|---:|---:|---:|---|---|---:|
| Prellberg (`arXiv:2612.12629v1`) | 6 | 10 | $541/360$ | 60,572 | 45,381 | 0 | $12678736196647 / 3865470566400$ ($\le 3.2799981216$) | $752518557 / 500000000$ | `> 1.5050371` |
| Intermediate ($12\times 12$) | 12 | 100 | $21947/14400$ | 145,682 | 109,189 | 0 | $633937098980821 / 193273528320000$ ($\le 3.2799996176$) | $2197999094987 / 1440000000000$ | `> 1.5263882` |
| **This work ($16\times 16$)** | **16** | **1000** | **$15641/10240$** | **207,236** | **155,338** | **0** | **$11269993699287957 / 3435973836800000$ ($\le 3.2799998588$)** | **$1566451108197 / 1024000000000$** | **`> 1.5297374`** |

---

Repository: https://github.com/alexzah-droid/no-three-in-line-lean4  
Author: Alexander Zakharov (Independent Researcher, alexzah@gmail.com, https://alexzah.ru)

## Repository Structure / Структура проекта

- `No3InLine/Basic.lean` — formal definitions (`Collinear`, `InGrid`, `ValidConfig`), proof of the classical upper bound `noThreeInLine_card_le_two_mul` ($|\text{pts}| \le 2n$), verified decidable checker `checkNoThreeInLine_sound`, and verified $2n$-point examples for $n = 2, 3, 4$.
- `No3InLine/WavefrontVerifier.lean` — exact integer predicate `ValidPrellbergCertificate` plus arbitrary-precision Lean 4 implementations of `rayExact`, `evalBox`, and `verifyBoxes` (with strict input and subdivision guards).
- `No3InLine/PrellbergCert.lean` — kernel-verified finite certificate predicate for Prellberg's $6\times 6$ array (`1.5050371`), under the trust boundary above.
- `No3InLine/NewRecordCert.lean` — kernel-verified finite certificate predicates for our $12\times 12$ (`1.5263882`) and $16\times 16$ (`1.5297374`) arrays (under the same trust boundary), plus formal rational comparisons (identifier names are historical) `new_record_16x16_beats_prellberg` and `new_record_16x16_beats_12x12`.
- `Main.lean` — Lean 4 executable (`spotcheck`, `selftest`, `prellberg`, `record12`, `record16`) checking both numerator and denominator of the peak bound and exiting non-zero on any failure.
- `CheckAxioms.lean` — prints axioms for every main theorem (only standard Lean axioms `[propext, Classical.choice, Quot.sound]`, zero `sorry`, no `native_decide`).
- `search/src/main.rs` — multi-threaded Rust exact `i128` box-subdivision verifier (with strict input validation, exact certificate cross-multiplication, non-zero exit on failure, and `selftest` negative checks) plus a separate single-threaded `f64` heuristic optimizer (`opt`, not used in certification).
- `search/verify_exact.py` — independent exact-rational (`fractions.Fraction`) verifier and depth-0 spotchecker (safe under `python3 -O`).
- `search/six.cpp` — reformatted reference listing adapted from Appendix A of Prellberg ([arXiv:2612.12629v1](https://arxiv.org/abs/2612.12629v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
- `paper/working-draft.md` — working technical note including the discrete-to-continuous transfer for arbitrary fixed $K, D$.

---

## Reproducibility / Воспроизведение результатов

### 1. Lean 4 build, axiom verification & negative self-tests (0 `sorry`, standard axioms only)
```bash
export PATH="$HOME/.elan/bin:$PATH"
lake build
lake env lean CheckAxioms.lean
.lake/build/bin/verify-wavefront selftest
```

### 2. Bit-for-bit triple cross-check of `evalBox` (Lean 4 vs Python `-O` vs Rust)
```bash
.lake/build/bin/verify-wavefront spotcheck
python3 -O search/verify_exact.py
cargo run --manifest-path search/Cargo.toml --release -- spotcheck
cargo run --manifest-path search/Cargo.toml --release -- selftest
```

### 3. Full exact `i128` box-subdivision certification in Rust
```bash
cd search
cargo run --release -- prellberg   # 60,572 tested nodes / 45,381 accepted leaves (~4s on 8-core Intel Xeon)
cargo run --release -- check12     # 145,682 tested nodes / 109,189 accepted leaves (~17s on 8-core Intel Xeon)
cargo run --release -- verify16    # 207,236 tested nodes / 155,338 accepted leaves (~35-65s on 8-core Intel Xeon; ~4 min on slower/fewer-core hosts)
```
