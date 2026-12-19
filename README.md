# No-Three-in-Line: Lean 4 Formalization & Record Lower Bound (`1.5297374`)

This repository contains a self-contained Lean 4 formalization, exact Python `fractions.Fraction` verifier, multi-threaded Rust convex optimizer & interval-arithmetic verifier, and a working technical note improving Thomas Prellberg's December 2026 discrete quadratic-wavefront lower bound (`arXiv:2612.12629`, `1.5050371`) for the No-Three-in-Line problem to:

$$\liminf_{n\to\infty}\frac{D(n)}{n} \ge \frac{1566451108197}{1024000000000} > 1.5297374$$

---

## Summary of Certified Bounds / Сводка сертифицированных оценок

| Matrix | $K$ | $D$ | $S(B)$ | Boxes | Certified $J_*$ | Lower Bound |
|---|---:|---:|---:|---:|---:|---:|
| Prellberg (`arXiv:2612.12629`) | 6 | 10 | $541/360 \approx 1.502778$ | 60,572 | $3.2799981215$ | `> 1.5050371` |
| Intermediate ($12\times 12$) | 12 | 100 | $21947/14400 \approx 1.524097$ | 145,682 | $3.2799996176$ | `> 1.5263882` |
| **New Record ($16\times 16$)** | **16** | **1000** | **$391025/256000 \approx 1.527441$** | **207,236** | **$3.2799998587$** | **`> 1.5297374`** |

---

Repository: https://github.com/alexzah-droid/no-three-in-line-lean4  
Author: Alexander Zakharov (Independent Researcher, alexzah@gmail.com, https://alexzah.ru)

## Repository Structure / Структура проекта

- `No3InLine/Basic.lean` — formal definitions (`Collinear`, `InGrid`, `ValidConfig`), proof of the classical upper bound `noThreeInLine_card_le_two_mul` ($|\text{pts}| \le 2n$), verified decidable checker `checkNoThreeInLine_sound`, and verified $2n$-point examples for $n = 2, 3, 4$.
- `No3InLine/WavefrontVerifier.lean` — exact integer predicate `ValidPrellbergCertificate` plus arbitrary-precision Lean 4 implementations of `rayExact`, `evalBox`, and `verifyBoxes`.
- `No3InLine/PrellbergCert.lean` — kernel-verified matrix, line-mass, and rational wavefront-scaling certificate for Prellberg's $6\times 6$ array (`1.5050371`), conditional on the Rust-certified exact box bound $J(p)\le J_*$ and $\pi_{\mathrm{lo}}<\pi$ (with Theorem 2 of `arXiv:2612.12629` invoked externally).
- `No3InLine/NewRecordCert.lean` — kernel-verified matrix, line-mass, and rational wavefront-scaling certificates for our $12\times 12$ (`1.5263882`) and $16\times 16$ (`1.5297374`) arrays (under the same trust boundary), plus formal comparisons `new_record_16x16_beats_prellberg` and `new_record_16x16_beats_12x12`.
- `CheckAxioms.lean` — prints axioms for every main theorem (only standard Lean axioms `[propext, Classical.choice, Quot.sound]`, zero `sorry`, no `native_decide`).
- `search/src/main.rs` — multi-threaded Rust optimizer and exact `i128` box-subdivision verifier.
- `search/verify_exact.py` — independent exact-rational (`fractions.Fraction`) verifier and depth-0 spotchecker.
- `paper/working-draft.md` — working technical note (the formal manuscript is distributed separately).

---

## Reproducibility / Воспроизведение результатов

### 1. Lean 4 build & axiom verification (0 `sorry`, standard axioms only)
```bash
export PATH="$HOME/.elan/bin:$PATH"
lake build
lake env lean CheckAxioms.lean
```

### 2. Bit-for-bit triple cross-check of `evalBox` (Lean 4 vs Python vs Rust)
```bash
.lake/build/bin/verify-wavefront spotcheck
python3 search/verify_exact.py
cargo run --manifest-path search/Cargo.toml --release -- spotcheck
```

### 3. Full exact `i128` box-subdivision certification in Rust
```bash
cd search
cargo run --release -- prellberg   # reproduces Prellberg's 60,572 boxes bit-for-bit
cargo run --release -- check12     # certifies our 12x12 intermediate record (145,682 boxes)
cargo run --release -- verify16    # certifies our 16x16 record (207,236 boxes, ~35-40s on 8 cores)
```
