# Working note: a 16×16 wavefront certificate for no-three-in-line

*Alexander Zakharov — Independent Researcher — alexzah@gmail.com — https://alexzah.ru*
*Status: working draft, December 2026. Not the formal manuscript. This is an active, ongoing project (finer/warped wavefronts, fuller formalization, related problems).*

**Not the best known bound.** Prellberg's stronger certificate of 12 December 2026 (*A wavefront certificate for the no-three-in-line problem*, https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate) proves liminf D(n)/n > 1.56400215 with a warped square-root wavefront on a 40×40 mesh and 41×41 nodal clock corrections (342,858,098 boxes, independently reproduced by Will Kirschenman in teorth/optimizationproblems#704). The result below is confined to the unwarped quadratic-wavefront framework.

## What is being bounded

D(n) is the largest set of points of the n×n integer grid with no three on a common line. The classical construction of Hall, Jackson, Sudbery and Wild (1975) gives D(n) ≥ (3/2 − o(1))n. Prellberg (arXiv:2612.12629) recast the construction as a finite "quadratic wavefront" check driven by a symmetric nonnegative integer K×K weight array and, with a 6×6 array, pushed the constant to 1.5050371.

## Idea in one paragraph

The density built from the weight array is piecewise constant on a K×K partition of the unit square, and the quantity that must stay under the wavefront threshold depends convexly on the entries. So larger arrays can be tuned by convex optimization and then checked exactly: the domain is split into boxes recursively, and on every box an interval bound in pure integer arithmetic must clear the threshold.

## Certificate (unwarped quadratic wavefront)

- Array size K = 16, denominator D = 1000, symmetric, entry sum 391025, max entry 3911.
- S(B) = 15641/10240; 207,236 boxes certified.
- J ≤ 11269993699287957 / 3435973836800000 < 3.28.
- Resulting bound: liminf D(n)/n ≥ 1566451108197 / 1024000000000 ≈ 1.529737410 > 1.5297374.

For comparison: 6×6 (Prellberg) gives 1.5050371 and our 12×12 gives 1.5263882. The 16×16 value captures over 99.04% of the gap between 3/2 and the reported ≈1.53002475 unwarped quadratic-wavefront ceiling (Prellberg, arXiv:2612.12629, Section 1).

## How it is checked

1. Lean 4: `ValidPrellbergCertificate` is an exact integer predicate; the 6×6, 12×12 and 16×16 arrays are proven to satisfy it with zero `sorry`, no `native_decide`, standard axioms only. Trust boundary: Lean verifies the problem statement, the classical 2n upper bound and the finite algebraic/rational certificate conditions; the lower bound additionally assumes Prellberg's external Theorem 2 (arXiv:2612.12629) and the J_* box bound checked in Rust/Python.
2. The box evaluator exists three times (Lean Int, Python int, Rust i128) and agrees bit for bit on all depth-0 boxes.
3. Rust runs the full box tree; Python fractions.Fraction re-checks the final rational inequalities.

## Reproduce

```bash
lake build && lake env lean CheckAxioms.lean
.lake/build/bin/verify-wavefront spotcheck
python3 search/verify_exact.py
cargo run --manifest-path search/Cargo.toml --release -- spotcheck
cargo run --manifest-path search/Cargo.toml --release -- verify16
```
