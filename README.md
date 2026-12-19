# No-three-in-line on a 16 × 16 unwarped quadratic wavefront

**Active research project** · [Alexander Zakharov](https://alexzah.ru) · [Working note and proof](paper/working-draft.md)

For the maximum size $D(n)$ of a subset of the $n\times n$ grid with no three collinear, the array here gives

$$\liminf_{n\to\infty}D(n)/n \ge \frac{1566451108197}{1024000000000} = 1.5297374103486328125 > 1.5297374.$$

This improves the specific **6 × 6** example in [Prellberg, 7 December 2026](https://arxiv.org/abs/2612.12629v1). The [98a catalogue](https://teorth.github.io/optimizationproblems/constants/98a.html) lists larger reported quadratic-wavefront lower bounds, including 1.53002475 and 1.5347854861, with their verification status. [Prellberg's 12 December certificate](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/924e1ab610bad0c7973f0f15dccd039c875fef42) uses a different, warped sweep and gives a bound above 1.56400215.

The comparison with the reported value 1.53002475 measures the fraction of the gap above 1.5 covered by this array (about 99.04%). It gives no upper bound for the method.

## What the computation establishes

| K | D | S(B) | Tested nodes | Exact upper bound J* | Exact scaled mass sS(B) | Accepted leaves | Unresolved | J* rounded up |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 10 | 541/360 | 60,572 | 12678736196647/3865470566400 | 752518557/500000000 | 45,381 | 0 | 3.2799981216 |
| 12 | 100 | 21947/14400 | 145,682 | 1267874197961642/386547056640000 | 2197999094987/1440000000000 | 109,189 | 0 | 3.2799996176 |
| 16 | 1000 | 15641/10240 | 207,236 | 225399873985759140/68719476736000000 | 1566451108197/1024000000000 | 155,338 | 0 | 3.2799998588 |

Node counts include subdivisions. For K = 16 the tree has 51,898 internal nodes, 155,338 accepted leaves and zero unresolved boxes, up to transposition. Each successful Rust replay prints these last two counts and the total tested. The decision threshold 328/100 controls subdivision. The scaling calculation uses the exact measured fraction. Decimal upper bounds in the last column are rounded towards positive infinity at ten decimal places.

- **Lean kernel.** [Basic.lean](No3InLine/Basic.lean) proves the $2n$ upper bound, checker correctness and examples for $n=2,3,4$. [PrellbergCert.lean](No3InLine/PrellbergCert.lean) and [NewRecordCert.lean](No3InLine/NewRecordCert.lean) prove finite integer predicates for the given data. They check matrix properties, row and diagonal sums, rational comparisons using supplied inputs and the scaled mass equality for K = 16. Historical identifiers containing “record” refer to fixed arrays and target comparisons.
- **Executables.** [WavefrontVerifier.lean](No3InLine/WavefrontVerifier.lean) includes a partial recursive program. Its soundness is outside the kernel proofs. [Rust](search/src/main.rs) runs the full multithreaded integer subdivision. [Python](search/verify_exact.py) checks rational inequalities, a lower bound for π, independent data and depth-zero values. With the audit option Python also compares the fresh Lean export, runs Rust and checks its peak, scaled mass, nodes, leaf counts and area. Rust checks the counts top down and Python reconstructs the parent counts bottom up. The optional optimizer uses sequential floating-point AdaGrad on samples. Its estimated scores do not enter the proof.
- **Mathematics.** The [working note](paper/working-draft.md) gives the analytic reduction, the box argument and the application of [Prellberg's external Theorem 2](https://arxiv.org/pdf/2612.12629v1#page=2). The asymptotic conclusion uses these arguments in addition to the verified finite arithmetic.

## Reproduce from the repository root

Use Lean 4.37.1 as pinned, Python 3.9 or later and a current stable Rust toolchain. The following sequence runs the finite checks, regression tests and full comparison. Rust uses eight workers for the published trees. Timings depend on the machine.

~~~sh
lake build
lake env lean CheckAxioms.lean
lake env lean --run CheckVerifier.lean
.lake/build/bin/verify-wavefront selftest
cargo test --manifest-path search/Cargo.toml
python3 -O search/test_verify_exact.py
cargo run --manifest-path search/Cargo.toml --release -- selftest
python3 search/verify_exact.py --audit
~~~

For individual checks, the same programs can be run separately.

~~~sh
.lake/build/bin/verify-wavefront spotcheck
python3 search/verify_exact.py
python3 -O search/verify_exact.py
cargo run --manifest-path search/Cargo.toml --release -- spotcheck
cd search
cargo run --release -- prellberg
cargo run --release -- check12
cargo run --release -- verify16
~~~

The Rust replay modes support a diagnostic depth override. The following three commands should each exit with code 1 and report an incomplete tree without claiming a bound. Run them individually from the repository root.

~~~sh
cargo run --manifest-path search/Cargo.toml --release -- prellberg --max-depth 0
cargo run --manifest-path search/Cargo.toml --release -- check12 --max-depth 0
cargo run --manifest-path search/Cargo.toml --release -- verify16 --max-depth 0
~~~

Both tree implementations require positive dimensions, scales, resolution and threshold, a square symmetric nonnegative matrix and Q divisible by two to the maximum depth. Each split also checks that the current side is even and at least two. Rust rejects zero workers and parameters exceeding its arithmetic range. Failed runs stop early, so unresolved counts on failure cover only the boxes encountered.

The mandatory check12 run uses 328/100 and initial resolution 16. Five subsequent sensitivity runs have separate labels. An incomplete required tree, mismatched peak or invalid input causes a nonzero exit. The reference [C++17 listing](search/six.cpp) reproduces Appendix A for K = 6 with formatting changes.

## Keeping the data in sync

Lean's export mode serializes one case per line into the format of [certificates.txt](search/certificates.txt). The 15 header fields are K, D, Q, initial resolution, maximum depth, then numerator and denominator pairs for the subdivision threshold, J*, s, the lower approximation to π and the target. Row-major weights follow. Rust embeds this file at build time for both spot checks and full runs. Python holds an independent copy. After editing a certificate, rebuild Lean and compare the export before updating any reference data. The audit rejects stale exports. For an independent full executable replay in Lean, the available modes are prellberg, record12 and record16.
