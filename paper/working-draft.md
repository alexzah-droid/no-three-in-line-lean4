# A 16 × 16 unwarped quadratic-wavefront certificate for no-three-in-line

*[Alexander Zakharov](https://alexzah.ru) · Working draft · December 2026 · Active research project*

Let $D(n)$ be the largest size of a subset of $\{0,\ldots,n-1\}^2$ with no three collinear. I use [Prellberg's Theorem 2](https://arxiv.org/pdf/2612.12629v1#page=2) and the quadratic order of that paper to obtain

$$\liminf_{n\to\infty}D(n)/n \ge \frac{1566451108197}{1024000000000} > 1.5297374.$$

This improves the 6 × 6 example in that paper. The [98a catalogue](https://teorth.github.io/optimizationproblems/constants/98a.html) lists 1.53002475 and 1.5347854861 as other reported lower bounds for the same order. Neither value supplies an upper bound on this method. [Prellberg's later 40 × 40 construction](https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate/tree/924e1ab610bad0c7973f0f15dccd039c875fef42) uses a warped order and gives a stronger bound above 1.56400215. This note does not improve that bound. Its only claim is a sharper bound within the unwarped quadratic order, replacing the 6 × 6 example of version 1 of Prellberg's paper. The two catalogue values and the later warped 40 × 40 construction were not recomputed here.

## Construction and comparison

The classical Hall–Jackson–Sudbery–Wild construction gives the asymptotic coefficient $3/2$ (see [Prellberg, §1](https://arxiv.org/pdf/2612.12629v1#page=1)). The scaled masses for the $6\times6$ and $12\times12$ examples here are $752518557/500000000$ and $2197999094987/1440000000000$. The $16\times16$ array covers about 99.04% of the difference from $3/2$ to the reported 1.53002475.

For fixed $p$ and a fixed order, each earlier-line integral is linear in the weights. Integrating its square makes $J(p)$ convex. A sequential floating-point AdaGrad search can suggest candidates. The certificate uses the final integer array and a separate exact replay.

## Reduction to a fixed array

Use the [16 × 16 integer array B](../No3InLine/NewRecordCert.lean) with $K=16$, $D=1000$, and $s=100150317/10^8$. On $[0,1)^2$ put $\rho(x,y)=B_{\lfloor Kx\rfloor,\lfloor Ky\rfloor}/D$ with zero-based indices, and set it to zero elsewhere. The array is symmetric and nonnegative. It has entry sum 391025 and largest entry 3911. Thus

$$S(B)=\int\rho=\frac{15641}{10240},\qquad \rho_{\max}=\frac{3911}{1000}.$$

Give the grid site with centre $p=((i+1/2)/n,(j+1/2)/n)$ mass $m_p=s\rho(p)/n$. Omit zero masses and visit the remaining sites in decreasing squared distance from $c=(1,1)$, breaking ties lexicographically in advance. The maximum mass is at most $s\rho_{\max}/n$. Each cell has $n^2/K^2+O(n)$ sites, so the total mass is $nsS(B)+O(1)$.

For an ordered site $v$ and a grid line $L$ write
$$A_L=\sum_{i\in L}m_i,\qquad
R_v=\sum_{\substack{j<i<v\\ j,i,v\text{ collinear}}}m_jm_i.$$

Theorem 2 requires one fixed $0<\varepsilon<1/4$ such that, uniformly for large $n$, $A_L\le 2-\varepsilon$ and $R_v\le(1-2\varepsilon)\log n$. For any fixed array, the constants implicit in the estimates below can depend on the array, K, D and s. They are independent of the site, line and n. The two estimates adapt [§§4–5 of the paper](https://arxiv.org/pdf/2612.12629v1#page=5) to this new fixed array. The numerical bound in its Lemma 5 applies only to its own array.

### Line loads

For a primitive integer direction $e$ put $h=\|e\|_\infty$. Consecutive sites on the line are spaced by $1/n$ in the parameter $t$ of $p+te$. The number of constant pieces of the integrand is bounded in terms of K, including lines on cell boundaries by the half-open convention. Therefore
$$A_L=s\int_{\mathbb R}\rho(p+te)\,dt+O(1/n)$$
uniformly. The interval inside the square has length at most $1/h$. For $h\ge2$ the leading term is at most $s\rho_{\max}/2=1.958439448935$.

For $h=1$ the largest row, column, diagonal and antidiagonal sums are 31919, 31919, 17100 and 28550. In each diagonal family the projected lengths depend affinely on the intercept between successive offsets through vertices, continuously up to those endpoints. At such offsets they give the corresponding diagonal sums divided by $KD$. Axial loads are constant on the half-open strips. Consequently $A_1(B)=31919/16000$ and $sA_1(B)=1.997936230201875$. Take $H=4$ for the short-line rule in the proof of Theorem 2. At $h>H$, the discrete load is at most $s\rho_{\max}(1/5+1/n)=0.783375779574+O(1/n)$.

### Earlier pairs

For $\|w\|_\infty=1$ let
$$f_p(w)=\int_{\mathbb R}\rho(p+tw)\,\mathbf{1}_{\{|p+tw-c|\ge |p-c|\}}\,dt,\qquad
J(p)=\int_{-1}^1\left(f_p((1,u))^2+f_p((u,1))^2\right)\,du.$$

The mass preceding $p$ on the line of direction $e$ is at most $sf_p(e/h)/h+O(1/n)$. The circle adds at most two cuts, and ties affect at most two sites on the line. The sum over unordered pairs on that line is at most half the square of its preceding mass. With $O(h)$ directions of each height, the errors from squaring sum to $O(\sum_{h\le n}h(1/(hn)+1/n^2))=O(1)$.

Here is the uniformity argument for the coefficient in equation (11). For either squared function $g(u)$ in $J$, the variation on $[-1,1]$ is bounded independently of $p$. Indeed for fixed $t\ne0$ the moving point crosses $O(K)$ cell edges and the circle at most twice. Along an edge the half-open convention uses one strip. The integrand at $t=0$ is constant, and $|t|>1$ contributes nothing. Integrating the variation bound in $t$, then using boundedness to square, gives the claim. Hence $\sum_{|a|\le j}g(a/j)=j\int_{-1}^1g+O(1)$ by the endpoint rule. Inserting the Möbius divisor sum for coprimality and putting $h=\ell j$, $b=\ell a$ gives

$$\sum_{h\le n}\frac1{h^2}\sum_{\substack{|b|\le h\\(b,h)=1}}g(b/h)
=\sum_{\ell\le n}\frac{\mu(\ell)}{\ell^2}
\sum_{j\le n/\ell}\left(\frac1j\int_{-1}^1 g+O(j^{-2})\right)
=\frac{\log n}{\zeta(2)}\int_{-1}^1 g+O(1).$$

The final error is uniform since $\sum_\ell(1+\log\ell)/\ell^2$ converges. Directions $(h,b)$ and $(b,h)$ together cover the unoriented lines. Duplicated diagonals cost $O(1)$. The pair factor gives $1/(2\zeta(2))=3/\pi^2$, hence

$$R_v\le\frac{3s^2}{\pi^2}J(p)\log n+O(1).$$

## Bounding J on the whole square

Dilate to side $M=KQ$, $Q=16384$, using integer heights. This multiplies $f_p$ by $DM$. Transpose axes by symmetry and reflect the point, corner and array together for each of the two opposite rays. For a closed box $[X,X+d]\times[Y,Y+d]$ in one cell closure and slope $a/N<m<b/N$, $b=a+1$, the contributing ray starts, up to a singleton, at

$$x+\frac{2[(c_x-x)+m(c_y-y)]_+}{1+m^2}.$$

A lower bound uses $X$ outside the fraction, $X+d,Y+d$ inside and $b/N$ in the denominator. The numerator uses $a/N$ for $c_y=M$ and $b/N$ for $c_y=0$. Round down. Extending an integral of nonnegative heights to this start is safe. Extend the initial row downwards, then express the height by signed jumps at successive horizontal edges including the final drop to zero. For the crossing at height $jQ$, the abscissa lies between

$$X+\frac{N(jQ-Y-d)}{b}\quad\text{and}\quad X+d+\frac{N(jQ-Y)}{a}.$$

In each vertical strip the remaining width decreases with the clipped abscissa. Use the floor of the lower limit for a positive jump and the ceiling of the upper limit for a negative jump. At $a=0$ replace the infinite upper limit by $M$ before clipping. All numerators being divided are nonnegative since $jQ\ge Y+d$ at subsequent edges. Cell boundaries have length zero on nonaxial rays, and slope endpoints have measure zero in J.

Cap the sum for opposite rays by $3911M$ using the chord projection. Sum the squared bounds for two axes, two signs and all N intervals to obtain V. Then $J(p)\le V/(D^2M^2N)$ everywhere on the box. Start with whole cells and $N=16$. If $100V>328D^2M^2N$, bisect both coordinates and double N. All divisions by two are exact through depth 8. The closed children cover their parent. Since $X,Y$ are multiples of d, $X>Y$ implies $X\ge Y+d$, and its transpose covers the omitted part by $J(x,y)=J(y,x)$. Diagonal boxes are retained.

The [Rust replay](../search/src/main.rs) tests 207236 nodes, accepts 155338 leaves and leaves zero unresolved. The maximum of $\lceil V/N\rceil$ over accepted leaves is 225399873985759140. Consequently

$$J(p)\le J_*=\frac{225399873985759140}{68719476736000000}
=\frac{11269993699287957}{3435973836800000}\le 3.2799998588 < 3.28.$$

The measured numerator matters. Replacing this fraction by the subdivision threshold 3.28 loses the required strict inequality for the chosen s.

## Strict margins and conclusion

Set $\pi_{\rm lo}=314159265/10^8$. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by the tangent addition formula with the angle in the first quadrant. Truncating the alternating series after eight terms and three terms respectively gives a lower bound greater than $\pi_{\rm lo}$. The rational calculation gives

$$\pi_{\rm lo}^2-3s^2J_*=
\frac{6334418582252709005367081}{34359738368000000000000000000000}>0,\qquad
1-\frac{3s^2J_*}{\pi_{\rm lo}^2}>1.86\cdot10^{-8}.$$

Choose $\varepsilon=10^{-9}$. The strict margins absorb the uniform errors for all sufficiently large n in both inequalities and give $A_L\le1-\varepsilon$ for $h>4$. Theorem 2 yields expected size $nsS(B)-o(n)$ for a legal set. Some outcome attains at least that expectation. Dividing by n and taking the lower limit gives the stated fraction, which exceeds 1.5297374 by $10597/1024000000000$.

## Verification boundary and reproduction

**Audit status.** A single reviewer audited [commit 8ef8e41](https://github.com/alexzah-droid/no-three-in-line-lean4/tree/8ef8e41754cb57464f7aa07495011b0e94942e43) of `main` (19 December 2026) and gave GO with 0 critical, 0 major and 0 minor findings. All eight findings on the first version are closed. The verdict covers the computational justification for this one array. It is not an independent mathematical review of the analytic reduction in this note. The probabilistic proof of Prellberg's Theorem 2 was not re-verified, and the two catalogue values and the later warped 40 × 40 construction were not recomputed. The audit did recompute Prellberg's original 6 × 6 certificate. The audit report is [REPORT.md](../REPORT.md). Up to main at 648801b, later commits change only that report.

**Inside Lean.** The kernel proves the finite matrix and rational predicates with supplied values of J* and the rational approximation to π (sum 391025, largest entry 3911, strict rational inequalities, and the scaled mass equality). The exact margin, the relative margin above 1.86·10⁻⁸ and the choice ε = 10⁻⁹ are established outside the kernel. The Lean program `verifyBoxes` is a `partial def`; its correctness for the integral is not proved by the kernel. The audit did not run a full tree traversal in Lean.

**Outside Lean.** The executable tree and its interpretation as an integral bound, the comparison with π, the analytic reduction to a fixed array and Theorem 2 are external to the kernel proofs. Python checks the finite inputs and rational margins independently. The full trees were run in Rust (twice for 16 × 16) and recounted by a separate sequential C++17 program that does not call the project's evaluators. The two agree on the exact peak and on the node, leaf and diagonal-leaf counts at every depth:

| K | Nodes | Accepted leaves | Unresolved | Peak / D²M² |
|---:|---:|---:|---:|---:|
| 6 | 60572 | 45381 | 0 | 12678736196647/3865470566400 |
| 12 | 145682 | 109189 | 0 | 1267874197961642/386547056640000 |
| 16 | 207236 | 155338 | 0 | 225399873985759140/68719476736000000 |

Five extra 12 × 12 runs with other thresholds and starting resolutions also closed with zero unresolved boxes. They test sensitivity to parameters and are not part of the proof. The C++ area check gives 38654705664/38654705664 for K = 6 and 12 and 68719476736/68719476736 for K = 16. The 6 × 6 and 12 × 12 trees are controls. The claimed bound uses only the 16 × 16 array.

The [README](../README.md) describes the automated comparison and regression tests. To replay from a clean clone, check out commit `8ef8e41754cb57464f7aa07495011b0e94942e43` and run:

~~~sh
lake build && lake env lean CheckAxioms.lean
.lake/build/bin/verify-wavefront selftest
.lake/build/bin/verify-wavefront spotcheck
python3 -O search/verify_exact.py
python3 search/verify_exact.py --audit
cargo run --manifest-path search/Cargo.toml --release -- selftest
cargo run --manifest-path search/Cargo.toml --release -- spotcheck
cargo run --manifest-path search/Cargo.toml --release -- verify16
~~~

Not claimed here: the separate conditional mod-17 calculations in another project are not part of this note and are not used by it.
