# Working note: a 16×16 unwarped quadratic-wavefront certificate for no-three-in-line

*Alexander Zakharov — Independent Researcher — alexzah@gmail.com — https://alexzah.ru*  
*Status: working draft, December 2026. Not the formal manuscript. This is an active, ongoing project (finer/warped wavefronts, fuller formalization, related problems).*

**Not the best known bound.** Prellberg's stronger certificate of 12 December 2026 (*A wavefront certificate for the no-three-in-line problem*, https://github.com/ThomasPrellberg/no-three-in-line-wavefront-certificate) proves $\liminf D(n)/n > 1.56400215$ with a warped square-root wavefront on a $40\times 40$ mesh and $41\times 41$ nodal clock corrections (342,858,098 boxes, independently reproduced by Will Kirschenman in `teorth/optimizationproblems#704`; see also the [Optimization Problems catalog entry 98a](https://teorth.github.io/optimizationproblems/constants/98a.html)). The result below is confined to the **unwarped quadratic-wavefront** framework.

## 1. What is being bounded

$D(n)$ is the largest subset of the $n\times n$ integer grid with no three points collinear. The classical construction of Hall, Jackson, Sudbery, and Wild (1975) gives $D(n) \ge (3/2 - o(1))n$. Prellberg ([arXiv:2612.12629v1](https://arxiv.org/abs/2612.12629v1)) recast the construction as a finite quadratic-wavefront check driven by a symmetric nonnegative integer $K\times K$ weight array $B$ with denominator $D$, and with a $6\times 6$ array ($D=10$) proved $\liminf D(n)/n > 1.5050371$.

## 2. Idea in one paragraph

The density $\rho(x,y) = B_{ij}/D$ is piecewise constant on the $K\times K$ partition of $[0,1]^2$, and the wavefront functional $J(p)$ depends convexly on the entries of $B$. Candidate arrays are tuned heuristically (single-threaded `f64` AdaGrad in `search/src/main.rs`, mode `opt`) and then certified independently in exact integer arithmetic: the triangular domain $0 \le x \le y \le 1$ is recursively subdivided into boxes, and on every accepted leaf box an integer interval bound proves $J(p) \le J_* < 3.28$.

## 3. Discrete-to-continuous transfer for arbitrary fixed $K, D$

Prellberg's Lemma 5 in `arXiv:2612.12629v1` writes out the transfer to eq. (11) for $K=6, D=10$. The same argument extends verbatim to any fixed symmetric nonnegative $K\times K$ integer array $B$ with scale $D > 0$ and rational multiplier $s > 0$:

1. **Discrete masses and wavefront order.** Assign vertex $v = (v_x, v_y) \in \{0,\dots,n-1\}^2$ the mass $m_v = s\,\rho(v/n)$ where $\rho(x,y) = B_{\lfloor Kx\rfloor,\lfloor Ky\rfloor}/D$, and order vertices by decreasing squared distance $r(v/n) = \|v/n - (1,1)\|_2^2$ (breaking ties arbitrarily). A vertex $w$ precedes $v$ only if $w/n$ lies outside (or on) the circle centered at $(1,1)$ passing through $p = v/n$.
2. **Line integrals along rational slopes.** Fix a primitive direction $e = (a, j) \in \mathbb{Z}^2$ with $\gcd(|a|, j) = 1$ and $|a| \le j$ (the swapped family $(j, a)$ is identical by symmetry of $B$). Along the discrete line through $v$ in direction $e$, the lattice spacing along the dominant axis is $j/n$. Since $\rho$ is piecewise constant on $K\times K$ squares and the wavefront circle intersects any line in at most two points, the sum of $m_w$ over earlier lattice points on the line differs from the continuous ray integral $s\,f_p(e)/j$ by $O(K/n)$ — hence $s\,A(e,p) + O(1/n)$ uniformly in $p \in [0,1]^2$, where $f_p(w(u))$ is the projected integral of $\rho$ along the earlier portion of the line through $p$ of slope $u \in [-1,1]$.
3. **Uniform bounded variation of $g(u) = f_p(w(u))^2$.** Write $f_p(w(u)) = \int_{-1}^1 \rho(p + t\,w(u))\,\mathbf{1}_{\text{earlier}}(p, t, u)\,dt$. For any fixed $t \ne 0$, as $u$ varies over $[-1,1]$, the point $p + t\,w(u)$ crosses at most $O(K)$ boundaries of the $K\times K$ grid and at most two boundaries of the wavefront circle (for $t = 0$, the integrand is independent of $u$). Integrating the total variation in $u$ over $t \in [-1,1]$ yields a uniform bound (depending only on $K, B, D$) on the total variation of $f_p(w(\cdot))$ and hence on $g(u) = f_p(w(u))^2$.
4. **Riemann sum and Möbius inversion.** By bounded variation, for each of the two slope families,
   $$\sum_{|a| \le j} g(a/j) = j \int_{-1}^1 g(u)\,du + O(1)$$
   uniformly in $p$ and $j \ge 1$. Restricting to coprime pairs via $\mathbf{1}_{\gcd(|a|,j)=1} = \sum_{\ell \mid \gcd(|a|,j)} \mu(\ell)$ and setting $h = \ell j$ gives
   $$\sum_{1 \le h \le n} \frac{1}{h^2} \sum_{\substack{|a| \le h \\ \gcd(|a|,h)=1}} g(a/h) = \left(\sum_{\ell \ge 1} \frac{\mu(\ell)}{\ell^2}\right) \left(\int_{-1}^1 g(u)\,du\right) \log n + O\!\left(\sum_{\ell \ge 1} \frac{1 + \log \ell}{\ell^2}\right).$$
   Since $\sum_{\ell \ge 1} \mu(\ell)/\ell^2 = 1/\zeta(2) = 6/\pi^2$ and $\sum_{\ell \ge 1} (1+\log\ell)/\ell^2 < \infty$, the error is $O(1)$ uniformly in $p$.
5. **Eq. (11) and uniform $\varepsilon$.** Double counting of the diagonal slopes $u = \pm 1$ between the two families contributes $O(1)$. Multiplying by $1/2$ for unordered collinear pairs $\{u,w\}$ preceding $v$ gives Prellberg's eq. (11) for fixed $K, D$:
   $$R_v \le \frac{3 s^2}{\pi^2} J(p)\,\log n + O(1), \qquad J(p) = \int_{-1}^1 \bigl(f_p(1,u)^2 + f_p(u,1)^2\bigr)\,du,$$
   uniformly over all $v \in \{0,\dots,n-1\}^2$. Because the three finite inequalities $s A_1 < 2$, $s \rho_{\max}/2 < 2$, and $3 s^2 J_* < \pi_{\mathrm{lo}}^2 < \pi^2$ hold strictly for our fixed $K, D, B, s$, there exists a uniform $\varepsilon > 0$ satisfying all hypotheses of Prellberg's Theorem 2 (`arXiv:2612.12629v1`), which yields $\liminf_{n\to\infty} D(n)/n \ge s\,S(B)$.

## 4. Certificate summary (unwarped quadratic wavefront)

- Array size $K = 16$, denominator $D = 1000$, symmetric, nonnegative, entry sum $391025$, max entry $3911$.
- $S(B) = 391025/256000 = 15641/10240 \approx 1.52744140625$.
- Box subdivision ($Q = 16384, N_0 = 16, \text{maxDepth} = 8$, threshold $328/100$): **207,236 tested nodes**, **155,338 accepted leaves**, **0 unresolved boxes**.
- Exact peak bound: $J(p) \le J_* = 225399873985759140 / 68719476736000000 = 11269993699287957 / 3435973836800000 \le 3.2799998588 < 3.28$.
- Rational scaling $s = 100150317 / 100000000$, $\pi_{\mathrm{lo}} = 314159265 / 100000000 < \pi$.
- Resulting exact bound:
  $$\liminf_{n\to\infty}\frac{D(n)}{n} \ge s\,S(B) = \frac{1566451108197}{1024000000000} = 1.5297374103486328125 > 1.5297374.$$

For comparison within the unwarped quadratic-wavefront family: Prellberg's $6\times 6$ gives $752518557/500000000 > 1.5050371$ (60,572 tested nodes / 45,381 accepted leaves, $J_* \le 3.2799981216$) and our intermediate $12\times 12$ gives $2197999094987/1440000000000 > 1.5263882$ (145,682 tested nodes / 109,189 accepted leaves, $J_* \le 3.2799996176$). The $16\times 16$ value captures over 99.04% of the gap between $3/2$ and the reported numerical lower bound `1.53002475` cited in Prellberg (`arXiv:2612.12629v1`, Section 1, attributed to `radon_spectrist`; not a proven upper bound of the method).

## 5. Trust boundary and verification layers

1. **Lean 4 kernel (unconditional):** `Basic.lean` proves the definitions and classical $2n$ upper bound; `PrellbergCert.lean` and `NewRecordCert.lean` prove `ValidPrellbergCertificate` (finite integer/rational matrix, line-mass, and scaling predicates) with zero `sorry`, no `native_decide`, and standard axioms only. `jNum/jDen` and `piLoNum/piLoDen` are finite rational parameters in that predicate, not Lean definitions of $J(p)$ or $\pi$.
2. **Executable integer/rational verifiers:** `search/src/main.rs` (multi-threaded exact `i128`), `No3InLine/WavefrontVerifier.lean` / `Main.lean` (arbitrary-precision `Int`), and `search/verify_exact.py` (`fractions.Fraction`, safe under `python3 -O`) cross-check `evalBox` bit-for-bit on all depth-0 boxes and enforce strict input validation and non-zero exit codes on any failure.
3. **External mathematics (on paper):** $\pi_{\mathrm{lo}} < \pi$, Appendix A interval-bound soundness, the fixed-$(K,D)$ transfer in Section 3 above, and Prellberg's probabilistic Theorem 2 (`arXiv:2612.12629v1`).

## 6. Reproduce

```bash
lake build && lake env lean CheckAxioms.lean
.lake/build/bin/verify-wavefront selftest
.lake/build/bin/verify-wavefront spotcheck
python3 -O search/verify_exact.py
cargo run --manifest-path search/Cargo.toml --release -- selftest
cargo run --manifest-path search/Cargo.toml --release -- spotcheck
cargo run --manifest-path search/Cargo.toml --release -- prellberg
cargo run --manifest-path search/Cargo.toml --release -- check12
cargo run --manifest-path search/Cargo.toml --release -- verify16
```
