use std::env;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;

#[derive(Clone)]
struct Matrix {
    k: usize,
    d_scale: i64,
    h: Vec<Vec<i64>>,
    b_max: i64,
}

impl Matrix {
    fn new(h: Vec<Vec<i64>>, d_scale: i64) -> Self {
        let k = h.len();
        let mut b_max = 0;
        for row in &h {
            assert_eq!(row.len(), k);
            for &v in row {
                assert!(v >= 0);
                if v > b_max { b_max = v; }
            }
        }
        Self { k, d_scale, h, b_max }
    }

    fn is_square(&self) -> bool {
        self.k > 0 && self.h.len() == self.k && self.h.iter().all(|row| row.len() == self.k)
    }

    fn is_nonneg(&self) -> bool {
        self.h.iter().all(|row| row.iter().all(|&v| v >= 0))
    }

    fn is_symmetric(&self) -> bool {
        if !self.is_square() { return false; }
        for i in 0..self.k {
            for j in 0..self.k {
                if self.h[i][j] != self.h[j][i] { return false; }
            }
        }
        true
    }

    fn total_sum(&self) -> i64 {
        self.h.iter().flat_map(|r| r.iter()).sum()
    }

    fn line_maxima(&self) -> (i64, i64, i64, i64) {
        let k = self.k;
        let max_row = (0..k).map(|i| (0..k).map(|j| self.h[i][j]).sum::<i64>()).max().unwrap();
        let max_col = (0..k).map(|j| (0..k).map(|i| self.h[i][j]).sum::<i64>()).max().unwrap();
        let mut max_d11 = 0;
        for c in -(k as isize - 1)..=(k as isize - 1) {
            let mut s = 0;
            for i in 0..k {
                let j = i as isize + c;
                if j >= 0 && (j as usize) < k {
                    s += self.h[i][j as usize];
                }
            }
            if s > max_d11 { max_d11 = s; }
        }
        let mut max_d1m1 = 0;
        for c in 0..=(2 * k - 2) {
            let mut s = 0;
            for i in 0..k {
                if c >= i && c - i < k {
                    s += self.h[i][c - i];
                }
            }
            if s > max_d1m1 { max_d1m1 = s; }
        }
        (max_row, max_col, max_d11, max_d1m1)
    }

    fn a1_bound(&self) -> f64 {
        let (r, c, d1, d2) = self.line_maxima();
        let m = r.max(c).max(d1).max(d2);
        (m as f64) / ((self.k as f64) * (self.d_scale as f64))
    }

    fn rho_max(&self) -> f64 {
        (self.b_max as f64) / (self.d_scale as f64)
    }
}

#[inline(always)]
fn ray(mat: &Matrix, q: i64, m: i64, mut x: i64, mut y: i64, d: i64, a: i64, n: i64, r: bool, s: bool) -> i64 {
    let k = mat.k as i64;
    if r { x = m - x - d; }
    if s { y = m - y - d; }
    let b = a + 1;
    let cx = if r { 0 } else { m };
    let cy = if s { 0 } else { m };
    let w = n * (cx - x - d) + (if s { b } else { a }) * (cy - y - d);
    let start = x + if w > 0 { (2 * n * w) / (n * n + b * b) } else { 0 };
    let mut sum: i64 = 0;
    let i_start = start / q;
    let j_start = y / q;
    for i in i_start..k {
        let l_bound = if start > i * q { start } else { i * q };
        let r_bound = (i + 1) * q;
        let mut old: i64 = 0;
        let row_idx = if r { (k - 1 - i) as usize } else { i as usize };
        for j in j_start..=k {
            let v = if j == k {
                0
            } else {
                let col_idx = if s { (k - 1 - j) as usize } else { j as usize };
                mat.h[row_idx][col_idx]
            };
            let c = v - old;
            old = v;
            let cut = if j == j_start {
                l_bound
            } else if c > 0 {
                x + (n * (j * q - y - d)) / b
            } else if a > 0 {
                x + d + (n * (j * q - y) + a - 1) / a
            } else {
                m
            };
            let clamped = cut.clamp(l_bound, r_bound);
            sum += c * (r_bound - clamped);
        }
    }
    sum
}

struct VerifyStats {
    boxes: Vec<u64>,       // tested nodes per depth (internal + leaves)
    leaves: Vec<u64>,      // accepted leaves per depth
    unresolved: u64,       // boxes that failed threshold and could not be subdivided
    peak: i128,
    passed: bool,
}

impl VerifyStats {
    fn failed(max_depth: usize) -> Self {
        Self {
            boxes: vec![0; max_depth + 1],
            leaves: vec![0; max_depth + 1],
            unresolved: 0,
            peak: 0,
            passed: false,
        }
    }

    fn total_nodes(&self) -> u64 {
        self.boxes.iter().sum()
    }

    fn total_leaves(&self) -> u64 {
        self.leaves.iter().sum()
    }
}

fn eval_box(mat: &Matrix, q: i64, x: i64, y: i64, d: i64, n: i64) -> i128 {
    let m = (mat.k as i64) * q;
    let mut v: i128 = 0;
    let cap = mat.b_max * m;
    for t in 0..2 {
        let (xx, yy) = if t == 1 { (y, x) } else { (x, y) };
        for s in 0..2 {
            let sb = s == 1;
            for a in 0..n {
                let r1 = ray(mat, q, m, xx, yy, d, a, n, false, sb);
                let r2 = ray(mat, q, m, xx, yy, d, a, n, true, !sb);
                let z = (r1 + r2).min(cap) as i128;
                v += z * z;
            }
        }
    }
    v
}

/// Multi-threaded exact i128 box-subdivision verifier matching Prellberg's Appendix A.
///
/// Enforced preconditions (returns `passed = false` if any fails):
/// - `mat.k > 0`, `mat.d_scale > 0`, `q > 0`, `n0 > 0`, `thresh_num > 0`, `thresh_den > 0`, `num_threads > 0`
/// - `mat` is square, nonnegative, and symmetric (symmetry is required because `eval_box` swaps axes without transposing `h`)
/// - all intermediate products fit in `i64` / `i128` without overflow
/// - before every required subdivision, `d >= 2 && d % 2 == 0` (otherwise returns failure so no width-1 strip can be dropped).
fn verify_matrix_parallel(
    mat: &Matrix, q: i64, n0: i64, max_depth: usize,
    thresh_num: i128, thresh_den: i128, num_threads: usize
) -> VerifyStats {
    if mat.k == 0
        || mat.d_scale <= 0
        || q <= 0
        || n0 <= 0
        || thresh_num <= 0
        || thresh_den <= 0
        || num_threads == 0
        || max_depth >= 60
        || !mat.is_square()
        || !mat.is_nonneg()
        || !mat.is_symmetric()
    {
        return VerifyStats::failed(max_depth);
    }

    let Some(m) = (mat.k as i64).checked_mul(q) else {
        return VerifyStats::failed(max_depth);
    };
    if n0.checked_shl(max_depth as u32).is_none() || mat.b_max.checked_mul(m).is_none() {
        return VerifyStats::failed(max_depth);
    }
    let d128 = mat.d_scale as i128;
    let m128 = m as i128;
    let Some(d2m2) = d128
        .checked_mul(d128)
        .and_then(|v| v.checked_mul(m128))
        .and_then(|v| v.checked_mul(m128))
    else {
        return VerifyStats::failed(max_depth);
    };

    let mut work: Vec<(i64, i64)> = Vec::new();
    for i in 0..mat.k {
        for j in i..mat.k {
            work.push(((i as i64) * q, (j as i64) * q));
        }
    }

    let work = Arc::new(Mutex::new(work));
    let mat_arc = Arc::new(mat.clone());
    let results = Arc::new(Mutex::new(VerifyStats {
        boxes: vec![0; max_depth + 1],
        leaves: vec![0; max_depth + 1],
        unresolved: 0,
        peak: 0,
        passed: true,
    }));

    fn test(
        mat: &Matrix, q: i64, m: i64, d2m2: i128, n0: i64, max_depth: usize,
        thresh_num: i128, thresh_den: i128,
        x: i64, y: i64, d: i64, depth: usize, stats: &mut VerifyStats
    ) {
        if !stats.passed { return; }
        if x > y { return; }
        stats.boxes[depth] += 1;
        let n = n0 << depth;
        let v = eval_box(mat, q, x, y, d, n);
        if v * thresh_den <= thresh_num * d2m2 * (n as i128) {
            stats.leaves[depth] += 1;
            let ceil_v_n = (v + (n as i128) - 1) / (n as i128);
            if ceil_v_n > stats.peak { stats.peak = ceil_v_n; }
            return;
        }
        if depth == max_depth || d < 2 || d % 2 != 0 {
            stats.passed = false;
            stats.unresolved += 1;
            return;
        }
        let d2 = d / 2;
        for j in 0..4 {
            test(
                mat, q, m, d2m2, n0, max_depth, thresh_num, thresh_den,
                x + d2 * (j % 2), y + d2 * (j / 2), d2, depth + 1, stats
            );
        }
    }

    let mut handles = Vec::new();
    for _ in 0..num_threads {
        let work = Arc::clone(&work);
        let mat_arc = Arc::clone(&mat_arc);
        let results = Arc::clone(&results);
        handles.push(thread::spawn(move || {
            let mut local = VerifyStats {
                boxes: vec![0; max_depth + 1],
                leaves: vec![0; max_depth + 1],
                unresolved: 0,
                peak: 0,
                passed: true,
            };
            loop {
                let item = {
                    let mut w = work.lock().unwrap();
                    w.pop()
                };
                let Some((x, y)) = item else { break; };
                test(
                    &mat_arc, q, m, d2m2, n0, max_depth, thresh_num, thresh_den,
                    x, y, q, 0, &mut local
                );
                if !local.passed { break; }
            }
            let mut res = results.lock().unwrap();
            if !local.passed { res.passed = false; }
            res.unresolved += local.unresolved;
            if local.peak > res.peak { res.peak = local.peak; }
            for i in 0..=max_depth {
                res.boxes[i] += local.boxes[i];
                res.leaves[i] += local.leaves[i];
            }
        }));
    }
    for h in handles { h.join().unwrap(); }
    Arc::try_unwrap(results).ok().unwrap().into_inner().unwrap()
}

// ============================================================================
// SINGLE-THREADED f64 HEURISTIC OPTIMIZER (Convex optimization via diagonal AdaGrad)
// Note: only the exact i128 box verifier above is multi-threaded; this optimizer
// runs sequentially in f64 and is NOT part of the rigorous certification pipeline.
// ============================================================================

/// Compute exact segment lengths in each symmetric variable index (0..num_vars)
/// along the two opposite rays from (x, y) in direction (1, u) with |u| <= 1,
/// restricted to |p + t*(1,u) - (1,1)| >= |p - (1,1)|.
fn line_weights(k: usize, x: f64, y: f64, u: f64, var_idx: &[Vec<usize>], out: &mut Vec<(usize, f64)>) {
    out.clear();
    // Along p + t*(1, u):
    // |(x + t - 1, y + u*t - 1)|^2 >= |(x-1, y-1)|^2
    // <=> (1+u^2)*t^2 + 2*((x-1) + u*(y-1))*t >= 0
    // Roots: t = 0 and t = t_crit = -2*((x-1) + u*(y-1)) / (1+u^2)
    // Valid t: if t_crit >= 0: t <= 0 or t >= t_crit. If t_crit < 0: t <= t_crit or t >= 0.
    let t_crit = -2.0 * ((x - 1.0) + u * (y - 1.0)) / (1.0 + u * u);
    let t_min = -x;
    let t_max = 1.0 - x;
    let intervals: [(f64, f64); 2] = if t_crit >= 0.0 {
        [(t_min, 0.0_f64.min(t_max)), (t_crit.max(t_min), t_max)]
    } else {
        [(t_min, t_crit.min(t_max)), (0.0_f64.max(t_min), t_max)]
    };

    let kf = k as f64;
    for &(a, b) in &intervals {
        if b <= a + 1e-12 { continue; }
        // Collect all grid crossing t-values in (a, b)
        let mut ts = Vec::with_capacity(2 * k + 4);
        ts.push(a);
        ts.push(b);
        for i in 1..k {
            let t = (i as f64) / kf - x;
            if t > a + 1e-12 && t < b - 1e-12 {
                ts.push(t);
            }
        }
        if u.abs() > 1e-12 {
            for j in 0..=k {
                let t = ((j as f64) / kf - y) / u;
                if t > a + 1e-12 && t < b - 1e-12 {
                    ts.push(t);
                }
            }
        }
        ts.sort_by(|p, q| p.partial_cmp(q).unwrap());
        for w in ts.windows(2) {
            let t0 = w[0];
            let t1 = w[1];
            let len = t1 - t0;
            if len <= 1e-12 { continue; }
            let tm = 0.5 * (t0 + t1);
            let xm = x + tm;
            let ym = y + u * tm;
            if xm < 0.0 || xm >= 1.0 || ym < 0.0 || ym >= 1.0 { continue; }
            let ci = ((xm * kf).floor() as usize).min(k - 1);
            let cj = ((ym * kf).floor() as usize).min(k - 1);
            let vid = var_idx[ci][cj];
            out.push((vid, len));
        }
    }
}

struct SamplePoint {
    // Each angle has a sparse list of (var_idx, weight) for the line (1, u) or (u, 1)
    // and quadrature weight du.
    lines: Vec<(f64, Vec<(usize, f64)>)>,
}

fn build_samples(k: usize, grid_per_cell: usize, n_ang: usize, var_idx: &[Vec<usize>]) -> Vec<SamplePoint> {
    let m = k * grid_per_cell;
    let mut pts = Vec::new();
    // Sample points in 0 <= x <= y <= 1, including cell interiors and corners/edges
    for ix in 0..=m {
        let x = (ix as f64) / (m as f64);
        for iy in ix..=m {
            let y = (iy as f64) / (m as f64);
            let mut lines = Vec::with_capacity(2 * n_ang);
            let du = 2.0 / (n_ang as f64);
            let mut buf = Vec::new();
            for ia in 0..n_ang {
                let u = -1.0 + (ia as f64 + 0.5) * du;
                // (1, u) from (x, y)
                line_weights(k, x, y, u, var_idx, &mut buf);
                if !buf.is_empty() {
                    lines.push((du, buf.clone()));
                }
                // (u, 1) from (x, y) == (1, u) from (y, x) by symmetry!
                line_weights(k, y, x, u, var_idx, &mut buf);
                if !buf.is_empty() {
                    lines.push((du, buf.clone()));
                }
            }
            pts.push(SamplePoint { lines });
        }
    }
    pts
}

fn optimize_k(k: usize, d_scale: i64, grid_per_cell: usize, n_ang: usize, iters: usize) -> Matrix {
    let mut var_idx = vec![vec![0usize; k]; k];
    let mut var_mult = Vec::new();
    let mut idx = 0;
    for i in 0..k {
        for j in i..k {
            var_idx[i][j] = idx;
            var_idx[j][i] = idx;
            var_mult.push(if i == j { 1.0 } else { 2.0 });
            idx += 1;
        }
    }
    let nv = idx;
    let t0 = Instant::now();
    let samples = build_samples(k, grid_per_cell, n_ang, &var_idx);
    println!("K={}: {} symmetric vars, {} sample points, built in {:.2}s", k, nv, samples.len(), t0.elapsed().as_secs_f64());

    // Build linear constraints A_1(rho) <= 2 (rows, diag11, diag1m1)
    let mut lin_cons: Vec<Vec<(usize, f64)>> = Vec::new();
    // Rows (cols are identical by symmetry)
    for i in 0..k {
        let mut c = Vec::new();
        for j in 0..k {
            c.push((var_idx[i][j], 1.0 / (k as f64)));
        }
        lin_cons.push(c);
    }
    // Diag (1,1): j - i = diff
    for diff in 0..k {
        let mut c = Vec::new();
        for i in 0..(k - diff) {
            c.push((var_idx[i][i + diff], 1.0 / (k as f64)));
        }
        lin_cons.push(c);
    }
    // Diag (1,-1): i + j = s
    for s in 0..=(2 * k - 2) {
        let mut c = Vec::new();
        for i in 0..k {
            if s >= i && s - i < k {
                c.push((var_idx[i][s - i], 1.0 / (k as f64)));
            }
        }
        lin_cons.push(c);
    }

    // Initialize rho: smooth decreasing from (0,0) edge toward (1,1), zero at (0,0)
    let mut rho = vec![1.5_f64; nv];
    for i in 0..k {
        for j in i..k {
            let v = var_idx[i][j];
            if i == 0 && j == 0 {
                rho[v] = 0.0;
            } else {
                let x = (i as f64 + 0.5) / (k as f64);
                let y = (j as f64 + 0.5) / (k as f64);
                let d2 = (1.0 - x) * (1.0 - x) + (1.0 - y) * (1.0 - y);
                rho[v] = 0.8 + 1.4 * d2;
            }
        }
    }

    // Normalize sum(var_mult * rho) = k*k * 1.5
    let normalize = |r: &mut [f64]| {
        let mut s = 0.0;
        for v in 0..nv {
            if r[v] < 0.0 { r[v] = 0.0; }
            s += var_mult[v] * r[v];
        }
        let target = (k * k) as f64 * 1.5;
        let sc = target / s;
        for v in 0..nv { r[v] *= sc; }
    };
    normalize(&mut rho);

    let pi = std::f64::consts::PI;
    let c_j = (3.0_f64).sqrt() / pi; // sqrt(3)/pi

    // Subgradient / AdaGrad descent on Phi(rho) = max(c_j * sqrt(max_p J(p)), max_L A_L / 1.995, max_v rho_v / 3.96)
    // Using smooth softmax over top constraints for fast convergence!
    let mut best_score = 0.0_f64;
    let mut best_rho = rho.clone();
    let mut g2 = vec![1e-8_f64; nv];
    let mut grad = vec![0.0_f64; nv];

    for iter in 0..iters {
        // Compute J(p) for all sample points (sequential f64)
        let mut j_vals = vec![0.0_f64; samples.len()];
        let mut max_j = 0.0_f64;
        let mut argmax_p = 0usize;

        for (pi_idx, sp) in samples.iter().enumerate() {
            let mut jv = 0.0;
            for (du, terms) in &sp.lines {
                let mut f = 0.0;
                for &(vid, w) in terms {
                    f += w * rho[vid];
                }
                jv += du * f * f;
            }
            j_vals[pi_idx] = jv;
            if jv > max_j {
                max_j = jv;
                argmax_p = pi_idx;
            }
        }

        // Compute linear constraints
        let mut max_a1 = 0.0_f64;
        let mut argmax_a1 = 0usize;
        for (ci, con) in lin_cons.iter().enumerate() {
            let mut val = 0.0;
            for &(vid, w) in con {
                val += w * rho[vid];
            }
            if val > max_a1 {
                max_a1 = val;
                argmax_a1 = ci;
            }
        }

        let mut max_r = 0.0_f64;
        let mut argmax_r = 0usize;
        for v in 0..nv {
            if rho[v] > max_r {
                max_r = rho[v];
                argmax_r = v;
            }
        }

        // Score = (sum(var_mult * rho) / k^2) / max(c_j * sqrt(max_j), max_a1 / 1.995, max_r / 3.96)
        let mean_rho = (0..nv).map(|v| var_mult[v] * rho[v]).sum::<f64>() / ((k * k) as f64);
        let phi_j = c_j * max_j.sqrt();
        let phi_a = max_a1 / 1.995; // leave tiny safety margin under 2.0
        let phi_r = max_r / 3.96;   // leave safety margin under 4.0
        let phi = phi_j.max(phi_a).max(phi_r);
        let score = mean_rho / phi;
        if score > best_score {
            best_score = score;
            best_rho = rho.clone();
        }

        if iter % 500 == 0 || iter == iters - 1 {
            println!(
                "  iter {:4}: score={:.6} (best={:.6}) | phi_j={:.5} phi_a={:.5} phi_r={:.5} | max_J={:.5}",
                iter, score, best_score, phi_j, phi_a, phi_r, max_j
            );
        }

        // Compute smooth subgradient of log-sum-exp(beta * constraints)
        for v in 0..nv { grad[v] = 0.0; }
        let beta = 40.0 + 300.0 * (iter as f64) / (iters as f64);
        let mut weights = Vec::new();
        let mut wsum = 0.0;

        // Collect all J(p) within 20/beta of phi
        for (pi_idx, &jv) in j_vals.iter().enumerate() {
            let val = c_j * jv.sqrt();
            let diff = beta * (val - phi);
            if diff > -20.0 {
                let ew = diff.exp();
                wsum += ew;
                weights.push((0usize, pi_idx, ew, jv));
            }
        }
        // Collect all A_1 constraints within 20/beta of phi
        for (ci, con) in lin_cons.iter().enumerate() {
            let mut val = 0.0;
            for &(vid, w) in con { val += w * rho[vid]; }
            let diff = beta * (val / 1.995 - phi);
            if diff > -20.0 {
                let ew = diff.exp();
                wsum += ew;
                weights.push((1usize, ci, ew, 0.0));
            }
        }
        // Max rho
        for v in 0..nv {
            let diff = beta * (rho[v] / 3.96 - phi);
            if diff > -20.0 {
                let ew = diff.exp();
                wsum += ew;
                weights.push((2usize, v, ew, 0.0));
            }
        }

        for &(kind, id, ew, jv) in &weights {
            let alpha = ew / wsum;
            if kind == 0 {
                // grad of c_j * sqrt(J(p)) = c_j / (2 * sqrt(J(p))) * grad J(p)
                let scale = alpha * c_j / (jv.sqrt().max(1e-12));
                for (du, terms) in &samples[id].lines {
                    let mut f = 0.0;
                    for &(vid, w) in terms { f += w * rho[vid]; }
                    let coeff = scale * du * f;
                    for &(vid, w) in terms {
                        grad[vid] += coeff * w;
                    }
                }
            } else if kind == 1 {
                let scale = alpha / 1.995;
                for &(vid, w) in &lin_cons[id] {
                    grad[vid] += scale * w;
                }
            } else {
                grad[id] += alpha / 3.96;
            }
        }

        // Subtract component along var_mult so we stay on constant-mass hyperplane
        // Wait: instead of projecting grad, do AdaGrad step on Phi(rho) - lambda * mean_rho, then renormalize!
        // Since Phi is homogeneous of degree 1, minimizing Phi(rho) / mean_rho has gradient:
        // (grad_Phi - (Phi / mean_rho) * grad_mean_rho) / mean_rho
        let ratio = phi / mean_rho;
        let inv_k2 = 1.0 / ((k * k) as f64);
        let lr = 0.15 * (1.0 - 0.85 * (iter as f64) / (iters as f64));
        for v in 0..nv {
            let gv = grad[v] - ratio * var_mult[v] * inv_k2;
            g2[v] += gv * gv;
            rho[v] -= lr * gv / g2[v].sqrt();
        }
        normalize(&mut rho);
        let _ = (argmax_p, argmax_a1, argmax_r);
    }

    // Rescale best_rho so its true optimal scaling s ≈ 1.0, then round to integers with denominator d_scale
    let mean_best = (0..nv).map(|v| var_mult[v] * best_rho[v]).sum::<f64>() / ((k * k) as f64);
    let scale_to_opt = best_score / mean_best;
    let mut h = vec![vec![0i64; k]; k];
    for i in 0..k {
        for j in i..k {
            let val = (best_rho[var_idx[i][j]] * scale_to_opt * (d_scale as f64)).round() as i64;
            let val = val.max(0);
            h[i][j] = val;
            h[j][i] = val;
        }
    }
    let mat = Matrix::new(h, d_scale);
    println!("Best continuous score for K={}: {:.6}", k, best_score);
    println!("Rounded integer matrix (D={}):", d_scale);
    for row in &mat.h {
        println!("  {:?}", row);
    }
    println!("  sum={}, S(B)={:.6}, A1={:.6}, rho_max={:.6}",
        mat.total_sum(),
        (mat.total_sum() as f64) / ((k * k) as f64 * (d_scale as f64)),
        mat.a1_bound(),
        mat.rho_max()
    );
    mat
}

fn parse_max_depth(args: &[String], default_depth: usize) -> usize {
    for i in 2..args.len() {
        if args[i] == "--max-depth" {
            if let Some(val) = args.get(i + 1).and_then(|s| s.parse::<usize>().ok()) {
                return val;
            }
            eprintln!("ERROR: --max-depth requires a non-negative integer");
            std::process::exit(2);
        }
    }
    default_depth
}

fn verify_and_check_cert(
    label: &str,
    mat: &Matrix,
    q: i64,
    n0: i64,
    max_depth: usize,
    thresh_num: i128,
    thresh_den: i128,
    expected_sum: i64,
    expected_bmax: i64,
    expected_j_num: i128,
    expected_j_den: i128,
    s_num: i128,
    s_den: i128,
    num_threads: usize,
) {
    let m = (mat.k as i64) * q;
    let d2m2: i128 = (mat.d_scale as i128)
        * (mat.d_scale as i128)
        * (m as i128)
        * (m as i128);
    let t0 = Instant::now();
    let stats = verify_matrix_parallel(mat, q, n0, max_depth, thresh_num, thresh_den, num_threads);
    let dt = t0.elapsed();

    println!("=== {} ===", label);
    println!("Tested nodes per depth:   {:?} (total={})", stats.boxes, stats.total_nodes());
    println!("Accepted leaves per depth:{:?} (total={})", stats.leaves, stats.total_leaves());
    println!("Unresolved boxes:         {}", stats.unresolved);
    println!("Passed:                   {}", stats.passed);

    if !stats.passed {
        eprintln!(
            "VERIFICATION FAILED for {} (unresolved={}, elapsed={:.3}s). Exiting non-zero; no bound claimed.",
            label,
            stats.unresolved,
            dt.as_secs_f64()
        );
        std::process::exit(1);
    }

    // Matrix & parameter identity checks
    if !mat.is_symmetric() || mat.total_sum() != expected_sum || mat.b_max != expected_bmax {
        eprintln!(
            "CERTIFICATE MISMATCH for {}: sym={}, sum={} (expected {}), b_max={} (expected {})",
            label,
            mat.is_symmetric(),
            mat.total_sum(),
            expected_sum,
            mat.b_max,
            expected_bmax
        );
        std::process::exit(1);
    }

    // Exact i128 cross-multiplication against hardcoded certificate J* = expected_j_num / expected_j_den
    let cross_ok = stats.peak.checked_mul(expected_j_den)
        .zip(expected_j_num.checked_mul(d2m2))
        .map(|(lhs, rhs)| lhs <= rhs)
        .unwrap_or(false);
    let exact_ok = stats.peak == expected_j_num && d2m2 == expected_j_den;

    println!("Exact peak / D^2*M^2:     {} / {}", stats.peak, d2m2);
    println!("Certificate J*:           {} / {} (cross_ok={}, exact_ok={})", expected_j_num, expected_j_den, cross_ok, exact_ok);

    if !cross_ok || !exact_ok {
        eprintln!(
            "PEAK MISMATCH for {}: got {} / {}, expected {} / {}",
            label, stats.peak, d2m2, expected_j_num, expected_j_den
        );
        std::process::exit(1);
    }

    // Exact rational lower bound s * S(B) (matching Lean & Python certificates)
    let exact_bound_num: i128 = s_num * (mat.total_sum() as i128);
    let exact_bound_den: i128 = s_den * (mat.k as i128) * (mat.k as i128) * (mat.d_scale as i128);
    let j_star_f64 = (stats.peak as f64) / (d2m2 as f64);
    let s_b_f64 = (mat.total_sum() as f64) / ((mat.k * mat.k) as f64 * (mat.d_scale as f64));
    let exact_bound_f64 = (exact_bound_num as f64) / (exact_bound_den as f64);

    println!(
        "Exact s*S(B):             {} / {} (approx f64: {:.12})",
        exact_bound_num, exact_bound_den, exact_bound_f64
    );
    println!(
        "Approx f64 summary:       J*={:.12}, S(B)={:.12}, A1={:.10}, rho_max={:.6}, elapsed={:.3}s",
        j_star_f64,
        s_b_f64,
        mat.a1_bound(),
        mat.rho_max(),
        dt.as_secs_f64()
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("prellberg");
    if mode == "prellberg" {
        let h = vec![
            vec![0, 27, 28, 23, 22, 19],
            vec![27, 31, 14, 12, 12, 21],
            vec![28, 14, 5, 8, 10, 15],
            vec![23, 12, 8, 7, 8, 12],
            vec![22, 12, 10, 8, 7, 10],
            vec![19, 21, 15, 12, 10, 9],
        ];
        let mat = Matrix::new(h, 10);
        let max_depth = parse_max_depth(&args, 11);
        verify_and_check_cert(
            "Prellberg 6x6 (arXiv:2612.12629)",
            &mat,
            32768,
            16,
            max_depth,
            328,
            100,
            541,
            31,
            12678736196647,
            3865470566400,
            100150344,
            100000000,
            8,
        );
    } else if mode == "opt" {
        let k: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(6);
        let d_scale: i64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(100);
        let iters: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(2000);
        let gpc: usize = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(6);
        let nang: usize = args.get(6).and_then(|s| s.parse().ok()).unwrap_or(96);
        let mat = optimize_k(k, d_scale, gpc, nang, iters);

        let q: i64 = 16384;
        let m = (k as i64) * q;
        let d2m2: i128 = (d_scale as i128) * (d_scale as i128) * (m as i128) * (m as i128);
        let mut any_passed = false;
        for &(tn, td) in &[(328i128, 100i128), (329, 100), (330, 100), (331, 100), (332, 100)] {
            let t0 = Instant::now();
            let stats = verify_matrix_parallel(&mat, q, 16, 8, tn, td, 8);
            if stats.passed {
                any_passed = true;
                let j_star = (stats.peak as f64) / (d2m2 as f64);
                let s_b = (mat.total_sum() as f64) / ((k * k) as f64 * (d_scale as f64));
                let s_j = std::f64::consts::PI / (3.0 * j_star).sqrt();
                let s_a = 2.0 / mat.a1_bound().max(mat.rho_max() / 2.0);
                let s_eff = s_j.min(s_a);
                let bound = s_b * s_eff;
                println!(
                    "VERIFIED thresh={}/{}: nodes={} leaves={} ({:?}), peak={}, d2m2={}, approx J*={:.10}, approx s_j={:.6}, approx s_a={:.6}, HEURISTIC f64 BOUND ESTIMATE = {:.10} (in {:.2}s; use verify_exact.py/Lean for rigorous rational bound)",
                    tn, td, stats.total_nodes(), stats.total_leaves(), &stats.boxes[..=8], stats.peak, d2m2, j_star, s_j, s_a, bound, t0.elapsed().as_secs_f64()
                );
                break;
            } else {
                println!(
                    "  thresh={}/{} did not pass within depth 8 (nodes={}, unresolved={}, {:.2}s)",
                    tn, td, stats.total_nodes(), stats.unresolved, t0.elapsed().as_secs_f64()
                );
            }
        }
        if !any_passed {
            eprintln!("opt: no threshold passed within depth 8.");
            std::process::exit(1);
        }
    } else if mode == "check12" {
        let h = vec![
            vec![0, 0, 0, 265, 336, 359, 336, 318, 303, 260, 149, 67],
            vec![0, 0, 215, 390, 305, 205, 185, 204, 200, 228, 260, 199],
            vec![0, 215, 390, 391, 201, 141, 127, 119, 134, 148, 193, 326],
            vec![265, 390, 391, 184, 120, 98, 95, 94, 98, 123, 152, 269],
            vec![336, 305, 201, 120, 81, 71, 67, 74, 82, 113, 129, 216],
            vec![359, 205, 141, 98, 71, 66, 64, 68, 80, 109, 110, 176],
            vec![336, 185, 127, 95, 67, 64, 61, 65, 80, 98, 93, 147],
            vec![318, 204, 119, 94, 74, 68, 65, 71, 84, 89, 82, 124],
            vec![303, 200, 134, 98, 82, 80, 80, 84, 89, 90, 76, 107],
            vec![260, 228, 148, 123, 113, 109, 98, 89, 90, 91, 80, 98],
            vec![149, 260, 193, 152, 129, 110, 93, 82, 76, 80, 72, 93],
            vec![67, 199, 326, 269, 216, 176, 147, 124, 107, 98, 93, 86],
        ];
        let mat = Matrix::new(h, 100);
        let max_depth = parse_max_depth(&args, 8);
        // Mandatory certificate mode: thresh=328/100, N0=16, max_depth=8
        verify_and_check_cert(
            "Intermediate 12x12 (mandatory cert mode 328/100, N0=16)",
            &mat,
            16384,
            16,
            max_depth,
            328,
            100,
            21947,
            391,
            1267874197961642,
            386547056640000,
            100150321,
            100000000,
            8,
        );
    } else if mode == "verify16" {
        let h = vec![
            vec![0, 0, 0, 0, 2334, 3164, 3652, 3750, 3557, 3311, 3127, 2922, 2541, 1916, 1095, 550],
            vec![0, 0, 0, 1186, 3707, 3229, 3093, 2538, 2337, 2587, 2668, 2632, 2645, 2533, 1669, 1077],
            vec![0, 0, 652, 3855, 3908, 3521, 2125, 1574, 1665, 1498, 1591, 1750, 1850, 2343, 2959, 2575],
            vec![0, 1186, 3855, 3906, 3911, 2447, 1548, 1342, 1210, 1228, 1160, 1232, 1381, 1634, 2233, 3520],
            vec![2334, 3707, 3908, 3911, 2349, 1453, 1160, 1058, 980, 973, 1008, 1030, 1172, 1478, 1796, 3060],
            vec![3164, 3229, 3521, 2447, 1453, 989, 843, 730, 752, 741, 808, 883, 1046, 1385, 1561, 2503],
            vec![3652, 3093, 2125, 1548, 1160, 843, 717, 684, 670, 691, 743, 838, 1030, 1302, 1350, 2121],
            vec![3750, 2538, 1574, 1342, 1058, 730, 684, 636, 627, 654, 680, 824, 1005, 1187, 1178, 1802],
            vec![3557, 2337, 1665, 1210, 980, 752, 670, 627, 598, 630, 680, 828, 936, 1066, 1028, 1572],
            vec![3311, 2587, 1498, 1228, 973, 741, 691, 654, 630, 619, 723, 831, 871, 947, 929, 1381],
            vec![3127, 2668, 1591, 1160, 1008, 808, 743, 680, 680, 723, 792, 871, 857, 885, 837, 1223],
            vec![2922, 2632, 1750, 1232, 1030, 883, 838, 824, 828, 831, 871, 897, 883, 889, 784, 1094],
            vec![2541, 2645, 1850, 1381, 1172, 1046, 1030, 1005, 936, 871, 857, 883, 856, 886, 759, 1008],
            vec![1916, 2533, 2343, 1634, 1478, 1385, 1302, 1187, 1066, 947, 885, 889, 886, 873, 819, 955],
            vec![1095, 1669, 2959, 2233, 1796, 1561, 1350, 1178, 1028, 929, 837, 784, 759, 819, 756, 915],
            vec![550, 1077, 2575, 3520, 3060, 2503, 2121, 1802, 1572, 1381, 1223, 1094, 1008, 955, 915, 839],
        ];
        let mat = Matrix::new(h, 1000);
        let max_depth = parse_max_depth(&args, 8);
        verify_and_check_cert(
            "16x16 unwarped quadratic wavefront",
            &mat,
            16384,
            16,
            max_depth,
            328,
            100,
            391025,
            3911,
            225399873985759140,
            68719476736000000,
            100150317,
            100000000,
            8,
        );
    } else if mode == "selftest" {
        // M2 negative tests: odd d / d=1 subdivision, asymmetric matrix, zero threads, max_depth=0
        let mat1 = Matrix::new(vec![vec![1]], 1);
        let st_odd = verify_matrix_parallel(&mat1, 1, 16, 1, 1, 100, 1);
        let mat_asym = Matrix::new(vec![vec![1, 2], vec![0, 1]], 1);
        let st_asym = verify_matrix_parallel(&mat_asym, 4, 16, 1, 328, 100, 1);
        let st_zero_thr = verify_matrix_parallel(&mat1, 4, 16, 1, 328, 100, 0);
        let st_zero_q = verify_matrix_parallel(&mat1, 0, 16, 1, 328, 100, 1);
        println!(
            "Negative test (Q=1, d=1 odd subdivision): passed={}, nodes={}, leaves={}, unresolved={}, peak={}",
            st_odd.passed, st_odd.total_nodes(), st_odd.total_leaves(), st_odd.unresolved, st_odd.peak
        );
        println!("Negative test (asymmetric matrix):        passed={}", st_asym.passed);
        println!("Negative test (num_threads=0):            passed={}", st_zero_thr.passed);
        println!("Negative test (Q=0):                      passed={}", st_zero_q.passed);
        if !st_odd.passed && st_odd.unresolved == 1 && !st_asym.passed && !st_zero_thr.passed && !st_zero_q.passed {
            println!("All Rust negative tests properly rejected [PASS]");
        } else {
            eprintln!("ERROR: a Rust negative test unexpectedly passed [FAIL]");
            std::process::exit(1);
        }
    } else if mode == "spotcheck" {
        let cases: Vec<(&str, Vec<Vec<i64>>, i64, i64)> = vec![
            (
                "Prellberg 6x6",
                vec![
                    vec![0, 27, 28, 23, 22, 19],
                    vec![27, 31, 14, 12, 12, 21],
                    vec![28, 14, 5, 8, 10, 15],
                    vec![23, 12, 8, 7, 8, 12],
                    vec![22, 12, 10, 8, 7, 10],
                    vec![19, 21, 15, 12, 10, 9],
                ],
                10,
                32768,
            ),
            (
                "Record 12x12",
                vec![
                    vec![0, 0, 0, 265, 336, 359, 336, 318, 303, 260, 149, 67],
                    vec![0, 0, 215, 390, 305, 205, 185, 204, 200, 228, 260, 199],
                    vec![0, 215, 390, 391, 201, 141, 127, 119, 134, 148, 193, 326],
                    vec![265, 390, 391, 184, 120, 98, 95, 94, 98, 123, 152, 269],
                    vec![336, 305, 201, 120, 81, 71, 67, 74, 82, 113, 129, 216],
                    vec![359, 205, 141, 98, 71, 66, 64, 68, 80, 109, 110, 176],
                    vec![336, 185, 127, 95, 67, 64, 61, 65, 80, 98, 93, 147],
                    vec![318, 204, 119, 94, 74, 68, 65, 71, 84, 89, 82, 124],
                    vec![303, 200, 134, 98, 82, 80, 80, 84, 89, 90, 76, 107],
                    vec![260, 228, 148, 123, 113, 109, 98, 89, 90, 91, 80, 98],
                    vec![149, 260, 193, 152, 129, 110, 93, 82, 76, 80, 72, 93],
                    vec![67, 199, 326, 269, 216, 176, 147, 124, 107, 98, 93, 86],
                ],
                100,
                16384,
            ),
            (
                "Record 16x16",
                vec![
                    vec![0, 0, 0, 0, 2334, 3164, 3652, 3750, 3557, 3311, 3127, 2922, 2541, 1916, 1095, 550],
                    vec![0, 0, 0, 1186, 3707, 3229, 3093, 2538, 2337, 2587, 2668, 2632, 2645, 2533, 1669, 1077],
                    vec![0, 0, 652, 3855, 3908, 3521, 2125, 1574, 1665, 1498, 1591, 1750, 1850, 2343, 2959, 2575],
                    vec![0, 1186, 3855, 3906, 3911, 2447, 1548, 1342, 1210, 1228, 1160, 1232, 1381, 1634, 2233, 3520],
                    vec![2334, 3707, 3908, 3911, 2349, 1453, 1160, 1058, 980, 973, 1008, 1030, 1172, 1478, 1796, 3060],
                    vec![3164, 3229, 3521, 2447, 1453, 989, 843, 730, 752, 741, 808, 883, 1046, 1385, 1561, 2503],
                    vec![3652, 3093, 2125, 1548, 1160, 843, 717, 684, 670, 691, 743, 838, 1030, 1302, 1350, 2121],
                    vec![3750, 2538, 1574, 1342, 1058, 730, 684, 636, 627, 654, 680, 824, 1005, 1187, 1178, 1802],
                    vec![3557, 2337, 1665, 1210, 980, 752, 670, 627, 598, 630, 680, 828, 936, 1066, 1028, 1572],
                    vec![3311, 2587, 1498, 1228, 973, 741, 691, 654, 630, 619, 723, 831, 871, 947, 929, 1381],
                    vec![3127, 2668, 1591, 1160, 1008, 808, 743, 680, 680, 723, 792, 871, 857, 885, 837, 1223],
                    vec![2922, 2632, 1750, 1232, 1030, 883, 838, 824, 828, 831, 871, 897, 883, 889, 784, 1094],
                    vec![2541, 2645, 1850, 1381, 1172, 1046, 1030, 1005, 936, 871, 857, 883, 856, 886, 759, 1008],
                    vec![1916, 2533, 2343, 1634, 1478, 1385, 1302, 1187, 1066, 947, 885, 889, 886, 873, 819, 955],
                    vec![1095, 1669, 2959, 2233, 1796, 1561, 1350, 1178, 1028, 929, 837, 784, 759, 819, 756, 915],
                    vec![550, 1077, 2575, 3520, 3060, 2503, 2121, 1802, 1572, 1381, 1223, 1094, 1008, 955, 915, 839],
                ],
                1000,
                16384,
            ),
        ];
        println!("=== Rust Depth-0 exact-i128 spotcheck ===");
        for (name, h, d_scale, q) in cases {
            let mat = Matrix::new(h, d_scale);
            let k = mat.k as i64;
            let mut count = 0usize;
            let mut max_v: i128 = 0;
            let mut checksum: i128 = 0;
            for i in 0..k {
                for j in i..k {
                    let v = eval_box(&mat, q, i * q, j * q, q, 16);
                    if v > max_v { max_v = v; }
                    checksum += v;
                    count += 1;
                }
            }
            println!("  {} depth-0 ({} boxes): maxV={}, checksum={}", name, count, max_v, checksum);
        }
    } else {
        eprintln!("Usage: search [prellberg|check12|verify16|spotcheck|selftest|opt] [--max-depth N]");
        std::process::exit(2);
    }
}
