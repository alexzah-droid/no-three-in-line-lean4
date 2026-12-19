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

    fn is_symmetric(&self) -> bool {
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
    boxes: Vec<u64>,
    leaves: u64,
    peak: i128,
    passed: bool,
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

// Reject inadmissible inputs before shifts, division, allocation or any ray.
// In particular, swapping coordinates in eval_box requires B = transpose(B).
fn checked_denominator(
    mat: &Matrix, q: i64, n0: i64, depth: usize, tn: i128, td: i128,
) -> Option<i128> {
    if mat.k == 0 || mat.d_scale <= 0 || q <= 0 || n0 <= 0 || tn <= 0 || td <= 0
        || depth >= 63 || q % (1_i64 << depth) != 0
        || mat.h.len() != mat.k || mat.h.iter().any(|r| r.len() != mat.k)
        || !mat.is_symmetric() || mat.h.iter().flatten().any(|&v| v < 0)
        || mat.h.iter().flatten().max() != Some(&mat.b_max)
    { return None; }

    let k = i64::try_from(mat.k).ok()?;
    let m = k.checked_mul(q)?;
    let n = n0.checked_mul(1_i64 << depth)?;
    let cap = mat.b_max.checked_mul(m)?;
    // 4 N² M bounds 2 N |w|, N²+b² and the largest cut numerator.
    4_i64.checked_mul(n)?.checked_mul(n)?.checked_mul(m)?;
    m.checked_mul(5)?; // start <= X + 4M
    n.checked_mul(m)?.checked_add(n)?.checked_add(m)?;
    // Each of at most k+1 signed jumps per strip uses at most its width.
    cap.checked_mul(k.checked_add(1)?)?.checked_mul(2)?;
    // Bound a complete quadtree by twice the size of its last level.
    let width = (k as u64).checked_mul(1_u64 << depth)?;
    width.checked_mul(width)?.checked_mul(2)?;
    let n = i128::from(n);
    let vmax = i128::from(cap).checked_pow(2)?.checked_mul(4*n)?;
    vmax.checked_mul(td)?;
    vmax.checked_add(n)?;
    let den = (i128::from(mat.d_scale) * i128::from(m)).checked_pow(2)?;
    den.checked_mul(tn)?.checked_mul(n)?;
    Some(den)
}

fn verify_matrix_parallel(
    mat: &Matrix, q: i64, n0: i64, max_depth: usize,
    thresh_num: i128, thresh_den: i128, num_threads: usize
) -> VerifyStats {
    let invalid = VerifyStats { boxes: vec![], leaves: 0, peak: 0, passed: false };
    if num_threads == 0 { return invalid; }
    let Some(d2m2) = checked_denominator(mat, q, n0, max_depth, thresh_num, thresh_den)
        else { return invalid; };

    let mut work: Vec<(i64, i64)> = Vec::new();
    for i in 0..mat.k {
        for j in i..mat.k {
            work.push(((i as i64) * q, (j as i64) * q));
        }
    }

    let work = Arc::new(Mutex::new(work));
    let mat_arc = Arc::new(mat.clone());
    let results = Arc::new(Mutex::new(VerifyStats {
        boxes: vec![0; max_depth + 1], leaves: 0,
        peak: 0,
        passed: true,
    }));

    fn test(
        mat: &Matrix, q: i64, d2m2: i128, n0: i64, max_depth: usize,
        thresh_num: i128, thresh_den: i128,
        x: i64, y: i64, d: i64, depth: usize, stats: &mut VerifyStats
    ) {
        if !stats.passed { return; }
        if x > y { return; }
        stats.boxes[depth] += 1;
        let n = n0 << depth;
        let v = eval_box(mat, q, x, y, d, n);
        if v * thresh_den <= thresh_num * d2m2 * (n as i128) {
            stats.leaves += 1;
            let ceil_v_n = (v + (n as i128) - 1) / (n as i128);
            if ceil_v_n > stats.peak { stats.peak = ceil_v_n; }
            return;
        }
        if depth == max_depth {
            stats.passed = false;
            return;
        }
        let d2 = d / 2;
        for j in 0..4 {
            test(
                mat, q, d2m2, n0, max_depth, thresh_num, thresh_den,
                x + d2 * (j % 2), y + d2 * (j / 2), d2, depth + 1, stats
            );
        }
    }

    let mut handles = Vec::new();
    for _ in 0..num_threads.min(mat.k * (mat.k + 1) / 2) {
        let work = Arc::clone(&work);
        let mat_arc = Arc::clone(&mat_arc);
        let results = Arc::clone(&results);
        handles.push(thread::spawn(move || {
            let mut local = VerifyStats {
                boxes: vec![0; max_depth + 1], leaves: 0,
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
                    &mat_arc, q, d2m2, n0, max_depth, thresh_num, thresh_den,
                    x, y, q, 0, &mut local
                );
                if !local.passed { break; }
            }
            let mut res = results.lock().unwrap();
            if !local.passed { res.passed = false; }
            res.leaves += local.leaves;
            if local.peak > res.peak { res.peak = local.peak; }
            for i in 0..=max_depth {
                res.boxes[i] += local.boxes[i];
            }
        }));
    }
    for h in handles { h.join().unwrap(); }
    Arc::try_unwrap(results).ok().unwrap().into_inner().unwrap()
}

// ============================================================================
// HEURISTIC SEARCH (sequential f64 AdaGrad on sampled constraints)
// ============================================================================

/// Estimate segment lengths in f64 in each symmetric variable index (0..num_vars)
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

    // Build the linear forms used in the A_1 / 1.995 search penalty.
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
        // Compute J(p) for all sample points sequentially
        let mut j_vals = vec![0.0_f64; samples.len()];
        let mut max_j = 0.0_f64;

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
            }
        }

        // Compute linear constraints
        let mut max_a1 = 0.0_f64;
        for con in &lin_cons {
            let mut val = 0.0;
            for &(vid, w) in con {
                val += w * rho[vid];
            }
            if val > max_a1 {
                max_a1 = val;
            }
        }

        let mut max_r = 0.0_f64;
        for v in 0..nv {
            if rho[v] > max_r {
                max_r = rho[v];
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

        // Collect all J(p) within 20 / beta of phi
        for (pi_idx, &jv) in j_vals.iter().enumerate() {
            let val = c_j * jv.sqrt();
            let diff = beta * (val - phi);
            if diff > -20.0 {
                let ew = diff.exp();
                wsum += ew;
                weights.push((0usize, pi_idx, ew, jv));
            }
        }
        // Collect all A_1 constraints within 20 / beta of phi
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

        // Take an AdaGrad step using the mass penalty, then renormalize.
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

    }

    // Rescale using the sampled score, then round with denominator d_scale.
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

// Generated by verify-wavefront export. The Python audit also checks the
// numerical fields and every weight against an independent copy.
const DATA: &str = include_str!("../certificates.txt");
struct Case {
    mat: Matrix,
    q: i64,
    n0: i64,
    depth: usize,
    tn: i128,
    td: i128,
    j_num: i128,
    j_den: i128,
}

// Accept only the three published schedules. Input has 15 integer fields
// followed by the flattened matrix. Every value here fits in i64.
fn cases(data: &str) -> Result<Vec<Case>, String> {
    let mut result = Vec::new();
    let mut lines = data.lines();
    for (k,d,q,depth) in [(6,10,32768,11), (12,100,16384,8), (16,1000,16384,8)] {
        let line = lines.next().ok_or("missing certificate")?;
        let a = line.split_whitespace().map(str::parse::<i64>)
            .collect::<Result<Vec<_>, _>>().map_err(|e| e.to_string())?;
        if a.len() != 15 + k*k || a[..7] != [k as i64,d,q,16,depth,328,100]
            || a[7..15].iter().any(|&v| v <= 0) || a[15..].iter().any(|&v| v < 0)
        { return Err(format!("invalid data or schedule for {k}")); }
        let mat = Matrix::new(a[15..].chunks_exact(k).map(|row| row.to_vec()).collect(), d);
        let c = Case { mat, q, n0: a[3], depth: depth as usize, tn: a[5] as i128,
            td: a[6] as i128, j_num: a[7] as i128, j_den: a[8] as i128 };
        if checked_denominator(&c.mat,q,c.n0,c.depth,c.tn,c.td) != Some(c.j_den) {
            return Err(format!("invalid matrix, arithmetic range or denominator for {k}"));
        }
        result.push(c);
    }
    if lines.next().is_some() { return Err("unexpected extra certificate".into()); }
    Ok(result)
}

fn spotcheck(c: &Case) -> Result<(), String> {
    let mat = &c.mat;
    let k = mat.k as i64;
    let mut max_v = 0;
    let mut checksum = 0i128;
    let mut count = 0;
    for i in 0..k {
        for j in i..k {
            let v = eval_box(mat, c.q, i*c.q, j*c.q, c.q, c.n0);
            max_v = max_v.max(v);
            checksum = checksum.checked_add(v).ok_or("checksum overflow")?;
            count += 1;
        }
    }
    println!("{k}x{k} depth-0 ({count} boxes): maxV={max_v}, checksum={checksum}");
    Ok(())
}

fn confirm(c: &Case, stats: &VerifyStats) -> Result<(), String> {
    if !stats.passed || stats.leaves == 0 {
        return Err(format!("incomplete tree for K={} (no certified peak)", c.mat.k));
    }
    let den = checked_denominator(&c.mat,c.q,c.n0,c.depth,c.tn,c.td)
        .ok_or("invalid verification parameters")?;
    if den != c.j_den || stats.peak.checked_mul(c.j_den).ok_or("peak overflow")?
        != c.j_num.checked_mul(den).ok_or("reference overflow")? {
        return Err(format!("peak mismatch: {}/{} vs {}/{}",stats.peak,den,c.j_num,c.j_den));
    }
    Ok(())
}

fn replay(c: &Case) -> Result<(), String> {
    let start = Instant::now();
    let stats = verify_matrix_parallel(&c.mat,c.q,c.n0,c.depth,c.tn,c.td,8);
    confirm(c,&stats)?;
    let k = c.mat.k;
    let tested: u64 = stats.boxes.iter().sum();
    println!("PASS K={k} tested={tested} leaves={} unresolved=0 peak={}/{}",
             stats.leaves, stats.peak, c.j_den);
    println!("depths={:?} elapsed={:.3}s",stats.boxes,start.elapsed().as_secs_f64());
    Ok(())
}

// The five auxiliary thresholds cannot rescue a failed mandatory replay.
fn explore12(c: &Case) -> Result<(), String> {
    for (tn,n0) in [(329,16),(330,16),(336,8),(336,16),(337,8)] {
        let stats = verify_matrix_parallel(&c.mat,c.q,n0,c.depth,tn,100,8);
        if !stats.passed { return Err(format!("incomplete auxiliary run {tn}/100 N0={n0}")); }
        println!("auxiliary threshold={tn}/100 N0={n0} tested={} leaves={} unresolved=0 peak={}/{}",
            stats.boxes.iter().sum::<u64>(),stats.leaves,stats.peak,c.j_den);
    }
    Ok(())
}

fn search(args: &[String]) -> Result<(), String> {
    let mut p = [6usize,100,2000,6,96];
    if args.len() > p.len() { return Err("too many search parameters".into()); }
    for (v,s) in p.iter_mut().zip(args) {
        *v = s.parse().map_err(|_|format!("invalid search parameter {s}"))?;
    }
    let [k,d,iters,gpc,nang] = p;
    if k < 2 || p.contains(&0) || i64::try_from(d).is_err() { return Err("invalid search parameters".into()); }
    let mat = optimize_k(k,d as i64,gpc,nang,iters);
    for tn in 328..=332 {
        let den = checked_denominator(&mat,16384,16,8,tn,100).ok_or("unsafe search range")?;
        let stats = verify_matrix_parallel(&mat,16384,16,8,tn,100,8);
        if stats.passed && stats.peak > 0 {
            let j = stats.peak as f64 / den as f64;
            let scale = (std::f64::consts::PI / (3.0*j).sqrt())
                .min(2.0 / mat.a1_bound().max(mat.rho_max()/2.0));
            let score = mat.total_sum() as f64 * scale / (k*k) as f64 / d as f64;
            println!("threshold={tn}/100 peak={}/{den} estimated score (f64)={score:.10}",stats.peak);
            return Ok(());
        }
    }
    Err("search found no nonzero candidate within depth 8".into())
}

fn run(args: &[String]) -> Result<(), String> {
    if args.first().map(String::as_str) == Some("opt") { return search(&args[1..]); }
    if args.len() > 1 { return Err("unexpected extra arguments".into()); }
    let all = cases(DATA)?;
    match args.first().map(String::as_str).unwrap_or("prellberg") {
        "spotcheck" => all.iter().try_for_each(spotcheck),
        "prellberg" => replay(&all[0]),
        "check12" => { replay(&all[1])?; explore12(&all[1]) }
        "verify16" => replay(&all[2]),
        other => Err(format!("unknown mode: {other}")),
    }
}

fn main() {
    if let Err(message) = run(&env::args().skip(1).collect::<Vec<_>>()) {
        eprintln!("FAIL: {message}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reject_invalid_inputs_before_visiting_any_box() {
        let m = Matrix::new(vec![vec![1]], 1);
        for (q,n,d,tn,td,threads) in [
            (1,16,1,1,100,1), (3,16,1,1,100,1), (6,16,2,1,100,1),
            (0,16,1,1,100,1), (2,0,1,1,100,1), (2,16,1,1,0,1),
            (2,16,1,1,100,0), (2,16,63,1,100,1), (2,i64::MAX,0,1,100,1),
            (2,16,1,i128::MAX,100,1), (2,16,1,1,i128::MAX,1),
        ] {
            let r = verify_matrix_parallel(&m,q,n,d,tn,td,threads);
            assert!(!r.passed && r.boxes.is_empty());
        }
        for a in [Matrix::new(vec![vec![1,0],vec![1,1]],1),
                  Matrix::new(vec![vec![1]],0), Matrix::new(vec![],1),
                  Matrix::new(vec![vec![i64::MAX]],1)] {
            assert!(!verify_matrix_parallel(&a,2,16,1,1,100,1).passed);
        }
    }

    #[test]
    fn positive_and_negative_controls() {
        let mut c = cases(DATA).unwrap().remove(0);
        c.depth = 0;
        assert!(replay(&c).is_err());
        let mut r = VerifyStats { boxes: vec![1], leaves: 1, passed: true, peak: c.j_num };
        assert!(confirm(&c,&r).is_ok());
        r.passed = false;
        assert!(confirm(&c,&r).is_err());
        r.passed = true;
        r.peak -= 1;
        assert!(confirm(&c,&r).is_err());
        r.peak += 1;
        c.j_den += 1;
        assert!(confirm(&c,&r).is_err());
        let m = Matrix::new(vec![vec![1]],1);
        let valid = verify_matrix_parallel(&m,2,16,1,4,1,1);
        assert!(valid.passed && valid.leaves == 1 && valid.peak > 0);
    }

    #[test]
    fn bad_schedule_denominator_or_matrix_is_rejected() {
        assert!(cases(&DATA.replacen("32768 16 11","32768 16 12",1)).is_err());
        assert!(cases(&DATA.replacen("3865470566400","3865470566401",1)).is_err());
        assert!(cases(&DATA.replacen("0 27 28 23","0 26 28 23",1)).is_err());
        assert!(run(&["unknown".to_string()]).is_err());
    }
}
