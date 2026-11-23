//! The lowest eigenpairs of K φ = λ M φ by subspace iteration with a Rayleigh-Ritz step on every
//! pass (new code; PyNite calls SciPy's `eigsh` with shift-invert at 0). The method is the one in
//! K. J. Bathe, *Finite Element Procedures* (subspace iteration): q = max(2p, p + 8) vectors, the
//! first M's diagonal, then unit vectors at the largest m_ii / k_ii, and one pseudo-random vector.
//! K enters only through its factor's `solve`, M through a product, so nothing here sees the skyline.

/// Converged eigenpairs, ascending: `values[k]` with `vectors[k]` scaled so φᵀMφ = 1. All `q` Ritz
/// pairs are returned; only the first `p` asked for met the tolerance.
pub(crate) struct Eigen {
    pub values: Vec<f64>,
    pub vectors: Vec<Vec<f64>>,
    pub iterations: u32,
}

/// Converged: every wanted Ritz pair (λ, φ, φ M-normalised) has |λ K⁻¹Mφ - φ|_M below this. A
/// shape's error is about this over its frequency's relative gap to the next, and an eigenvalue's
/// change between passes can be tiny long before its shape has settled, so the shape is what is tested.
const TOL: f64 = 1e-10;
pub(crate) const MAX_PASSES: u32 = 500;

/// A small dense symmetric matrix, row-major; every access is checked.
struct Dense {
    n: usize,
    a: Vec<f64>,
}

impl Dense {
    fn zeros(n: usize) -> Self {
        Dense { n, a: vec![0.0; n * n] }
    }
    fn at(&self, i: usize, j: usize) -> f64 {
        self.a.get(i * self.n + j).copied().unwrap_or(0.0)
    }
    fn set(&mut self, i: usize, j: usize, v: f64) {
        if let Some(x) = self.a.get_mut(i * self.n + j) {
            *x = v;
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// A fixed pseudo-random vector in [-0.5, 0.5) (a linear congruential sequence), so results repeat exactly.
fn pseudo_random(n: usize, seed: &mut u64) -> Vec<f64> {
    (0..n)
        .map(|_| {
            *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (*seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        })
        .collect()
}

/// The M-norm of column `j`, from the column and M times it.
fn col_norm(x: &[Vec<f64>], mx: &[Vec<f64>], j: usize) -> f64 {
    match (x.get(j), mx.get(j)) {
        (Some(a), Some(b)) => dot(a, b).max(0.0).sqrt(),
        _ => 0.0,
    }
}

/// Column j += r × column i.
fn axpy(v: &mut [Vec<f64>], j: usize, i: usize, r: f64) {
    if i >= j {
        return;
    }
    let (lo, hi) = v.split_at_mut(j);
    if let (Some(src), Some(dst)) = (lo.get(i), hi.first_mut()) {
        for (d, s) in dst.iter_mut().zip(src) {
            *d += r * s;
        }
    }
}

/// Lower-triangular L with L Lᵀ = m; `None` if m is not positive definite.
fn cholesky(m: &Dense) -> Option<Dense> {
    let n = m.n;
    let mut l = Dense::zeros(n);
    for j in 0..n {
        let d = m.at(j, j) - (0..j).map(|k| l.at(j, k) * l.at(j, k)).sum::<f64>();
        if !(d > 0.0) {
            return None;
        }
        let d = d.sqrt();
        l.set(j, j, d);
        for i in j + 1..n {
            let v = (m.at(i, j) - (0..j).map(|k| l.at(i, k) * l.at(j, k)).sum::<f64>()) / d;
            l.set(i, j, v);
        }
    }
    Some(l)
}

/// Eigenvalues and eigenvectors (columns of the returned matrix) of a symmetric matrix, by cyclic
/// Jacobi rotations.
fn jacobi(mut a: Dense) -> (Vec<f64>, Dense) {
    let n = a.n;
    let mut v = Dense::zeros(n);
    for i in 0..n {
        v.set(i, i, 1.0);
    }
    let norm: f64 = a.a.iter().map(|x| x * x).sum::<f64>().sqrt();
    for _ in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (0..n).filter(move |&j| j != i).map(move |j| (i, j))).map(|(i, j)| a.at(i, j).powi(2)).sum::<f64>().sqrt();
        if off <= 1e-15 * norm {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a.at(p, q);
                if apq.abs() <= 1e-300 {
                    continue;
                }
                let theta = (a.at(q, q) - a.at(p, p)) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let (c, s) = (1.0 / (t * t + 1.0).sqrt(), t / (t * t + 1.0).sqrt());
                for k in 0..n {
                    let (akp, akq) = (a.at(k, p), a.at(k, q));
                    a.set(k, p, c * akp - s * akq);
                    a.set(k, q, s * akp + c * akq);
                }
                for k in 0..n {
                    let (apk, aqk) = (a.at(p, k), a.at(q, k));
                    a.set(p, k, c * apk - s * aqk);
                    a.set(q, k, s * apk + c * aqk);
                }
                for k in 0..n {
                    let (vkp, vkq) = (v.at(k, p), v.at(k, q));
                    v.set(k, p, c * vkp - s * vkq);
                    v.set(k, q, s * vkp + c * vkq);
                }
            }
        }
    }
    ((0..n).map(|i| a.at(i, i)).collect(), v)
}

/// The eigenpairs of the projected problem kr q = λ mr q, ascending, with qᵀ mr q = I.
fn projected(kr: &Dense, mr: &Dense) -> Option<(Vec<f64>, Dense)> {
    let n = kr.n;
    let l = cholesky(mr)?;
    // C = L⁻¹ kr L⁻ᵀ: solve L Y = kr, then L C = Yᵀ (C is symmetric).
    let lower_solve = |b: &Dense| -> Dense {
        let mut x = Dense::zeros(n);
        for col in 0..n {
            for i in 0..n {
                let s = b.at(i, col) - (0..i).map(|k| l.at(i, k) * x.at(k, col)).sum::<f64>();
                x.set(i, col, s / l.at(i, i));
            }
        }
        x
    };
    let y = lower_solve(kr);
    let mut yt = Dense::zeros(n);
    for i in 0..n {
        for j in 0..n {
            yt.set(i, j, y.at(j, i));
        }
    }
    let mut c = lower_solve(&yt);
    for i in 0..n {
        for j in i + 1..n {
            let s = (c.at(i, j) + c.at(j, i)) / 2.0;
            c.set(i, j, s);
            c.set(j, i, s);
        }
    }
    let (w, z) = jacobi(c);
    // Q = L⁻ᵀ Z: back substitution with Lᵀ, column by column.
    let mut q = Dense::zeros(n);
    for col in 0..n {
        for i in (0..n).rev() {
            let s = z.at(i, col) - (i + 1..n).map(|k| l.at(k, i) * q.at(k, col)).sum::<f64>();
            q.set(i, col, s / l.at(i, i));
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| w.get(a).copied().unwrap_or(0.0).total_cmp(&w.get(b).copied().unwrap_or(0.0)));
    let mut sorted = Dense::zeros(n);
    for (new, &old) in order.iter().enumerate() {
        for i in 0..n {
            sorted.set(i, new, q.at(i, old));
        }
    }
    Some((order.iter().map(|&k| w.get(k).copied().unwrap_or(0.0)).collect(), sorted))
}

/// The `p` lowest eigenpairs of an `n`-unknown problem. `k_diag` and `m_diag` seed the start vectors.
/// `Err` says why it stopped: dependent vectors or no convergence after [`MAX_PASSES`].
pub(crate) fn lowest(
    n: usize,
    p: usize,
    k_diag: &[f64],
    m_diag: &[f64],
    k_solve: impl Fn(&[f64]) -> Vec<f64>,
    m_mul: impl Fn(&[f64]) -> Vec<f64>,
) -> Result<Eigen, String> {
    let q = (2 * p).max(p + 8).min(n);
    let mut x: Vec<Vec<f64>> = Vec::with_capacity(q);
    x.push(m_diag.to_vec());
    let mut ratio: Vec<(f64, usize)> = (0..n)
        .map(|i| {
            let (k, m) = (k_diag.get(i).copied().unwrap_or(0.0), m_diag.get(i).copied().unwrap_or(0.0));
            (if k > 0.0 { m / k } else { 0.0 }, i)
        })
        .collect();
    ratio.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    for &(_, i) in ratio.iter().take(q.saturating_sub(2)) {
        let mut e = vec![0.0; n];
        if let Some(v) = e.get_mut(i) {
            *v = 1.0;
        }
        x.push(e);
    }
    let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
    if x.len() < q {
        x.push(pseudo_random(n, &mut seed));
    }
    x.truncate(q);
    let mut old: Vec<f64> = Vec::new();
    for pass in 1..=MAX_PASSES {
        let mut y: Vec<Vec<f64>> = x.iter().map(|v| m_mul(v)).collect();
        let mut xb: Vec<Vec<f64>> = y.iter().map(|v| k_solve(v)).collect();
        let mut mxb: Vec<Vec<f64>> = xb.iter().map(|v| m_mul(v)).collect();
        // Residuals of last pass's Ritz pairs (x M-orthonormal, `old` their values): r = λ xb - x.
        let converged = old.len() >= p
            && (0..p).all(|i| {
                let (Some(&l), Some(xi), Some(yi), Some(bi), Some(mi)) = (old.get(i), x.get(i), y.get(i), xb.get(i), mxb.get(i)) else {
                    return false;
                };
                let r: Vec<f64> = bi.iter().zip(xi).map(|(b, x)| l * b - x).collect();
                let mr: Vec<f64> = mi.iter().zip(yi).map(|(m, y)| l * m - y).collect();
                dot(&r, &mr).max(0.0).sqrt() <= TOL
            });
        if converged {
            return Ok(Eigen { values: old, vectors: x, iterations: pass - 1 });
        }
        // M-orthonormal vectors (Gram-Schmidt, twice), y kept equal to K xb. Without it, directions
        // that carry only the tiny stabilising mass, or start vectors that are nearly combinations of
        // each other, make the projected mass singular. A vector that collapses is replaced once by a
        // fresh one; if that collapses too, the model has no more independent massed directions and
        // the vector is dropped (refused if fewer than `p` remain).
        let mut j = 0;
        while j < xb.len() {
            let mut ok = false;
            for attempt in 0..2 {
                let before = col_norm(&xb, &mxb, j);
                for _ in 0..2 {
                    for i in 0..j {
                        let r = match (mxb.get(i), xb.get(j)) {
                            (Some(mi), Some(xj)) => dot(mi, xj),
                            _ => 0.0,
                        };
                        for v in [&mut xb, &mut y, &mut mxb] {
                            axpy(v, j, i, -r);
                        }
                    }
                }
                let norm = col_norm(&xb, &mxb, j);
                if norm > 1e-10 * before && norm.is_finite() {
                    for v in [&mut xb, &mut y, &mut mxb] {
                        if let Some(c) = v.get_mut(j) {
                            c.iter_mut().for_each(|x| *x /= norm);
                        }
                    }
                    ok = true;
                    break;
                }
                if attempt == 0 {
                    let fresh = pseudo_random(n, &mut seed);
                    let yj = m_mul(&fresh);
                    let xj = k_solve(&yj);
                    let mj = m_mul(&xj);
                    for (v, new) in [(&mut y, yj), (&mut xb, xj), (&mut mxb, mj)] {
                        if let Some(c) = v.get_mut(j) {
                            *c = new;
                        }
                    }
                }
            }
            if ok {
                j += 1;
            } else {
                for v in [&mut xb, &mut y, &mut mxb] {
                    if j < v.len() {
                        v.remove(j);
                    }
                }
            }
        }
        let q = xb.len();
        if q < p {
            return Err(format!("only {q} independent directions carry mass, fewer than the {p} modes asked for"));
        }
        let mut kr = Dense::zeros(q);
        let mut mr = Dense::zeros(q);
        for i in 0..q {
            for j in 0..q {
                let (Some(xi), Some(yj), Some(mj)) = (xb.get(i), y.get(j), mxb.get(j)) else { continue };
                kr.set(i, j, dot(xi, yj));
                mr.set(i, j, dot(xi, mj));
            }
        }
        for i in 0..q {
            for j in i + 1..q {
                let (k, m) = ((kr.at(i, j) + kr.at(j, i)) / 2.0, (mr.at(i, j) + mr.at(j, i)) / 2.0);
                kr.set(i, j, k);
                kr.set(j, i, k);
                mr.set(i, j, m);
                mr.set(j, i, m);
            }
        }
        let Some((values, qm)) = projected(&kr, &mr) else {
            return Err("the iteration vectors became dependent".into());
        };
        x = (0..q)
            .map(|col| {
                let mut v = vec![0.0; n];
                for (i, xi) in xb.iter().enumerate() {
                    let c = qm.at(i, col);
                    for (a, b) in v.iter_mut().zip(xi) {
                        *a += c * b;
                    }
                }
                v
            })
            .collect();
        old = values;
    }
    Err(format!("the eigenvalues did not converge in {MAX_PASSES} passes"))
}

#[cfg(test)]
#[allow(clippy::needless_range_loop)] // a dense Gauss solve, for the test only
mod tests {
    use super::*;

    /// A chain of 6 unit springs fixed at one end with unit masses: K tridiagonal (2, -1; last 1),
    /// M = I. λ_k = 4 sin²((2k - 1)π / (2(2n + 1))), the standard result for a fixed-free chain.
    #[test]
    fn spring_chain_matches_the_closed_form() {
        let n = 6;
        let k = |x: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|i| {
                    let xi = x[i];
                    let left = if i > 0 { x[i - 1] } else { 0.0 };
                    let right = if i + 1 < n { x[i + 1] } else { 0.0 };
                    let diag = if i + 1 < n { 2.0 } else { 1.0 };
                    diag * xi - left - right
                })
                .collect()
        };
        // K⁻¹ by Gauss on the dense matrix, for the test only.
        let solve = |b: &[f64]| -> Vec<f64> {
            let mut a: Vec<Vec<f64>> = (0..n)
                .map(|i| {
                    let mut e = vec![0.0; n];
                    e[i] = 1.0;
                    k(&e)
                })
                .collect();
            let mut b = b.to_vec();
            for c in 0..n {
                for r in c + 1..n {
                    let f = a[r][c] / a[c][c];
                    for j in c..n {
                        a[r][j] -= f * a[c][j];
                    }
                    b[r] -= f * b[c];
                }
            }
            let mut x = vec![0.0; n];
            for c in (0..n).rev() {
                x[c] = (b[c] - (c + 1..n).map(|j| a[c][j] * x[j]).sum::<f64>()) / a[c][c];
            }
            x
        };
        let kd: Vec<f64> = (0..n).map(|i| if i + 1 < n { 2.0 } else { 1.0 }).collect();
        let e = lowest(n, 3, &kd, &vec![1.0; n], solve, |x| x.to_vec()).unwrap();
        for kk in 1..=3 {
            let want = 4.0 * (((2 * kk - 1) as f64) * std::f64::consts::PI / (2.0 * (2 * n + 1) as f64)).sin().powi(2);
            let got = e.values[kk - 1];
            assert!((got - want).abs() <= 1e-12 * want, "mode {kk}: {got} vs {want}");
            // M-normalised: φᵀφ = 1.
            assert!((dot(&e.vectors[kk - 1], &e.vectors[kk - 1]) - 1.0).abs() < 1e-12);
        }
    }
}
