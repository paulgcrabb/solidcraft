//! Skyline (profile) LDLᵀ solver (new code; PyNite uses scipy's `spsolve`).
//!
//! Zero pivots (free motions of the structure) are recorded, pinned so the rest still factors,
//! and their null vectors can be recovered. A pivot is zero when it is at most 1e-10 of its own
//! column's original diagonal, or when that diagonal is itself at most 1e-14 of the largest one
//! (zero or round-off sized): per column, so a very stiff element elsewhere doesn't make a soft
//! but valid DOF look free.

use crate::error::StructError;

const ZERO_PIVOT_REL: f64 = 1e-10;
const ZERO_DIAG_REL: f64 = 1e-14;
const MAX_RECORDED: usize = 6;

pub(crate) struct Skyline {
    first_row: Vec<usize>,
    start: Vec<usize>,
    data: Vec<f64>,
    non_finite: bool,
}

impl Skyline {
    /// `first_row[j]` is the smallest row with a possibly non-zero entry in column `j` (at most `j`).
    pub(crate) fn new(first_row: Vec<usize>, cap_bytes: u64) -> Result<Skyline, StructError> {
        let too_large = || StructError::TooLarge { what: "skyline storage".into(), limit: cap_bytes };
        let mut start = Vec::with_capacity(first_row.len());
        let mut total: u64 = 0;
        for (j, &f) in first_row.iter().enumerate() {
            if f > j {
                return Err(StructError::Invalid { what: format!("skyline column {j} starts below its diagonal") });
            }
            start.push(usize::try_from(total).map_err(|_| too_large())?);
            total = total.checked_add((j - f + 1) as u64).ok_or_else(too_large)?;
            if total.checked_mul(8).is_none_or(|b| b > cap_bytes) {
                return Err(too_large());
            }
        }
        let len = usize::try_from(total).map_err(|_| too_large())?;
        Ok(Skyline { first_row, start, data: vec![0.0; len], non_finite: false })
    }

    /// Adds `v` to entry (r, c); either triangle is accepted. Entries outside the profile or the
    /// matrix are ignored; a non-finite `v` is skipped and flagged ([`Factor::non_finite`]).
    pub(crate) fn add(&mut self, r: usize, c: usize, v: f64) {
        let (r, c) = if r <= c { (r, c) } else { (c, r) };
        let Some(&f) = self.first_row.get(c) else { return };
        if r < f {
            return;
        }
        if !v.is_finite() {
            self.non_finite = true;
            return;
        }
        if let Some(x) = self.start.get(c).and_then(|s| self.data.get_mut(s + r - f)) {
            *x += v;
        }
    }

    /// The number of negative pivots of L D Lᵀ, with nothing pinned: by Sylvester's law of inertia,
    /// the number of negative eigenvalues of the matrix (for K - σM, the eigenvalues below σ: the
    /// Sturm-sequence check of a modal solve). A pivot of exactly zero counts as negative.
    pub(crate) fn negative_pivots(self) -> usize {
        let Skyline { first_row, start, mut data, .. } = self;
        let n = first_row.len();
        let at = |data: &[f64], idx: usize| data.get(idx).copied().unwrap_or(0.0);
        let mut d = vec![1.0; n];
        let mut negative = 0;
        for j in 0..n {
            let (Some(&sj), Some(&fj)) = (start.get(j), first_row.get(j)) else { continue };
            for i in fj..j {
                let (Some(&si), Some(&fi)) = (start.get(i), first_row.get(i)) else { continue };
                let mut s = at(&data, sj + i - fj);
                for k in fi.max(fj)..i {
                    s -= at(&data, si + k - fi) * at(&data, sj + k - fj);
                }
                if let Some(x) = data.get_mut(sj + i - fj) {
                    *x = s;
                }
            }
            let mut dj = at(&data, sj + j - fj);
            for i in fj..j {
                let di = d.get(i).copied().unwrap_or(1.0);
                if let Some(x) = data.get_mut(sj + i - fj) {
                    let t = *x;
                    *x = t / di;
                    dj -= *x * t;
                }
            }
            if dj <= 0.0 {
                negative += 1;
            }
            if let Some(x) = d.get_mut(j) {
                // A zero pivot would divide by zero below; any tiny value keeps its sign class.
                *x = if dj == 0.0 { -f64::MIN_POSITIVE } else { dj };
            }
        }
        negative
    }

    /// Factors K = L D Lᵀ in place. Never fails; see [`Factor`] for what it reports.
    pub(crate) fn factor(self) -> Factor {
        let Skyline { first_row, start, mut data, non_finite } = self;
        let n = first_row.len();
        let at = |data: &[f64], idx: usize| data.get(idx).copied().unwrap_or(0.0);
        let max_diag = (0..n)
            .map(|j| match (start.get(j), first_row.get(j)) {
                (Some(s), Some(f)) => at(&data, s + j - f).abs(),
                _ => 0.0,
            })
            .fold(0.0_f64, f64::max);
        let diag_floor = ZERO_DIAG_REL * max_diag;
        let mut d = vec![1.0; n];
        let mut zero_pivots = Vec::new();
        let mut zero_pivot_count = 0;
        let mut null_columns: Vec<Vec<f64>> = Vec::new();
        let mut pinned = vec![false; n];
        for j in 0..n {
            let (Some(&sj), Some(&fj)) = (start.get(j), first_row.get(j)) else { continue };
            let original: Vec<f64> = data.get(sj..sj + (j - fj)).map(<[f64]>::to_vec).unwrap_or_default();
            // Entries above the diagonal become t_i = d_i L_ji, reduced against earlier columns.
            for i in fj..j {
                let (Some(&si), Some(&fi)) = (start.get(i), first_row.get(i)) else { continue };
                if pinned.get(i).copied().unwrap_or(false) {
                    if let Some(x) = data.get_mut(sj + i - fj) {
                        *x = 0.0;
                    }
                    continue;
                }
                let mut s = at(&data, sj + i - fj);
                for k in fi.max(fj)..i {
                    s -= at(&data, si + k - fi) * at(&data, sj + k - fj);
                }
                if let Some(x) = data.get_mut(sj + i - fj) {
                    *x = s;
                }
            }
            let kjj = at(&data, sj + j - fj);
            let mut dj = kjj;
            for i in fj..j {
                let di = d.get(i).copied().unwrap_or(1.0);
                if let Some(x) = data.get_mut(sj + i - fj) {
                    let t = *x;
                    *x = t / di;
                    dj -= *x * t;
                }
            }
            if dj <= ZERO_PIVOT_REL * kjj || kjj <= diag_floor {
                zero_pivot_count += 1;
                if zero_pivots.len() < MAX_RECORDED {
                    zero_pivots.push(j);
                    null_columns.push(original);
                }
                if let Some(p) = pinned.get_mut(j) {
                    *p = true;
                }
                dj = 1.0;
                if let Some(col) = data.get_mut(sj..sj + (j - fj)) {
                    col.fill(0.0);
                }
            }
            if let Some(x) = d.get_mut(j) {
                *x = dj;
            }
        }
        Factor { first_row, start, data, d, null_columns, zero_pivots, zero_pivot_count, non_finite }
    }
}

/// A factored matrix. `zero_pivots` holds the first six zero-pivot indices and `zero_pivot_count`
/// all of them (only the recorded ones have null vectors); `non_finite` says `add` skipped a NaN
/// or infinite entry, so the matrix is not what was assembled.
pub(crate) struct Factor {
    first_row: Vec<usize>,
    start: Vec<usize>,
    data: Vec<f64>,
    d: Vec<f64>,
    /// The original (unreduced) column above the diagonal of each recorded zero pivot, parallel to `zero_pivots`.
    null_columns: Vec<Vec<f64>>,
    pub zero_pivots: Vec<usize>,
    pub zero_pivot_count: usize,
    pub non_finite: bool,
}

impl Factor {
    /// Back substitution of Lᵀ x = z in place, from column `from` down to 0.
    fn back(&self, x: &mut [f64], from: usize) {
        for j in (0..=from.min(self.d.len().saturating_sub(1))).rev() {
            let (Some(&s), Some(&f), Some(&xj)) = (self.start.get(j), self.first_row.get(j), x.get(j)) else { continue };
            for i in f..j {
                let l = self.data.get(s + i - f).copied().unwrap_or(0.0);
                if let Some(xi) = x.get_mut(i) {
                    *xi -= l * xj;
                }
            }
        }
    }

    /// Solves the leading m×m block in place: forward substitution, scale by d, back substitution.
    fn solve_leading(&self, y: &mut [f64], m: usize) {
        for j in 0..m {
            let (Some(&s), Some(&f)) = (self.start.get(j), self.first_row.get(j)) else { continue };
            let mut acc = y.get(j).copied().unwrap_or(0.0);
            for i in f..j {
                acc -= self.data.get(s + i - f).copied().unwrap_or(0.0) * y.get(i).copied().unwrap_or(0.0);
            }
            if let Some(x) = y.get_mut(j) {
                *x = acc;
            }
        }
        for (v, d) in y.iter_mut().zip(&self.d).take(m) {
            *v /= d;
        }
        self.back(y, m.saturating_sub(1));
    }

    /// Solves K x = b (b is padded or cut to the matrix size). Pinned zero-pivot directions get 0.
    pub(crate) fn solve(&self, b: &[f64]) -> Vec<f64> {
        let n = self.d.len();
        let mut y: Vec<f64> = (0..n).map(|i| b.get(i).copied().unwrap_or(0.0)).collect();
        self.solve_leading(&mut y, n);
        y
    }

    /// A vector v with v_k = 1, v_i = 0 for i > k, and K v = 0, for a recorded zero pivot k.
    /// Earlier zero pivots are held at 0 and the remaining rows above k are solved against the
    /// original column k. This is exact for a positive semi-definite K. All zeros for any `k`
    /// that is not a recorded zero pivot.
    pub(crate) fn null_vector(&self, k: usize) -> Vec<f64> {
        let mut v = vec![0.0; self.d.len()];
        let Some(pos) = self.zero_pivots.iter().position(|&z| z == k) else { return v };
        let Some(col) = self.null_columns.get(pos) else { return v };
        let Some(&f) = self.first_row.get(k) else { return v };
        for (off, c) in col.iter().enumerate() {
            let i = f + off;
            let held = self.zero_pivots.get(..pos).is_some_and(|p| p.contains(&i));
            if let Some(x) = v.get_mut(i).filter(|_| !held) {
                *x = -c;
            }
        }
        self.solve_leading(&mut v, k);
        if let Some(x) = v.get_mut(k) {
            *x = 1.0;
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// [[2,1,0],[1,0,1],[0,1,-1]] factors with pivots 2, -0.5, 1: one negative eigenvalue (its
    /// determinant, the product of the pivots, is -1).
    #[test]
    fn negative_pivots_count_negative_eigenvalues() {
        let mut k = Skyline::new(vec![0, 0, 1], 1 << 20).unwrap();
        for (r, c, v) in [(0, 0, 2.0), (0, 1, 1.0), (1, 1, 0.0), (1, 2, 1.0), (2, 2, -1.0)] {
            k.add(r, c, v);
        }
        assert_eq!(k.negative_pivots(), 1);
        let mut spd = Skyline::new(vec![0, 0], 1 << 20).unwrap();
        for (r, c, v) in [(0, 0, 4.0), (0, 1, 1.0), (1, 1, 3.0)] {
            spd.add(r, c, v);
        }
        assert_eq!(spd.negative_pivots(), 0);
    }

    /// Skyline plus dense copy of a symmetric matrix given as upper-triangle entries.
    fn build(n: usize, entries: &[(usize, usize, f64)]) -> (Skyline, Vec<Vec<f64>>) {
        let mut dense = vec![vec![0.0; n]; n];
        let mut first: Vec<usize> = (0..n).collect();
        for &(r, c, v) in entries {
            let (r, c) = (r.min(c), r.max(c));
            first[c] = first[c].min(r);
            dense[r][c] += v;
            if r != c {
                dense[c][r] += v;
            }
        }
        let mut sky = Skyline::new(first, u64::MAX).unwrap();
        for &(r, c, v) in entries {
            sky.add(r, c, v);
        }
        (sky, dense)
    }

    fn matvec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
        a.iter().map(|row| row.iter().zip(x).map(|(p, q)| p * q).sum()).collect()
    }

    fn norm(x: &[f64]) -> f64 {
        x.iter().map(|v| v * v).sum::<f64>().sqrt()
    }

    #[allow(clippy::needless_range_loop)]
    fn dense_solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
        let n = b.len();
        for k in 0..n {
            let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap();
            a.swap(k, p);
            b.swap(k, p);
            for i in k + 1..n {
                let m = a[i][k] / a[k][k];
                for c in k..n {
                    a[i][c] -= m * a[k][c];
                }
                b[i] -= m * b[k];
            }
        }
        let mut x = vec![0.0; n];
        for i in (0..n).rev() {
            let s: f64 = (i + 1..n).map(|c| a[i][c] * x[c]).sum();
            x[i] = (b[i] - s) / a[i][i];
        }
        x
    }

    #[test]
    fn solves_spd_banded() {
        let n = 200;
        let mut e = Vec::new();
        for i in 0..n {
            e.push((i, i, 6.0 + (i % 7) as f64));
            for (w, v) in [(1, -2.0), (2, 0.5), (3, -0.25)] {
                if i + w < n {
                    e.push((i, i + w, v));
                }
            }
        }
        let (sky, dense) = build(n, &e);
        let b: Vec<f64> = (0..n).map(|i| ((i * 13) % 17) as f64 - 8.0).collect();
        let f = sky.factor();
        assert!(f.zero_pivots.is_empty() && !f.non_finite);
        let x = f.solve(&b);
        let want = dense_solve(dense, b);
        let err = x.iter().zip(&want).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err <= 1e-10 * norm(&want), "err {err}");
    }

    #[test]
    fn detects_single_zero_pivot() {
        // Free-free pair of springs: three nodes in a line.
        let (sky, _) = build(3, &[(0, 0, 1.0), (0, 1, -1.0), (1, 1, 3.0), (1, 2, -2.0), (2, 2, 2.0)]);
        let f = sky.factor();
        assert_eq!(f.zero_pivots, vec![2]);
        assert_eq!(f.zero_pivot_count, 1);
    }

    #[test]
    fn null_vector_is_in_kernel() {
        let (sky, k) = build(4, &[(0, 0, 1.0), (0, 1, -1.0), (1, 1, 3.0), (1, 2, -2.0), (2, 2, 5.0), (2, 3, -3.0), (3, 3, 3.0)]);
        let f = sky.factor();
        assert_eq!(f.zero_pivots, vec![3]);
        let v = f.null_vector(3);
        let knorm = k.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
        assert!(norm(&v) > 0.5);
        assert!(norm(&matvec(&k, &v)) <= 1e-9 * knorm * norm(&v));
        assert!(f.null_vector(0).iter().all(|&x| x == 0.0), "not a zero pivot");
    }

    /// Free pin-jointed bar framework: unit-stiffness axial bars between nodes of dimension `dim`.
    fn bars(dim: usize, nodes: &[[f64; 3]], pairs: &[(usize, usize)]) -> (Skyline, Vec<Vec<f64>>) {
        let mut e = Vec::new();
        for &(a, b) in pairs {
            let d: Vec<f64> = (0..dim).map(|i| nodes[b][i] - nodes[a][i]).collect();
            let len2: f64 = d.iter().map(|x| x * x).sum();
            let mut t = vec![0.0; 2 * dim];
            for i in 0..dim {
                t[i] = -d[i];
                t[dim + i] = d[i];
            }
            let dof = |i: usize| if i < dim { a * dim + i } else { b * dim + i - dim };
            for i in 0..2 * dim {
                for j in 0..2 * dim {
                    if dof(i) <= dof(j) {
                        e.push((dof(i), dof(j), t[i] * t[j] / len2));
                    }
                }
            }
        }
        build(nodes.len() * dim, &e)
    }

    #[test]
    fn null_vectors_exact_for_coupled_nullity() {
        let tri = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let tet = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.3, 0.2, 1.0]];
        let cases = [(bars(2, &tri, &[(0, 1), (1, 2), (0, 2)]), 3), (bars(3, &tet, &[(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]), 6)];
        for ((sky, k), nullity) in cases {
            let f = sky.factor();
            assert_eq!(f.zero_pivot_count, nullity);
            assert_eq!(f.zero_pivots.len(), nullity);
            let knorm = k.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
            for &p in &f.zero_pivots {
                let v = f.null_vector(p);
                assert!(norm(&v) >= 1.0);
                assert!(norm(&matvec(&k, &v)) <= 1e-9 * knorm * norm(&v), "pivot {p}");
            }
        }
    }

    #[test]
    fn zero_pivots_beyond_six_are_counted() {
        let (sky, _) = build(8, &(0..8).map(|i| (i, i, if i == 0 { 1.0 } else { 0.0 })).collect::<Vec<_>>());
        let f = sky.factor();
        assert_eq!(f.zero_pivots.len(), 6);
        assert_eq!(f.zero_pivot_count, 7);
    }

    #[test]
    fn non_finite_and_out_of_range_entries_never_panic() {
        let (mut sky, _) = build(2, &[(0, 0, 1.0), (1, 1, 1.0)]);
        sky.add(0, 1, 5.0); // above the profile
        sky.add(9, 9, 1.0);
        assert!(!sky.factor().non_finite);
        let (mut sky, _) = build(2, &[(0, 0, 1.0), (1, 1, 1.0)]);
        sky.add(1, 1, f64::NAN);
        let f = sky.factor();
        assert!(f.non_finite);
        assert_eq!(f.solve(&[1.0]).len(), 2);
        assert!(f.null_vector(99).iter().all(|&x| x == 0.0));
    }

    #[test]
    fn rejects_bad_profile() {
        assert!(matches!(Skyline::new(vec![0, 2], 1 << 20), Err(StructError::Invalid { .. })));
    }

    #[test]
    fn storage_cap_refuses_before_allocating() {
        let r = Skyline::new(vec![0; 10_000], 1024);
        assert!(matches!(r, Err(StructError::TooLarge { .. })));
    }
}
