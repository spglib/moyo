use nalgebra::base::allocator::Allocator;
use nalgebra::{DefaultAllocator, Dim, DimMin, OMatrix};

use super::SNF;
use super::bigint::BigInt;

#[derive(Clone, Debug)]
struct BigMat {
    nrows: usize,
    ncols: usize,
    rows: Vec<Vec<BigInt>>,
}

impl BigMat {
    fn identity(n: usize) -> Self {
        let mut rows = vec![vec![BigInt::ZERO; n]; n];
        for (i, row) in rows.iter_mut().enumerate() {
            row[i] = BigInt::one();
        }
        Self {
            nrows: n,
            ncols: n,
            rows,
        }
    }

    fn from_omatrix<M: Dim, N: Dim>(mat: &OMatrix<i32, M, N>) -> Self
    where
        DefaultAllocator: Allocator<M, N>,
    {
        let (nrows, ncols) = mat.shape();
        let rows = (0..nrows)
            .map(|i| (0..ncols).map(|j| BigInt::from_i32(mat[(i, j)])).collect())
            .collect();
        Self { nrows, ncols, rows }
    }

    fn try_to_omatrix<M: Dim, N: Dim>(&self, m: M, n: N) -> Option<OMatrix<i32, M, N>>
    where
        DefaultAllocator: Allocator<M, N>,
    {
        let mut out = OMatrix::<i32, M, N>::zeros_generic(m, n);
        for i in 0..self.nrows {
            for j in 0..self.ncols {
                out[(i, j)] = self.rows[i][j].try_to_i32()?;
            }
        }
        Some(out)
    }

    fn fits_in_i32(&self) -> bool {
        self.rows
            .iter()
            .all(|row| row.iter().all(|v| v.try_to_i32().is_some()))
    }

    fn max_abs(&self) -> BigInt {
        let mut best = BigInt::ZERO;
        for row in &self.rows {
            for val in row {
                let a = val.abs();
                if a > best {
                    best = a;
                }
            }
        }
        best
    }

    fn transpose(&self) -> Self {
        let rows = (0..self.ncols)
            .map(|j| (0..self.nrows).map(|i| self.rows[i][j].clone()).collect())
            .collect();
        Self {
            nrows: self.ncols,
            ncols: self.nrows,
            rows,
        }
    }

    fn matmul(&self, other: &Self) -> Self {
        debug_assert_eq!(self.ncols, other.nrows);
        let mut rows = vec![vec![BigInt::ZERO; other.ncols]; self.nrows];
        for i in 0..self.nrows {
            for k in 0..self.ncols {
                let aik = &self.rows[i][k];
                if aik.is_zero() {
                    continue;
                }
                for j in 0..other.ncols {
                    rows[i][j].add_mul_assign(aik, &other.rows[k][j]);
                }
            }
        }
        Self {
            nrows: self.nrows,
            ncols: other.ncols,
            rows,
        }
    }

    fn sub_row(&mut self, target: usize, source: usize, k: &BigInt) {
        if k.is_zero() {
            return;
        }
        debug_assert_ne!(target, source);
        let src = self.rows[source].clone();
        for (dst_val, src_val) in self.rows[target].iter_mut().zip(src.iter()) {
            dst_val.sub_mul_assign(k, src_val);
        }
    }

    fn is_diagonal(&self) -> bool {
        for (i, row) in self.rows.iter().enumerate() {
            for (j, val) in row.iter().enumerate() {
                if i != j && !val.is_zero() {
                    return false;
                }
            }
        }
        true
    }
}

fn dot(a: &[BigInt], b: &[BigInt]) -> BigInt {
    let mut sum = BigInt::ZERO;
    for (x, y) in a.iter().zip(b.iter()) {
        sum.add_mul_assign(x, y);
    }
    sum
}

fn first_nonzero(row: &[BigInt]) -> usize {
    row.iter().position(|x| !x.is_zero()).unwrap_or(row.len())
}

fn vec_gcd(vals: &[BigInt]) -> BigInt {
    vals.iter()
        .fold(BigInt::ZERO, |acc, v| BigInt::gcd(&acc, v))
}

fn sub_vec_mul(dst: &mut [BigInt], src: &[BigInt], k: &BigInt) {
    if k.is_zero() {
        return;
    }
    for (a, b) in dst.iter_mut().zip(src.iter()) {
        a.sub_mul_assign(k, b);
    }
}

fn add_vec_mul(dst: &mut [BigInt], src: &[BigInt], k: &BigInt) {
    if k.is_zero() {
        return;
    }
    for (a, b) in dst.iter_mut().zip(src.iter()) {
        a.add_mul_assign(k, b);
    }
}

/// Exact integral LLL reduction (de Weger / Cohen Algorithm 2.6.7, delta = 3/4).
///
/// Reduces linearly independent `rows` in place and returns `(t, d, lam)` where
/// `new_rows = t * old_rows` with unimodular `t`, and `(d, lam)` is the exact integral
/// Gram-Schmidt data (`d[0] = 1`, `d[i + 1] = det(G_{0..=i})`, `lam[i][j] = d[j + 1] * mu_{i,j}`).
fn exact_lll_rows(rows: &mut [Vec<BigInt>]) -> (Vec<Vec<BigInt>>, Vec<BigInt>, Vec<Vec<BigInt>>) {
    let k_len = rows.len();
    let mut t_mat = vec![vec![BigInt::ZERO; k_len]; k_len];
    for (i, row) in t_mat.iter_mut().enumerate() {
        row[i] = BigInt::one();
    }
    if k_len == 0 {
        return (t_mat, vec![BigInt::one()], Vec::new());
    }
    if k_len == 1 {
        let d1 = dot(&rows[0], &rows[0]);
        return (t_mat, vec![BigInt::one(), d1], vec![vec![BigInt::ZERO]]);
    }

    let mut d = vec![BigInt::one(); k_len + 1];
    let mut lam = vec![vec![BigInt::ZERO; k_len]; k_len];

    let compute_gs_row =
        |i: usize, rows: &[Vec<BigInt>], d: &mut [BigInt], lam: &mut [Vec<BigInt>]| {
            for j in 0..=i {
                let mut u = dot(&rows[i], &rows[j]);
                for t in 0..j {
                    let num = d[t + 1].mul(&u).sub(&lam[i][t].mul(&lam[j][t]));
                    u = num.div_exact(&d[t]);
                }
                if j < i {
                    lam[i][j] = u;
                } else {
                    debug_assert!(!u.is_zero(), "LLL input rows must be linearly independent");
                    d[i + 1] = u;
                }
            }
        };

    compute_gs_row(0, rows, &mut d, &mut lam);
    let mut k = 1usize;
    let mut k_max = 0usize;

    let reduce = |k: usize,
                  l: usize,
                  rows: &mut [Vec<BigInt>],
                  t_mat: &mut [Vec<BigInt>],
                  d: &[BigInt],
                  lam: &mut [Vec<BigInt>]| {
        if lam[k][l].abs().mul_u32(2) > d[l + 1] {
            let q = lam[k][l].round_div(&d[l + 1]);
            let (left_r, right_r) = rows.split_at_mut(k);
            sub_vec_mul(&mut right_r[0], &left_r[l], &q);
            let (left_t, right_t) = t_mat.split_at_mut(k);
            sub_vec_mul(&mut right_t[0], &left_t[l], &q);

            lam[k][l].sub_mul_assign(&q, &d[l + 1]);
            let (left_lam, right_lam) = lam.split_at_mut(k);
            for j in 0..l {
                right_lam[0][j].sub_mul_assign(&q, &left_lam[l][j]);
            }
        }
    };

    while k < k_len {
        if k > k_max {
            k_max = k;
            compute_gs_row(k, rows, &mut d, &mut lam);
        }
        reduce(k, k - 1, rows, &mut t_mat, &d, &mut lam);

        // Lovasz condition: 4 * (d[k+1]*d[k-1] + lam[k][k-1]^2) < 3 * d[k]^2
        let lam_old = lam[k][k - 1].clone();
        let b_num = d[k + 1].mul(&d[k - 1]).add(&lam_old.mul(&lam_old));
        let lhs = b_num.mul_u32(4);
        let rhs = d[k].mul(&d[k]).mul_u32(3);
        if lhs < rhs {
            rows.swap(k, k - 1);
            t_mat.swap(k, k - 1);
            for j in 0..k - 1 {
                let tmp = lam[k][j].clone();
                lam[k][j] = lam[k - 1][j].clone();
                lam[k - 1][j] = tmp;
            }
            let b = b_num.div_exact(&d[k]);
            for lam_i in lam.iter_mut().take(k_max + 1).skip(k + 1) {
                let t0 = lam_i[k - 1].clone();
                let t1 = lam_i[k].clone();
                lam_i[k - 1] = d[k - 1].mul(&t1).add(&lam_old.mul(&t0)).div_exact(&d[k]);
                lam_i[k] = d[k + 1].mul(&t0).sub(&lam_old.mul(&t1)).div_exact(&d[k]);
            }
            d[k] = b;
            k = 1.max(k - 1);
        } else {
            for l in (0..k - 1).rev() {
                reduce(k, l, rows, &mut t_mat, &d, &mut lam);
            }
            k += 1;
        }
    }

    (t_mat, d, lam)
}

/// Exact integral Babai nearest-plane size reduction of `v` against `basis`, returning the
/// integer coefficients `q_j` subtracted in the `basis` coordinates (`v_new = v_old - sum q_j b_j`).
fn exact_babai_reduce_with_coeffs(
    v: &mut [BigInt],
    basis: &[Vec<BigInt>],
    d: &[BigInt],
    lam: &[Vec<BigInt>],
) -> Vec<BigInt> {
    let r = basis.len();
    if r == 0 {
        return Vec::new();
    }
    let mut u_proj = vec![BigInt::ZERO; r];
    for j in 0..r {
        let mut u = dot(v, &basis[j]);
        for t in 0..j {
            let num = d[t + 1].mul(&u).sub(&u_proj[t].mul(&lam[j][t]));
            u = num.div_exact(&d[t]);
        }
        u_proj[j] = u;
    }
    let mut qs = vec![BigInt::ZERO; r];
    for j in (0..r).rev() {
        if u_proj[j].abs().mul_u32(2) > d[j + 1] {
            let q = u_proj[j].round_div(&d[j + 1]);
            sub_vec_mul(v, &basis[j], &q);
            u_proj[j].sub_mul_assign(&q, &d[j + 1]);
            for t in 0..j {
                u_proj[t].sub_mul_assign(&q, &lam[j][t]);
            }
            qs[j] = q;
        }
    }
    qs
}

/// Exact integral Babai nearest-plane size reduction of `v` against `basis`.
fn exact_babai_reduce(v: &mut [BigInt], basis: &[Vec<BigInt>], d: &[BigInt], lam: &[Vec<BigInt>]) {
    let _ = exact_babai_reduce_with_coeffs(v, basis, d, lam);
}

/// Havas-Majewski-Matthews exact integral LLL-based row Hermite normal form.
///
/// Transforms `h` into upper-triangular centered row HNF with positive pivots and `m - r`
/// trailing zero rows, applying the same unimodular row operations to `l`. The rows of `l`
/// corresponding to the zero rows of `h` are LLL-reduced, and all remaining rows of `l` are
/// size-reduced against that kernel basis. Returns the rank `r`.
fn exact_lll_row_hnf(h: &mut BigMat, l: &mut BigMat) -> usize {
    let m = h.nrows;
    let n = h.ncols;
    if m == 0 || n == 0 {
        return 0;
    }

    // Leading rows `0..z` are zero rows of `h`, kept LLL-reduced in `l` with exact GS data.
    let mut d_gs: Vec<BigInt> = vec![BigInt::one()];
    let mut lam_gs: Vec<Vec<BigInt>> = Vec::new();
    let mut z = 0usize;

    let lll_insert_zero_row = |h: &mut BigMat,
                               l: &mut BigMat,
                               z: &mut usize,
                               d_gs: &mut Vec<BigInt>,
                               lam_gs: &mut Vec<Vec<BigInt>>| {
        let idx = *z;
        let mut lam_row = vec![BigInt::ZERO; idx + 1];
        for j in 0..idx {
            let mut u = dot(&l.rows[idx], &l.rows[j]);
            for t in 0..j {
                let num = d_gs[t + 1].mul(&u).sub(&lam_row[t].mul(&lam_gs[j][t]));
                u = num.div_exact(&d_gs[t]);
            }
            lam_row[j] = u;
        }
        let mut diag_u = dot(&l.rows[idx], &l.rows[idx]);
        for t in 0..idx {
            let num = d_gs[t + 1].mul(&diag_u).sub(&lam_row[t].mul(&lam_row[t]));
            diag_u = num.div_exact(&d_gs[t]);
        }
        lam_gs.push(lam_row);
        d_gs.push(diag_u);
        *z += 1;

        if *z <= 1 {
            return;
        }
        let cur_z = *z;
        let mut k = cur_z - 1;
        while k < cur_z {
            if lam_gs[k][k - 1].abs().mul_u32(2) > d_gs[k] {
                let q = lam_gs[k][k - 1].round_div(&d_gs[k]);
                l.sub_row(k, k - 1, &q);
                lam_gs[k][k - 1].sub_mul_assign(&q, &d_gs[k]);
                let (left_lam, right_lam) = lam_gs.split_at_mut(k);
                for j in 0..k - 1 {
                    right_lam[0][j].sub_mul_assign(&q, &left_lam[k - 1][j]);
                }
            }

            let lam_old = lam_gs[k][k - 1].clone();
            let b_num = d_gs[k + 1].mul(&d_gs[k - 1]).add(&lam_old.mul(&lam_old));
            if b_num.mul_u32(4) < d_gs[k].mul(&d_gs[k]).mul_u32(3) {
                h.rows.swap(k, k - 1);
                l.rows.swap(k, k - 1);
                for j in 0..k - 1 {
                    let tmp = lam_gs[k][j].clone();
                    lam_gs[k][j] = lam_gs[k - 1][j].clone();
                    lam_gs[k - 1][j] = tmp;
                }
                let b = b_num.div_exact(&d_gs[k]);
                for lam_i in lam_gs.iter_mut().take(cur_z).skip(k + 1) {
                    let t0 = lam_i[k - 1].clone();
                    let t1 = lam_i[k].clone();
                    lam_i[k - 1] = d_gs[k - 1]
                        .mul(&t1)
                        .add(&lam_old.mul(&t0))
                        .div_exact(&d_gs[k]);
                    lam_i[k] = d_gs[k + 1]
                        .mul(&t0)
                        .sub(&lam_old.mul(&t1))
                        .div_exact(&d_gs[k]);
                }
                d_gs[k] = b;
                k = 1.max(k - 1);
            } else {
                for l_idx in (0..k - 1).rev() {
                    if lam_gs[k][l_idx].abs().mul_u32(2) > d_gs[l_idx + 1] {
                        let q = lam_gs[k][l_idx].round_div(&d_gs[l_idx + 1]);
                        l.sub_row(k, l_idx, &q);
                        lam_gs[k][l_idx].sub_mul_assign(&q, &d_gs[l_idx + 1]);
                        let (left_lam, right_lam) = lam_gs.split_at_mut(k);
                        for j in 0..l_idx {
                            right_lam[0][j].sub_mul_assign(&q, &left_lam[l_idx][j]);
                        }
                    }
                }
                k += 1;
            }
        }
    };

    if first_nonzero(&h.rows[0]) == n {
        lll_insert_zero_row(h, l, &mut z, &mut d_gs, &mut lam_gs);
    }

    let mut k = 1.max(z);
    while k < m {
        let mut ck = first_nonzero(&h.rows[k]);
        for j in (z..k).rev() {
            let cj = first_nonzero(&h.rows[j]);
            if ck <= cj && !h.rows[k][cj].is_zero() {
                let q = h.rows[k][cj].round_div(&h.rows[j][cj]);
                if !q.is_zero() {
                    h.sub_row(k, j, &q);
                    l.sub_row(k, j, &q);
                    ck = first_nonzero(&h.rows[k]);
                }
            }
        }

        if z > 0 {
            let (kern, rest) = l.rows.split_at_mut(z);
            exact_babai_reduce(&mut rest[k - z], kern, &d_gs, &lam_gs);
        }

        ck = first_nonzero(&h.rows[k]);
        if ck == n {
            h.rows[z..=k].rotate_right(1);
            l.rows[z..=k].rotate_right(1);
            lll_insert_zero_row(h, l, &mut z, &mut d_gs, &mut lam_gs);
            k += 1;
            continue;
        }

        if k == z {
            k += 1;
            continue;
        }

        let ckm1 = first_nonzero(&h.rows[k - 1]);
        if ck > ckm1 || (ck == ckm1 && ck < n) {
            h.rows.swap(k, k - 1);
            l.rows.swap(k, k - 1);
            k = z.max(k - 1);
        } else {
            k += 1;
        }
    }

    let r = m - z;
    h.rows[z..].reverse();
    l.rows[z..].reverse();
    h.rows.rotate_left(z);
    l.rows.rotate_left(z);

    for i in 0..r {
        let c = first_nonzero(&h.rows[i]);
        if h.rows[i][c].is_neg() {
            for val in &mut h.rows[i] {
                val.neg_assign();
            }
            for val in &mut l.rows[i] {
                val.neg_assign();
            }
        }
        for j in 0..i {
            if !h.rows[j][c].is_zero() {
                let q = h.rows[j][c].round_div(&h.rows[i][c]);
                if !q.is_zero() {
                    h.sub_row(j, i, &q);
                    l.sub_row(j, i, &q);
                }
            }
        }
    }

    if z > 0 {
        let (active, kern) = l.rows.split_at_mut(r);
        for row in active {
            exact_babai_reduce(row, kern, &d_gs, &lam_gs);
        }
    }

    r
}

/// Exact Smith normal form in arbitrary-precision arithmetic by alternating row and column
/// LLL-HNF steps with divisibility repair.
fn raw_snf(a: &BigMat) -> (BigMat, BigMat, BigMat) {
    let (m, n) = (a.nrows, a.ncols);
    let mut d = a.clone();
    let mut l = BigMat::identity(m);
    let mut rt = BigMat::identity(n);

    let find_indivisible = |d: &BigMat, r: usize| -> Option<(usize, usize)> {
        for s in 0..r {
            for i in s + 1..r {
                let (_, rem) = d.rows[i][i].div_rem(&d.rows[s][s]);
                if !rem.is_zero() {
                    return Some((s, i));
                }
            }
        }
        None
    };

    let neg_one = BigInt::from_i32(-1);
    loop {
        let r = exact_lll_row_hnf(&mut d, &mut l);
        if d.is_diagonal() {
            let Some((s, i)) = find_indivisible(&d, r) else {
                break;
            };
            d.sub_row(s, i, &neg_one);
            l.sub_row(s, i, &neg_one);
        }

        let mut dt = d.transpose();
        let r = exact_lll_row_hnf(&mut dt, &mut rt);
        d = dt.transpose();
        if d.is_diagonal() {
            let Some((s, i)) = find_indivisible(&d, r) else {
                break;
            };
            d.sub_row(s, i, &neg_one);
            l.sub_row(s, i, &neg_one);
        }
    }

    (d, l, rt.transpose())
}

/// Exact inverse of a unimodular square matrix `u` via row HNF (`v * u == I`).
fn inv_unimodular(u: &BigMat) -> BigMat {
    let n = u.nrows;
    let mut h = u.clone();
    let mut v = BigMat::identity(n);
    let r = exact_lll_row_hnf(&mut h, &mut v);
    debug_assert_eq!(r, n);
    v
}

/// Complete `t <= n` primitive length-`n` column vectors to an `n x n` unimodular matrix `R`
/// whose last `t` columns are `cols` and whose first `n - t` columns are LLL-short.
fn complete_primitive_cols(cols: &[Vec<BigInt>], n: usize) -> BigMat {
    let t = cols.len();
    if t == 0 {
        return BigMat::identity(n);
    }
    if t == n {
        let col_mat = BigMat {
            nrows: n,
            ncols: n,
            rows: cols.to_vec(),
        };
        return col_mat.transpose();
    }

    // Solve `u * C == [I_t; 0]` where columns of `C` are `cols`.
    let c_rows = (0..n)
        .map(|i| (0..t).map(|j| cols[j][i].clone()).collect())
        .collect();
    let mut c_mat = BigMat {
        nrows: n,
        ncols: t,
        rows: c_rows,
    };
    let mut u = BigMat::identity(n);
    let r = exact_lll_row_hnf(&mut c_mat, &mut u);
    debug_assert_eq!(r, t);

    // First `t` columns of `u^{-1}` are `cols`; last `n - t` columns form a completion `Y`.
    let u_inv = inv_unimodular(&u);
    let mut y_rows: Vec<Vec<BigInt>> = (0..n - t)
        .map(|j| (0..n).map(|i| u_inv.rows[i][t + j].clone()).collect())
        .collect();

    exact_lll_rows(&mut y_rows);
    let mut cols_lll = cols.to_vec();
    let (_, d_c, lam_c) = exact_lll_rows(&mut cols_lll);
    for y in &mut y_rows {
        exact_babai_reduce(y, &cols_lll, &d_c, &lam_c);
    }
    exact_lll_rows(&mut y_rows);

    let mut all_cols = y_rows;
    all_cols.extend_from_slice(cols);
    BigMat {
        nrows: n,
        ncols: n,
        rows: all_cols,
    }
    .transpose()
}

/// Pick a short vector from the LLL-reduced basis of `Lambda(d_k)` (or a short combination of
/// its vectors) whose active-block coordinates `gamma` satisfy `gcd(gamma) == 1`.
fn find_primitive_vector(
    basis: &[Vec<BigInt>],
    t_mat: &[Vec<BigInt>],
    dk: &BigInt,
    diag: &[BigInt],
    k: usize,
    fallback_u: &[BigInt],
) -> Vec<BigInt> {
    let scales: Vec<BigInt> = (0..=k).map(|j| dk.div_exact(&diag[j])).collect();
    let gammas: Vec<Vec<BigInt>> = t_mat
        .iter()
        .map(|t_row| (0..=k).map(|j| t_row[j].mul(&scales[j])).collect())
        .collect();

    // Fast path: first (shortest) basis vector already primitive modulo fixed columns.
    for (idx, gm) in gammas.iter().enumerate() {
        if vec_gcd(gm).is_one() {
            return basis[idx].clone();
        }
    }

    // Greedy GCD descent from the vector with smallest nonzero gcd(gamma).
    let mut best_idx = None;
    let mut best_g: Option<BigInt> = None;
    for (idx, gm) in gammas.iter().enumerate() {
        let g = vec_gcd(gm);
        if !g.is_zero() && best_g.as_ref().is_none_or(|bg| g < *bg) {
            best_g = Some(g);
            best_idx = Some(idx);
        }
    }
    let Some(start_idx) = best_idx else {
        return fallback_u.to_vec();
    };

    let mut v = basis[start_idx].clone();
    let mut gv = gammas[start_idx].clone();
    let mut g = best_g.unwrap();

    while !g.is_one() {
        let mut improved = false;
        for (idx, gi) in gammas.iter().enumerate() {
            let gi_g = vec_gcd(gi);
            let target = BigInt::gcd(&g, &gi_g);
            if target >= g {
                continue;
            }

            let mut candidates: Vec<BigInt> = [1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 7, -7, 11, -11]
                .into_iter()
                .map(BigInt::from_i32)
                .collect();
            if let Some(pos) = gi.iter().position(|x| !x.is_zero()) {
                let q0 = gv[pos].round_div(&gi[pos]);
                let neg_q0 = BigInt::ZERO.sub(&q0);
                for delta in [-1, 0, 1] {
                    candidates.push(neg_q0.add(&BigInt::from_i32(delta)));
                }
            }

            let mut best_pair: Option<(BigInt, BigInt)> = None;
            let mut best_new_g = g.clone();
            let one = BigInt::one();
            for s in candidates {
                if s.is_zero() {
                    continue;
                }
                let mut cand = gv.clone();
                add_vec_mul(&mut cand, gi, &s);
                let cg = vec_gcd(&cand);
                if !cg.is_zero() && cg < best_new_g {
                    best_new_g = cg;
                    best_pair = Some((one.clone(), s));
                    if best_new_g == target {
                        break;
                    }
                }
            }

            if best_pair.is_none() {
                let (ea, eb) = extended_gcd(&g, &gi_g);
                for (a_cand, b_cand) in [(ea.clone(), eb.clone()), (ea, BigInt::ZERO.sub(&eb))] {
                    let mut cand: Vec<BigInt> = gv.iter().map(|x| x.mul(&a_cand)).collect();
                    add_vec_mul(&mut cand, gi, &b_cand);
                    let cg = vec_gcd(&cand);
                    if !cg.is_zero() && cg < best_new_g {
                        best_new_g = cg;
                        best_pair = Some((a_cand, b_cand));
                        break;
                    }
                }
            }

            if let Some((a, b)) = best_pair {
                if !a.is_one() {
                    for x in &mut v {
                        *x = x.mul(&a);
                    }
                    for x in &mut gv {
                        *x = x.mul(&a);
                    }
                }
                add_vec_mul(&mut v, &basis[idx], &b);
                add_vec_mul(&mut gv, gi, &b);
                g = best_new_g;
                improved = true;
                break;
            }
        }
        if !improved {
            return fallback_u.to_vec();
        }
    }

    v
}

/// Returns `(a, b)` such that `a * x + b * y == gcd(x, y)` for nonnegative `x, y`.
fn extended_gcd(x: &BigInt, y: &BigInt) -> (BigInt, BigInt) {
    let mut old_r = x.abs();
    let mut r = y.abs();
    let mut old_s = BigInt::one();
    let mut s = BigInt::ZERO;
    let mut old_t = BigInt::ZERO;
    let mut t = BigInt::one();
    while !r.is_zero() {
        let (q, rem) = old_r.div_rem(&r);
        old_r = r;
        r = rem;
        let next_s = old_s.sub(&q.mul(&s));
        old_s = s;
        s = next_s;
        let next_t = old_t.sub(&q.mul(&t));
        old_t = t;
        t = next_t;
    }
    (old_s, old_t)
}

/// Given an exact SNF `d` of `a` and a valid unimodular right multiplier `r0`, construct small
/// unimodular `(l, r)` with `l * a * r == d` by LLL-reducing the filtration
/// `Lambda(d_k) = { v in Z^n : a * v in d_k * Z^m }` from `d_{r-1}` down to `d_0`, then solving
/// `l * ((a * r_{0..r}) * D_r^{-1}) == [I_r; 0]` via exact LLL-HNF.
fn short_snf_one_side(a: &BigMat, d: &BigMat, r0: &BigMat) -> (BigMat, BigMat) {
    let (m, n) = (a.nrows, a.ncols);
    let r = (0..m.min(n)).filter(|&i| !d.rows[i][i].is_zero()).count();
    if r == 0 {
        return (BigMat::identity(m), BigMat::identity(n));
    }

    let diag: Vec<BigInt> = (0..r).map(|i| d.rows[i][i].clone()).collect();
    let rt = r0.transpose();

    let mut kern: Vec<Vec<BigInt>> = rt.rows[r..].to_vec();
    exact_lll_rows(&mut kern);

    let mut u: Vec<Vec<BigInt>> = rt.rows[..r].to_vec();
    let mut fixed_rev: Vec<Vec<BigInt>> = kern.into_iter().rev().collect();

    let solve_left = |r_mat: &BigMat| -> BigMat {
        let ar = a.matmul(r_mat);
        let pr_rows = (0..m)
            .map(|i| (0..r).map(|j| ar.rows[i][j].div_exact(&diag[j])).collect())
            .collect();
        let mut pr = BigMat {
            nrows: m,
            ncols: r,
            rows: pr_rows,
        };
        let mut l_mat = BigMat::identity(m);
        let rr = exact_lll_row_hnf(&mut pr, &mut l_mat);
        debug_assert_eq!(rr, r);
        l_mat
    };

    for k in (0..r).rev() {
        let dk = &diag[k];
        if dk.is_one() {
            let mut fixed = fixed_rev;
            fixed.reverse();
            let r_mat = complete_primitive_cols(&fixed, n);
            let l_mat = solve_left(&r_mat);
            return (l_mat, r_mat);
        }

        let mut fixed_cols = fixed_rev.clone();
        fixed_cols.reverse();

        let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(n);
        for j in 0..k {
            let scale = dk.div_exact(&diag[j]);
            basis.push(u[j].iter().map(|x| x.mul(&scale)).collect());
        }
        basis.push(u[k].clone());
        basis.extend(fixed_cols);

        let (t_mat, _, _) = exact_lll_rows(&mut basis);
        let chosen = find_primitive_vector(&basis, &t_mat, dk, &diag, k, &u[k]);
        fixed_rev.push(chosen);

        if k == 0 || diag[k - 1].is_one() {
            continue;
        }

        // Rebuild a valid active basis `u[0..k]` for the remaining invariant factors `diag[0..k]`.
        let mut cur_fixed = fixed_rev.clone();
        cur_fixed.reverse();
        let r_tmp = complete_primitive_cols(&cur_fixed, n);

        let num_fixed_active = r - k;
        let p_fixed_rows = (0..m)
            .map(|i| {
                (0..num_fixed_active)
                    .map(|idx_f| {
                        let c = &cur_fixed[idx_f];
                        let df = &diag[k + idx_f];
                        dot(&a.rows[i], c).div_exact(df)
                    })
                    .collect()
            })
            .collect();
        let mut pf = BigMat {
            nrows: m,
            ncols: num_fixed_active,
            rows: p_fixed_rows,
        };
        let mut q_left = BigMat::identity(m);
        let rf = exact_lll_row_hnf(&mut pf, &mut q_left);
        debug_assert_eq!(rf, num_fixed_active);

        let qar = q_left.matmul(&a.matmul(&r_tmp));
        let bot_rows = (num_fixed_active..m)
            .map(|i| qar.rows[i][..k].to_vec())
            .collect();
        let bot = BigMat {
            nrows: m - num_fixed_active,
            ncols: k,
            rows: bot_rows,
        };
        let (_, _, r_bot) = raw_snf(&bot);

        let y_rows = (0..n).map(|i| r_tmp.rows[i][..k].to_vec()).collect();
        let y_mat = BigMat {
            nrows: n,
            ncols: k,
            rows: y_rows,
        };
        u = y_mat.matmul(&r_bot).transpose().rows;
    }

    let mut fixed = fixed_rev;
    fixed.reverse();
    let r_mat = BigMat {
        nrows: n,
        ncols: n,
        rows: fixed,
    }
    .transpose();
    let l_mat = solve_left(&r_mat);
    (l_mat, r_mat)
}

/// Reduce active rows `1..rank` of `l` modulo the stabilizer lattice
/// `{(d_i / d_j) * l[j] : j < i} U {l[k] : k >= rank}`, applying the compensating column
/// updates `r[:, j] += c_j * r[:, i]` so `l * a * r == d` and unimodularity hold identically.
fn stabilizer_babai_reduce_left(d: &BigMat, l: &BigMat, r_mat: &BigMat) -> (BigMat, BigMat) {
    let m = l.nrows;
    let rank = (0..d.nrows.min(d.ncols))
        .filter(|&i| !d.rows[i][i].is_zero())
        .count();
    if rank <= 1 {
        return (l.clone(), r_mat.clone());
    }

    let diag: Vec<BigInt> = (0..rank).map(|i| d.rows[i][i].clone()).collect();
    let mut l_out = l.clone();
    let mut r_out = r_mat.clone();
    let kern_len = m - rank;

    for i in 1..rank {
        let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(i + kern_len);
        for j in 0..i {
            let scale = diag[i].div_exact(&diag[j]);
            basis.push(l_out.rows[j].iter().map(|x| x.mul(&scale)).collect());
        }
        basis.extend_from_slice(&l_out.rows[rank..m]);
        let (t_mat, d_gs, lam_gs) = exact_lll_rows(&mut basis);
        let mut v = l_out.rows[i].clone();
        let qs = exact_babai_reduce_with_coeffs(&mut v, &basis, &d_gs, &lam_gs);
        l_out.rows[i] = v;

        for j in 0..i {
            let mut cj = BigInt::ZERO;
            for (u, q) in qs.iter().enumerate() {
                cj.add_mul_assign(q, &t_mat[u][j]);
            }
            if !cj.is_zero() {
                for row in &mut r_out.rows {
                    let ri = row[i].clone();
                    row[j].add_mul_assign(&cj, &ri);
                }
            }
        }
    }

    (l_out, r_out)
}

/// Monotonically balance `(l, r)` using left and right stabilizer Babai sweeps.
fn balance_lr(d: &BigMat, mut l: BigMat, mut r: BigMat) -> (BigMat, BigMat) {
    let score = |a: &BigMat, b: &BigMat| a.max_abs().max(b.max_abs());
    let mut best_score = score(&l, &r);
    let dt = d.transpose();

    for _ in 0..3 {
        let mut improved = false;

        let (l_try, r_try) = stabilizer_babai_reduce_left(d, &l, &r);
        let s = score(&l_try, &r_try);
        if s < best_score {
            l = l_try;
            r = r_try;
            best_score = s;
            improved = true;
        }

        let (rt_try, lt_try) = stabilizer_babai_reduce_left(&dt, &r.transpose(), &l.transpose());
        let (l_try, r_try) = (lt_try.transpose(), rt_try.transpose());
        let s = score(&l_try, &r_try);
        if s < best_score {
            l = l_try;
            r = r_try;
            best_score = s;
            improved = true;
        }

        if !improved {
            break;
        }
    }

    (l, r)
}

/// Exact fallback for `SNF::new` when `i64` elimination overflows or produces multipliers
/// outside `i32`.
#[cold]
#[inline(never)]
pub(super) fn snf_exact<M: DimMin<N>, N: Dim>(basis: &OMatrix<i32, M, N>) -> SNF<M, N>
where
    DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
{
    let (m, n) = basis.shape_generic();
    let a = BigMat::from_omatrix(basis);
    let (d, l0, r0) = raw_snf(&a);

    let d_i32 = d
        .try_to_omatrix(m, n)
        .expect("entry of SNF should fit in i32");

    let try_right_first = || {
        let (l, r) = short_snf_one_side(&a, &d, &r0);
        balance_lr(&d, l, r)
    };
    let try_left_first = || {
        let (lt, rt) = short_snf_one_side(&a.transpose(), &d.transpose(), &l0.transpose());
        balance_lr(&d, rt.transpose(), lt.transpose())
    };

    let (l_first, r_first) = if a.ncols <= a.nrows {
        try_right_first()
    } else {
        try_left_first()
    };

    let (l_best, r_best) = if l_first.fits_in_i32() && r_first.fits_in_i32() {
        (l_first, r_first)
    } else {
        let (l_second, r_second) = if a.ncols <= a.nrows {
            try_left_first()
        } else {
            try_right_first()
        };
        if l_second.fits_in_i32() && r_second.fits_in_i32() {
            (l_second, r_second)
        } else if l0.fits_in_i32() && r0.fits_in_i32() {
            (l0, r0)
        } else {
            (l_first, r_first)
        }
    };

    SNF::<M, N> {
        d: d_i32,
        l: l_best
            .try_to_omatrix(m, m)
            .expect("entry of SNF should fit in i32"),
        r: r_best
            .try_to_omatrix(n, n)
            .expect("entry of SNF should fit in i32"),
    }
}
