mod bigint;
mod lll;

use nalgebra::base::allocator::Allocator;
use nalgebra::{DefaultAllocator, Dim, DimMin, OMatrix};

/// Smith normal form of an MxN integer matrix.
///
/// `d = l * basis * r` holds with unimodular `l` and `r`. `d` is diagonal with nonnegative
/// entries, each diagonal entry divides the next one, and the zero diagonal entries come last.
#[derive(Debug)]
#[allow(clippy::upper_case_acronyms)]
pub struct SNF<M: DimMin<N>, N: Dim>
where
    DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
{
    pub d: OMatrix<i32, M, N>,
    pub l: OMatrix<i32, M, M>,
    pub r: OMatrix<i32, N, N>,
}

impl<M: DimMin<N>, N: Dim> SNF<M, N>
where
    DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
{
    /// # Panics
    ///
    /// Panics if an entry of `d`, `l`, or `r` does not fit in `i32`.
    pub fn new(basis: &OMatrix<i32, M, N>) -> SNF<M, N>
    where
        DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
    {
        if let Some(snf) = try_snf_i64(basis) {
            return snf;
        }
        lll::snf_exact(basis)
    }

    pub fn rank(&self) -> usize {
        let (m, n) = self.d.shape_generic();
        (0..m.min(n).value())
            .filter(|&i| self.d[(i, i)] != 0)
            .count()
    }
}

/// Fast checked `i64` elimination path. Returns `None` if an intermediate value overflows `i64`
/// or if any entry of the resulting `d`, `l`, or `r` does not fit in `i32`.
fn try_snf_i64<M: DimMin<N>, N: Dim>(basis: &OMatrix<i32, M, N>) -> Option<SNF<M, N>>
where
    DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
{
    let (m, n) = basis.shape_generic();
    // Intermediate entries can exceed i32 even when the result fits in it. Every operation
    // on them is checked, so `d = l * basis * r` holds exactly.
    let mut d = basis.map(i64::from);
    let mut l = OMatrix::<i64, M, M>::identity_generic(m, m);
    let mut r = OMatrix::<i64, N, N>::identity_generic(n, n);

    // Process the `s`th column and row
    for s in 0..m.min(n).value() {
        // Choose pivot element with the nonzero smallest absolute value
        while let Some(pivot) = (s..m.value())
            .flat_map(|i| (s..n.value()).map(move |j| (i, j)))
            .filter(|&(i, j)| d[(i, j)] != 0)
            .min_by_key(|&(i, j)| d[(i, j)].unsigned_abs())
        {
            // Move pivot element to (s, s)
            d.swap_rows(s, pivot.0);
            l.swap_rows(s, pivot.0);
            d.swap_columns(s, pivot.1);
            r.swap_columns(s, pivot.1);

            // Guarantee that d[(s, s)] is positive
            if d[(s, s)] < 0 {
                // Negate the `s`th column
                try_sub_column(&mut d, s, s, 2)?;
                try_sub_column(&mut r, s, s, 2)?;
            }
            debug_assert_ne!(d[(s, s)], 0);

            // Eliminate (*, s) entries
            let mut update = false;
            for i in s + 1..m.value() {
                let k = d[(i, s)] / d[(s, s)];

                if k != 0 {
                    update = true;
                    try_sub_row(&mut d, i, s, k)?;
                    try_sub_row(&mut l, i, s, k)?;
                }
            }

            // Eliminate (s, *) entries
            for j in s + 1..n.value() {
                let k = d[(s, j)] / d[(s, s)];

                if k != 0 {
                    update = true;
                    try_sub_column(&mut d, j, s, k)?;
                    try_sub_column(&mut r, j, s, k)?;
                }
            }

            // Continue until updating
            if update {
                continue;
            }

            // Now d[(s, s)] is the only nonzero entry of the `s`th row and column. If it
            // does not divide some remaining entry, add that entry's row to the `s`th row
            // and eliminate again, which gives a smaller pivot.
            let indivisible_row = (s + 1..m.value())
                .find(|&i| (s + 1..n.value()).any(|j| d[(i, j)] % d[(s, s)] != 0));
            let Some(i) = indivisible_row else {
                break;
            };
            try_sub_row(&mut d, s, i, -1)?;
            try_sub_row(&mut l, s, i, -1)?;
        }
    }

    Some(SNF::<M, N> {
        d: try_narrow_matrix(&d)?,
        l: try_narrow_matrix(&l)?,
        r: try_narrow_matrix(&r)?,
    })
}

fn try_narrow_matrix<R: Dim, C: Dim>(matrix: &OMatrix<i64, R, C>) -> Option<OMatrix<i32, R, C>>
where
    DefaultAllocator: Allocator<R, C>,
{
    if matrix.iter().any(|&e| i32::try_from(e).is_err()) {
        return None;
    }
    Some(matrix.map(|e| e as i32))
}

/// Subtract `k` times the `source`th row from the `target`th row
#[inline]
fn try_sub_row<R: Dim, C: Dim>(
    matrix: &mut OMatrix<i64, R, C>,
    target: usize,
    source: usize,
    k: i64,
) -> Option<()>
where
    DefaultAllocator: Allocator<R, C>,
{
    for j in 0..matrix.ncols() {
        matrix[(target, j)] = try_sub_mul(matrix[(target, j)], k, matrix[(source, j)])?;
    }
    Some(())
}

/// Subtract `k` times the `source`th column from the `target`th column
#[inline]
fn try_sub_column<R: Dim, C: Dim>(
    matrix: &mut OMatrix<i64, R, C>,
    target: usize,
    source: usize,
    k: i64,
) -> Option<()>
where
    DefaultAllocator: Allocator<R, C>,
{
    for i in 0..matrix.nrows() {
        matrix[(i, target)] = try_sub_mul(matrix[(i, target)], k, matrix[(i, source)])?;
    }
    Some(())
}

/// a - k * b
#[inline]
fn try_sub_mul(a: i64, k: i64, b: i64) -> Option<i64> {
    k.checked_mul(b).and_then(|kb| a.checked_sub(kb))
}

#[cfg(test)]
mod tests {
    use nalgebra::base::allocator::Allocator;
    use nalgebra::{DMatrix, DefaultAllocator, Dim, DimMin, OMatrix, SMatrix, matrix};
    use rand::SeedableRng;
    use rand::prelude::*;
    use rand::rngs::StdRng;

    use super::SNF;
    use super::bigint::BigInt;

    /// Exact determinant via fraction-free Bareiss elimination in `BigInt`.
    fn det_exact<D: Dim>(matrix: &OMatrix<i32, D, D>) -> BigInt
    where
        DefaultAllocator: Allocator<D, D>,
    {
        let n = matrix.nrows();
        if n == 0 {
            return BigInt::one();
        }
        let mut a: Vec<Vec<BigInt>> = (0..n)
            .map(|i| (0..n).map(|j| BigInt::from_i32(matrix[(i, j)])).collect())
            .collect();
        let mut neg_sign = false;
        let mut prev = BigInt::one();
        for k in 0..n {
            if a[k][k].is_zero() {
                let Some(pivot_row) = (k + 1..n).find(|&i| !a[i][k].is_zero()) else {
                    return BigInt::ZERO;
                };
                a.swap(k, pivot_row);
                neg_sign = !neg_sign;
            }
            let pivot = a[k][k].clone();
            for i in k + 1..n {
                for j in k + 1..n {
                    let num = a[i][j].mul(&pivot).sub(&a[i][k].mul(&a[k][j]));
                    a[i][j] = num.div_exact(&prev);
                }
            }
            prev = pivot;
        }
        let mut det = a[n - 1][n - 1].clone();
        if neg_sign {
            det.neg_assign();
        }
        det
    }

    /// Check `snf` against the full definition of the Smith normal form of `basis`, including
    /// unimodularity of `l` and `r`.
    fn assert_snf<M: DimMin<N>, N: Dim>(basis: &OMatrix<i32, M, N>, snf: &SNF<M, N>)
    where
        DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
    {
        let d = snf.d.map(i128::from);
        assert_eq!(
            d,
            snf.l.map(i128::from) * basis.map(i128::from) * snf.r.map(i128::from)
        );
        assert!(det_exact(&snf.l).abs().is_one(), "l is not unimodular");
        assert!(det_exact(&snf.r).abs().is_one(), "r is not unimodular");

        let (m, n) = d.shape();
        for (i, j) in (0..m).flat_map(|i| (0..n).map(move |j| (i, j))) {
            if i != j {
                assert_eq!(d[(i, j)], 0);
            }
        }
        let min_dim = m.min(n);
        if min_dim > 0 {
            assert!(d[(0, 0)] >= 0);
            for i in 1..min_dim {
                let (previous, current) = (d[(i - 1, i - 1)], d[(i, i)]);
                assert!(current >= 0);
                if previous == 0 {
                    assert_eq!(current, 0);
                } else {
                    assert_eq!(current % previous, 0);
                }
            }
        }
    }

    #[test]
    fn test_snf_small() {
        {
            let m = matrix![
                2, 4, 4;
                -6, 6, 12;
                10, -4, -16;
            ];
            let snf = SNF::new(&m);
            assert_eq!(snf.d, matrix![2, 0, 0; 0, 6, 0; 0, 0, 12]);
            assert_snf(&m, &snf);
        }
    }

    #[test]
    fn test_snf_divisor_chain() {
        // Diagonalized as (2, 5, 0) without the divisibility condition
        let m = matrix![
            0, 2, 0, 0;
            0, 0, 0, 0;
            0, 0, 5, 0;
        ];
        let snf = SNF::new(&m);
        assert_eq!(snf.d, matrix![1, 0, 0, 0; 0, 10, 0, 0; 0, 0, 0, 0]);
        assert_eq!(snf.rank(), 2);
        assert_snf(&m, &snf);
    }

    #[test]
    fn test_snf_large_intermediate() {
        // The elimination passes through entries beyond i32
        let m = matrix![
            0, -4, -3, -7, 2;
            0, 3, -6, -8, 0;
            -7, 3, 2, -1, 2;
            1, -6, 7, -7, -5;
        ];
        let snf = SNF::new(&m);
        assert_eq!(snf.rank(), 4);
        assert_snf(&m, &snf);
    }

    #[test]
    fn test_snf_unrepresentable() {
        // Naive elimination ends with an entry of `l` beyond i32 (~2.3e9); the exact LLL fallback
        // produces compact unimodular multipliers that fit comfortably in i32.
        let m = matrix![
            4, -7, 7, 3;
            8, 0, 7, -6;
            5, -7, 5, -7;
            -9, 0, 7, 6;
        ];
        let snf = SNF::new(&m);
        assert_eq!(
            snf.d,
            matrix![
                1, 0, 0, 0;
                0, 1, 0, 0;
                0, 0, 1, 0;
                0, 0, 0, 7826;
            ]
        );
        assert_eq!(snf.rank(), 4);
        assert_snf(&m, &snf);
        assert_eq!(snf.d, snf.l * m * snf.r);
    }

    #[test]
    fn test_snf_asymmetric_large_entries() {
        let m = matrix![
            1, 50000, 0;
            2, 100004, 0;
            2, 100000, 200000;
        ];
        let snf = SNF::new(&m);
        assert_eq!(snf.d, matrix![1, 0, 0; 0, 4, 0; 0, 0, 200000]);
        assert_snf(&m, &snf);

        let mt = m.transpose();
        let snf_t = SNF::new(&mt);
        assert_eq!(snf_t.d, matrix![1, 0, 0; 0, 4, 0; 0, 0, 200000]);
        assert_snf(&mt, &snf_t);

        // Exercises the exact fallback directly with huge entries near i32::MAX
        let big = matrix![
            1, 500_000_000, 0;
            2, 1_000_000_004, 0;
            2, 1_000_000_000, 2_000_000_000;
        ];
        let snf_big = super::lll::snf_exact(&big);
        assert_eq!(snf_big.d, matrix![1, 0, 0; 0, 4, 0; 0, 0, 2_000_000_000]);
        assert_snf(&big, &snf_big);

        let big_t = big.transpose();
        let snf_big_t = super::lll::snf_exact(&big_t);
        assert_eq!(snf_big_t.d, matrix![1, 0, 0; 0, 4, 0; 0, 0, 2_000_000_000]);
        assert_snf(&big_t, &snf_big_t);
    }

    #[test]
    fn test_snf_exact_multi_factor_chain() {
        // Directly exercise multi-step lattice descent with several non-unit invariant factors
        let d_expected = matrix![
            1, 0, 0, 0;
            0, 30, 0, 0;
            0, 0, 210, 0;
            0, 0, 0, 2310;
        ];
        let u = matrix![
            1, 0, 0, 0;
            2, 1, 0, 0;
            -1, 1, 1, 0;
            1, -2, 1, 1;
        ] * matrix![
            1, 2, -1, 1;
            0, 1, 2, -1;
            0, 0, 1, 2;
            0, 0, 0, 1;
        ];
        let v = matrix![
            1, -1, 2, 0;
            0, 1, -1, 2;
            0, 0, 1, -1;
            0, 0, 0, 1;
        ] * matrix![
            1, 0, 0, 0;
            2, 1, 0, 0;
            -1, 2, 1, 0;
            1, -1, 1, 1;
        ];
        assert!(det_exact(&u).abs().is_one());
        assert!(det_exact(&v).abs().is_one());
        let m = u * d_expected * v;

        let snf = super::lll::snf_exact(&m);
        assert_eq!(snf.d, d_expected);
        assert_snf(&m, &snf);
    }

    #[test]
    fn test_snf_stabilizer_balancing() {
        // Large determinant (~1.08e8) with non-trivial d_1 = 2; unbalanced left/right LLL
        // leaves one multiplier above i32::MAX, while stabilizer Babai balancing shrinks both
        // to ~1e7.
        let m = matrix![
            319, -180, 69;
            -145, -236, -363;
            -126, -484, 456;
        ];
        let snf = SNF::new(&m);
        assert_eq!(snf.d, matrix![1, 0, 0; 0, 2, 0; 0, 0, 53_859_528]);
        assert_snf(&m, &snf);
        let snf_exact = super::lll::snf_exact(&m);
        assert_eq!(snf_exact.d, snf.d);
        assert_snf(&m, &snf_exact);
    }

    #[test]
    fn test_snf_degenerate_and_singular() {
        // All-zero rectangular matrices
        let z34 = DMatrix::<i32>::zeros(3, 4);
        let snf = SNF::new(&z34);
        assert_eq!(snf.rank(), 0);
        assert_snf(&z34, &snf);
        assert_snf(&z34, &super::lll::snf_exact(&z34));

        // Empty dimensions
        for (rows, cols) in [(0, 0), (0, 3), (3, 0)] {
            let empty = DMatrix::<i32>::zeros(rows, cols);
            let snf = SNF::new(&empty);
            assert_eq!(snf.rank(), 0);
            assert_snf(&empty, &snf);
            assert_snf(&empty, &super::lll::snf_exact(&empty));
        }

        // 1x1 near i32::MIN
        let m1 = matrix![i32::MIN + 1];
        let snf = SNF::new(&m1);
        assert_eq!(snf.d, matrix![i32::MAX]);
        assert_snf(&m1, &snf);
        assert_snf(&m1, &super::lll::snf_exact(&m1));

        // Rank-deficient rectangular matrices through exact fallback (including non-unit d_0)
        let sing = matrix![
            2, -4, 6, -8, 10;
            -3, 6, -9, 12, -15;
            1, -2, 3, -4, 5;
        ];
        assert_snf(&sing, &SNF::new(&sing));
        assert_snf(&sing, &super::lll::snf_exact(&sing));

        let d_rect = matrix![
            6, 0, 0, 0, 0;
            0, 30, 0, 0, 0;
            0, 0, 0, 0, 0;
            0, 0, 0, 0, 0;
        ];
        let u4 = matrix![
            1, 0, 0, 0;
            1, 1, 0, 0;
            -1, 2, 1, 0;
            0, -1, 1, 1;
        ] * matrix![
            1, 1, -1, 2;
            0, 1, 1, -1;
            0, 0, 1, 1;
            0, 0, 0, 1;
        ];
        let v5 = matrix![
            1, -1, 0, 1, 0;
            0, 1, 2, -1, 1;
            0, 0, 1, 1, -1;
            0, 0, 0, 1, 2;
            0, 0, 0, 0, 1;
        ] * matrix![
            1, 0, 0, 0, 0;
            1, 1, 0, 0, 0;
            0, -1, 1, 0, 0;
            1, 0, 1, 1, 0;
            -1, 1, 0, -1, 1;
        ];
        let m_rect = u4 * d_rect * v5;
        let snf_rect = super::lll::snf_exact(&m_rect);
        assert_eq!(snf_rect.d, d_rect);
        assert_snf(&m_rect, &snf_rect);

        let m_tall = m_rect.transpose();
        let snf_tall = super::lll::snf_exact(&m_tall);
        assert_eq!(snf_tall.d, d_rect.transpose());
        assert_snf(&m_tall, &snf_tall);
    }

    #[test]
    #[should_panic(expected = "entry of SNF should fit in i32")]
    fn test_snf_invariant_factor_overflow_i32_min() {
        let m = matrix![i32::MIN];
        let _ = SNF::new(&m);
    }

    #[test]
    #[should_panic(expected = "entry of SNF should fit in i32")]
    fn test_snf_invariant_factor_overflow_det() {
        // Unique SNF is diag(1, 10^10), which exceeds i32::MAX regardless of l and r.
        let m = matrix![
            100_000, 0;
            0, 100_001;
        ];
        let _ = SNF::new(&m);
    }

    #[test]
    fn test_snf_random() {
        let mut rng: StdRng = SeedableRng::from_seed([0; 32]);

        for _ in 0..256 {
            let m = SMatrix::<i32, 3, 3>::from_fn(|_, _| rng.random_range(-4..4));
            assert_snf(&m, &SNF::new(&m));

            let m = SMatrix::<i32, 5, 7>::from_fn(|_, _| rng.random_range(-4..4));
            assert_snf(&m, &SNF::new(&m));

            let m = SMatrix::<i32, 7, 5>::from_fn(|_, _| rng.random_range(-4..4));
            assert_snf(&m, &SNF::new(&m));
        }
    }

    #[test]
    fn test_snf_random_sparse() {
        let mut rng: StdRng = SeedableRng::from_seed([1; 32]);

        for _ in 0..1024 {
            let (nrows, ncols) = (rng.random_range(1..=4), rng.random_range(1..=5));
            let density = [0.3, 0.7, 1.0][rng.random_range(0..3)];
            let m = DMatrix::<i32>::from_fn(nrows, ncols, |_, _| {
                if rng.random_bool(density) {
                    rng.random_range(-9..=9)
                } else {
                    0
                }
            });
            assert_snf(&m, &SNF::new(&m));
        }
    }
}
