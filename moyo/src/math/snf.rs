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
    /// Panics if an entry of `l` or `r` does not fit in `i32`, or if an intermediate value
    /// does not fit in `i64`.
    pub fn new(basis: &OMatrix<i32, M, N>) -> SNF<M, N>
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
                .min_by_key(|&(i, j)| d[(i, j)].abs())
            {
                // Move pivot element to (s, s)
                d.swap_rows(s, pivot.0);
                l.swap_rows(s, pivot.0);
                d.swap_columns(s, pivot.1);
                r.swap_columns(s, pivot.1);

                // Guarantee that d[(s, s)] is positive
                if d[(s, s)] < 0 {
                    // Negate the `s`th column
                    sub_column(&mut d, s, s, 2);
                    sub_column(&mut r, s, s, 2);
                }
                assert_ne!(d[(s, s)], 0);

                // Eliminate (*, s) entries
                let mut update = false;
                for i in s + 1..m.value() {
                    let k = d[(i, s)] / d[(s, s)];

                    if k != 0 {
                        update = true;
                        sub_row(&mut d, i, s, k);
                        sub_row(&mut l, i, s, k);
                    }
                }

                // Eliminate (s, *) entries
                for j in s + 1..n.value() {
                    let k = d[(s, j)] / d[(s, s)];

                    if k != 0 {
                        update = true;
                        sub_column(&mut d, j, s, k);
                        sub_column(&mut r, j, s, k);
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
                sub_row(&mut d, s, i, -1);
                sub_row(&mut l, s, i, -1);
            }
        }

        let narrow = |e: i64| i32::try_from(e).expect("entry of SNF should fit in i32");
        SNF::<M, N> {
            d: d.map(narrow),
            l: l.map(narrow),
            r: r.map(narrow),
        }
    }

    pub fn rank(&self) -> usize {
        let (m, n) = self.d.shape_generic();
        (0..m.min(n).value())
            .filter(|&i| self.d[(i, i)] != 0)
            .count()
    }
}

/// Subtract `k` times the `source`th row from the `target`th row
fn sub_row<R: Dim, C: Dim>(matrix: &mut OMatrix<i64, R, C>, target: usize, source: usize, k: i64)
where
    DefaultAllocator: Allocator<R, C>,
{
    for j in 0..matrix.ncols() {
        matrix[(target, j)] = sub_mul(matrix[(target, j)], k, matrix[(source, j)]);
    }
}

/// Subtract `k` times the `source`th column from the `target`th column
fn sub_column<R: Dim, C: Dim>(matrix: &mut OMatrix<i64, R, C>, target: usize, source: usize, k: i64)
where
    DefaultAllocator: Allocator<R, C>,
{
    for i in 0..matrix.nrows() {
        matrix[(i, target)] = sub_mul(matrix[(i, target)], k, matrix[(i, source)]);
    }
}

/// a - k * b
fn sub_mul(a: i64, k: i64, b: i64) -> i64 {
    k.checked_mul(b)
        .and_then(|kb| a.checked_sub(kb))
        .expect("intermediate value of SNF should fit in i64")
}

#[cfg(test)]
mod tests {
    use nalgebra::base::allocator::Allocator;
    use nalgebra::{DefaultAllocator, Dim, DimMin, OMatrix, SMatrix, matrix};
    use rand::SeedableRng;
    use rand::prelude::*;
    use rand::rngs::StdRng;

    use super::SNF;

    /// Check `snf` against the definition of the Smith normal form of `basis`, except for the
    /// unimodularity of `l` and `r`
    fn assert_snf<M: DimMin<N>, N: Dim>(basis: &OMatrix<i32, M, N>, snf: &SNF<M, N>)
    where
        DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
    {
        let d = snf.d.map(i128::from);
        assert_eq!(
            d,
            snf.l.map(i128::from) * basis.map(i128::from) * snf.r.map(i128::from)
        );

        let (m, n) = d.shape();
        for (i, j) in (0..m).flat_map(|i| (0..n).map(move |j| (i, j))) {
            if i != j {
                assert_eq!(d[(i, j)], 0);
            }
        }
        assert!(d[(0, 0)] >= 0);
        for i in 1..m.min(n) {
            let (previous, current) = (d[(i - 1, i - 1)], d[(i, i)]);
            assert!(current >= 0);
            if previous == 0 {
                assert_eq!(current, 0);
            } else {
                assert_eq!(current % previous, 0);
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
    #[should_panic(expected = "entry of SNF should fit in i32")]
    fn test_snf_unrepresentable() {
        // The elimination ends with an entry of `l` beyond i32
        let m = matrix![
            4, -7, 7, 3;
            8, 0, 7, -6;
            5, -7, 5, -7;
            -9, 0, 7, 6;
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
}
