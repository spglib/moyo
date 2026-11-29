use nalgebra::base::allocator::Allocator;
use nalgebra::{DefaultAllocator, Dim, DimMin, OMatrix};

/// The elimination can leave `l` and `r` with entries far larger than the Smith normal form
/// needs. An entry above this bound triggers `size_reduce`. Below it, a product of three
/// entries still fits in `i32`.
const SIZE_REDUCTION_THRESHOLD: i128 = 1 << 10;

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
    /// does not fit in `i128`.
    pub fn new(basis: &OMatrix<i32, M, N>) -> SNF<M, N>
    where
        DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
    {
        let (m, n) = basis.shape_generic();
        // Intermediate entries can exceed i32 even when the result fits in it
        let basis = basis.map(i128::from);
        let mut d = basis.clone();
        let mut l = OMatrix::<i128, M, M>::identity_generic(m, m);
        let mut r = OMatrix::<i128, N, N>::identity_generic(n, n);

        diagonalize(&mut d, &mut l, &mut r);
        let largest = |l: &OMatrix<i128, M, M>, r: &OMatrix<i128, N, N>| {
            l.iter().chain(r.iter()).map(|e| e.abs()).max()
        };
        if largest(&l, &r) > Some(SIZE_REDUCTION_THRESHOLD) {
            // Shortening `l` can lengthen `r`, so keep the reduction only if it helps
            let (mut reduced_l, mut reduced_r) = (l.clone(), r.clone());
            size_reduce(&d, &mut reduced_l, &mut reduced_r);
            if largest(&reduced_l, &reduced_r) < largest(&l, &r) {
                (l, r) = (reduced_l, reduced_r);
            }
        }

        let narrow = |e: i128| i32::try_from(e).expect("entry of SNF should fit in i32");
        let snf = SNF::<M, N> {
            d: d.map(narrow),
            l: l.map(narrow),
            r: r.map(narrow),
        };
        // No overflow because every entry fits in i32
        assert_eq!(d, l * basis * r);
        snf
    }

    pub fn rank(&self) -> usize {
        let (m, n) = self.d.shape_generic();
        (0..m.min(n).value())
            .filter(|&i| self.d[(i, i)] != 0)
            .count()
    }
}

/// Diagonalize `d` by elementary row and column operations, which are accumulated in `l` and `r`
fn diagonalize<M: DimMin<N>, N: Dim>(
    d: &mut OMatrix<i128, M, N>,
    l: &mut OMatrix<i128, M, M>,
    r: &mut OMatrix<i128, N, N>,
) where
    DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
{
    let (m, n) = d.shape();

    // Process the `s`th column and row
    for s in 0..m.min(n) {
        // Choose pivot element with the nonzero smallest absolute value
        while let Some(pivot) = (s..m)
            .flat_map(|i| (s..n).map(move |j| (i, j)))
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
                sub_column(d, s, s, 2);
                sub_column(r, s, s, 2);
            }
            assert_ne!(d[(s, s)], 0);

            // Eliminate (*, s) entries
            let mut update = false;
            for i in s + 1..m {
                let k = d[(i, s)] / d[(s, s)];
                if k != 0 {
                    update = true;
                    sub_row(d, i, s, k);
                    sub_row(l, i, s, k);
                }
            }

            // Eliminate (s, *) entries
            for j in s + 1..n {
                let k = d[(s, j)] / d[(s, s)];
                if k != 0 {
                    update = true;
                    sub_column(d, j, s, k);
                    sub_column(r, j, s, k);
                }
            }

            // Continue until updating
            if update {
                continue;
            }

            // Now d[(s, s)] is the only nonzero entry of the `s`th row and column. If it
            // does not divide some remaining entry, add that entry's row to the `s`th row
            // and eliminate again, which gives a smaller pivot.
            let indivisible_row =
                (s + 1..m).find(|&i| (s + 1..n).any(|j| d[(i, j)] % d[(s, s)] != 0));
            let Some(i) = indivisible_row else {
                break;
            };
            sub_row(d, s, i, -1);
            sub_row(l, s, i, -1);
        }
    }
}

/// Shorten the rows of `l` while keeping `d = l * basis * r`.
///
/// Write `d_i` for the `i`th diagonal entry of `d`, and for zero beyond the diagonal.
/// Subtracting `c` times the `j`th row of `l` from its `i`th row is compensated by adding
/// `c * d_j / d_i` times the `i`th column of `r` to its `j`th column, which is integral when
/// `d_i / gcd(d_i, d_j)` divides `c`. If `d_j` is zero, `r` stays as it is. Likewise, any
/// multiple of a column of `r` with `d_j = 0` can be subtracted from another column.
///
/// This is a greedy pairwise reduction. It does not find the shortest `l` and `r`.
fn size_reduce<M: DimMin<N>, N: Dim>(
    d: &OMatrix<i128, M, N>,
    l: &mut OMatrix<i128, M, M>,
    r: &mut OMatrix<i128, N, N>,
) where
    DefaultAllocator: Allocator<M, N> + Allocator<M, M> + Allocator<N, N>,
{
    let (m, n) = d.shape();
    let diagonal = |i: usize| if i < m.min(n) { d[(i, i)] } else { 0 };

    // Each subtraction strictly shortens a row of `l` or a column of `r`, so both loops
    // terminate
    let mut update = true;
    while update {
        update = false;
        for (i, j) in (0..m).flat_map(|i| (0..m).map(move |j| (i, j))) {
            let (di, dj) = (diagonal(i), diagonal(j));
            if i == j || (di == 0 && dj != 0) {
                continue;
            }
            // The `i`th row can take multiples of `step` times the `j`th row
            let divisor = if di == 0 { 1 } else { gcd(di, dj) };
            let step = if di == 0 { 1 } else { di / divisor };
            let q = nearest_quotient(
                dot(l.row(i).iter(), l.row(j).iter()),
                mul(step, dot(l.row(j).iter(), l.row(j).iter())),
            );
            if q != 0 {
                update = true;
                sub_row(l, i, j, mul(step, q));
                if dj != 0 {
                    sub_column(r, j, i, mul(-q, dj / divisor));
                }
            }
        }
    }

    let mut update = true;
    while update {
        update = false;
        for (i, j) in (0..n).flat_map(|i| (0..n).map(move |j| (i, j))) {
            if i == j || diagonal(j) != 0 {
                continue;
            }
            let q = nearest_quotient(
                dot(r.column(i).iter(), r.column(j).iter()),
                dot(r.column(j).iter(), r.column(j).iter()),
            );
            if q != 0 {
                update = true;
                sub_column(r, i, j, q);
            }
        }
    }
}

const OVERFLOW: &str = "intermediate value of SNF should fit in i128";

/// Subtract `k` times the `source`th row from the `target`th row
fn sub_row<R: Dim, C: Dim>(matrix: &mut OMatrix<i128, R, C>, target: usize, source: usize, k: i128)
where
    DefaultAllocator: Allocator<R, C>,
{
    for j in 0..matrix.ncols() {
        matrix[(target, j)] = sub_mul(matrix[(target, j)], k, matrix[(source, j)]);
    }
}

/// Subtract `k` times the `source`th column from the `target`th column
fn sub_column<R: Dim, C: Dim>(
    matrix: &mut OMatrix<i128, R, C>,
    target: usize,
    source: usize,
    k: i128,
) where
    DefaultAllocator: Allocator<R, C>,
{
    for i in 0..matrix.nrows() {
        matrix[(i, target)] = sub_mul(matrix[(i, target)], k, matrix[(i, source)]);
    }
}

/// a - k * b
fn sub_mul(a: i128, k: i128, b: i128) -> i128 {
    a.checked_sub(mul(k, b)).expect(OVERFLOW)
}

fn mul(a: i128, b: i128) -> i128 {
    a.checked_mul(b).expect(OVERFLOW)
}

fn dot<'a>(a: impl Iterator<Item = &'a i128>, b: impl Iterator<Item = &'a i128>) -> i128 {
    a.zip(b).fold(0, |sum, (x, y)| sub_mul(sum, -x, *y))
}

/// Integer nearest to `numerator / denominator` for positive `denominator`. Ties are rounded
/// toward zero.
fn nearest_quotient(numerator: i128, denominator: i128) -> i128 {
    let magnitude = mul(2, numerator.abs())
        .checked_add(denominator - 1)
        .expect(OVERFLOW)
        / mul(2, denominator);
    numerator.signum() * magnitude
}

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

#[cfg(test)]
mod tests {
    use nalgebra::base::allocator::Allocator;
    use nalgebra::{DMatrix, DefaultAllocator, Dim, DimMin, OMatrix, SMatrix, matrix};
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
            4, -7, 7, 3;
            8, 0, 7, -6;
            5, -7, 5, -7;
            -9, 0, 7, 6;
        ];
        let snf = SNF::new(&m);
        assert_eq!(
            snf.d,
            matrix![1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 7826]
        );
        assert_snf(&m, &snf);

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
    fn test_snf_size_reduction_does_not_enlarge() {
        // Shortening `l` alone would push an entry of `r` beyond i32
        let m = matrix![
            1, 50000, 0;
            2, 100004, 0;
            2, 100000, 200000;
        ];
        let snf = SNF::new(&m);
        assert_eq!(snf.d, matrix![1, 0, 0; 0, 4, 0; 0, 0, 200000]);
        assert_snf(&m, &snf);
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
        // Sparse matrices are often rank deficient
        let mut rng: StdRng = SeedableRng::from_seed([0; 32]);

        for _ in 0..4096 {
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
