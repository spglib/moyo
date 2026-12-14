//! Properties of lattice reduction and integer normal forms.

use std::ops::ControlFlow;

use ephyra::{Config, Gen, GenExt, Source, check};
use moyo::base::Lattice;
use moyo::math::{HNF, SNF};
use nalgebra::{DMatrix, Matrix3, Vector3};

/// A lattice basis: a lower-triangular integer matrix, scaled, sheared and mirrored.
#[derive(Clone, Debug, PartialEq)]
struct Basis {
    /// Rows `(a,0,0), (d,b,0), (e,f,c)` are `[a, b, c, d, e, f]`.
    rows: [i32; 6],
    /// 0: integers, 1: tenths, 2: times sqrt(2).
    scale: u8,
    /// Elementary column operations `[i, j, k]`: add `k` times column `i` to column `j`.
    shears: Vec<[i32; 3]>,
    mirror: bool,
}

impl Basis {
    /// The lattice before the unimodular change of basis.
    fn plain(&self) -> Lattice {
        let [a, b, c, d, e, f] = self.rows.map(f64::from);
        let scale = [1.0, 0.1, 2f64.sqrt()][self.scale as usize];
        Lattice::new(Matrix3::new(a, 0.0, 0.0, d, b, 0.0, e, f, c) * scale)
    }

    fn lattice(&self) -> Lattice {
        let mut basis = self.plain().basis;
        for &[i, j, k] in &self.shears {
            let shifted = basis.column(j as usize) + f64::from(k) * basis.column(i as usize);
            basis.set_column(j as usize, &shifted);
        }
        if self.mirror {
            basis.set_column(2, &(-basis.column(2)));
        }
        Lattice { basis }
    }
}

fn bases() -> impl Gen<Value = Basis> {
    (|g: &mut Source| Basis {
        rows: [
            g.int(1..=20),
            g.int(1..=20),
            g.int(1..=20),
            g.int(-20..=20),
            g.int(-20..=20),
            g.int(-20..=20),
        ],
        scale: g.int(0..=2),
        shears: (0..g.int(0..=6))
            .map(|_| {
                let i = g.int(0..3);
                [i, (i + g.int(1..=2)) % 3, g.int(-3..=3)]
            })
            .collect(),
        mirror: g.bool(),
    })
    .with_shrink(
        |basis: &Basis, visit: &mut dyn FnMut(Basis) -> ControlFlow<()>| {
            for i in 0..basis.shears.len() {
                let mut shears = basis.shears.clone();
                shears.remove(i);
                visit(Basis {
                    shears,
                    ..basis.clone()
                })?;
            }
            if basis.mirror {
                visit(Basis {
                    mirror: false,
                    ..basis.clone()
                })?;
            }
            if basis.scale != 0 {
                visit(Basis {
                    scale: 0,
                    ..basis.clone()
                })?;
            }
            for i in 0..6 {
                // Diagonal entries stay positive.
                let simplest = if i < 3 { 1 } else { 0 };
                if basis.rows[i] != simplest {
                    let mut rows = basis.rows;
                    rows[i] = simplest;
                    visit(Basis {
                        rows,
                        ..basis.clone()
                    })?;
                }
            }
            ControlFlow::Continue(())
        },
    )
}

/// "Three-dimensional reductions return a right-handed basis `B = self.basis * T`. The
/// integer transformation `T` is unimodular: its determinant is +1 for right-handed
/// input and -1 for left-handed input." (moyo/src/base/lattice.rs)
fn check_reduction(lattice: &Lattice, reduced: &Lattice, transformation: &Matrix3<i32>) {
    let expected = lattice.basis * transformation.map(f64::from);
    assert!(
        (reduced.basis - expected).norm() < 1e-9 * expected.norm(),
        "reduced basis is not basis * T"
    );
    let determinant = transformation
        .column(0)
        .cross(&transformation.column(1))
        .dot(&transformation.column(2));
    assert_eq!(
        f64::from(determinant),
        lattice.basis.determinant().signum(),
        "det T"
    );
    assert!(
        reduced.basis.determinant() > 0.0,
        "reduced basis is left-handed"
    );
}

fn sorted_lengths(lattice: &Lattice) -> Vector3<f64> {
    let mut lengths = [0, 1, 2].map(|i| lattice.basis.column(i).norm());
    lengths.sort_by(f64::total_cmp);
    Vector3::from(lengths)
}

#[test]
fn niggli_reduction() {
    let report = check(
        &Config::default().tests(20_000).name("niggli_reduction"),
        bases(),
        |basis: Basis| {
            let lattice = basis.lattice();
            let reduced = lattice.niggli_reduce();
            assert!(reduced.is_ok(), "no Niggli reduction: {:?}", reduced.err());
            let (reduced, transformation) = reduced.unwrap();
            check_reduction(&lattice, &reduced, &transformation);
            assert!(reduced.is_niggli_reduced());

            // The Niggli cell of a lattice is unique, so it does not depend on the input basis.
            let plain = basis.plain().niggli_reduce();
            assert!(
                plain.is_ok(),
                "no Niggli reduction of the plain basis: {:?}",
                plain.err()
            );
            let metric = reduced.metric_tensor();
            let plain_metric = plain.unwrap().0.metric_tensor();
            assert!(
                (metric - plain_metric).norm() < 1e-8 * metric.norm(),
                "Niggli cell depends on the input basis"
            );
        },
    );
    println!("{report}");
    report.assert_passed();
}

#[test]
fn minkowski_reduction() {
    let report = check(
        &Config::default().tests(20_000).name("minkowski_reduction"),
        bases(),
        |basis: Basis| {
            let lattice = basis.lattice();
            let reduced = lattice.minkowski_reduce();
            assert!(
                reduced.is_ok(),
                "no Minkowski reduction: {:?}",
                reduced.err()
            );
            let (reduced, transformation) = reduced.unwrap();
            check_reduction(&lattice, &reduced, &transformation);
            assert!(reduced.is_minkowski_reduced());

            // In three dimensions both reductions give the successive minima of the lattice.
            let niggli = lattice.niggli_reduce();
            assert!(niggli.is_ok(), "no Niggli reduction: {:?}", niggli.err());
            let lengths = sorted_lengths(&reduced);
            let niggli_lengths = sorted_lengths(&niggli.unwrap().0);
            assert!(
                (lengths - niggli_lengths).norm() < 1e-8 * lengths.norm(),
                "Minkowski and Niggli lengths differ"
            );
        },
    );
    println!("{report}");
    report.assert_passed();
}

#[test]
fn delaunay_reduction() {
    let report = check(
        &Config::default().tests(20_000).name("delaunay_reduction"),
        bases(),
        |basis: Basis| {
            let lattice = basis.lattice();
            let reduced = lattice.delaunay_reduce();
            assert!(
                reduced.is_ok(),
                "no Delaunay reduction: {:?}",
                reduced.err()
            );
            let (reduced, transformation) = reduced.unwrap();
            check_reduction(&lattice, &reduced, &transformation);

            // moyo follows spglib: after Delaunay reduction it returns the shortest basis among
            // the Voronoi vectors, whose lengths are the successive minima of the lattice.
            let niggli = lattice.niggli_reduce();
            assert!(niggli.is_ok(), "no Niggli reduction: {:?}", niggli.err());
            let lengths = sorted_lengths(&reduced);
            let niggli_lengths = sorted_lengths(&niggli.unwrap().0);
            assert!(
                (lengths - niggli_lengths).norm() < 1e-8 * lengths.norm(),
                "Delaunay and Niggli lengths differ"
            );
        },
    );
    println!("{report}");
    report.assert_passed();
}

/// An integer matrix in row-major order.
#[derive(Clone, Debug, PartialEq)]
struct IntegerMatrix {
    nrows: usize,
    ncols: usize,
    entries: Vec<i32>,
}

impl IntegerMatrix {
    fn matrix(&self) -> DMatrix<i32> {
        DMatrix::from_row_slice(self.nrows, self.ncols, &self.entries)
    }
}

fn integer_matrices() -> impl Gen<Value = IntegerMatrix> {
    (|g: &mut Source| {
        let (nrows, ncols) = (g.int(1..=4usize), g.int(1..=5usize));
        // Sparse matrices are often rank deficient.
        let density = *g.pick(&[0.3, 0.7, 1.0]);
        let entries = (0..nrows * ncols)
            .map(|_| {
                if g.bool_with(density) {
                    g.int(-9..=9)
                } else {
                    0
                }
            })
            .collect();
        IntegerMatrix {
            nrows,
            ncols,
            entries,
        }
    })
    .with_shrink(
        |matrix: &IntegerMatrix, visit: &mut dyn FnMut(IntegerMatrix) -> ControlFlow<()>| {
            for i in 0..matrix.entries.len() {
                for smaller in [0, matrix.entries[i] / 2] {
                    if smaller.abs() < matrix.entries[i].abs() {
                        let mut entries = matrix.entries.clone();
                        entries[i] = smaller;
                        visit(IntegerMatrix {
                            entries,
                            ..matrix.clone()
                        })?;
                    }
                }
            }
            ControlFlow::Continue(())
        },
    )
}

/// Determinant by fraction-free (Bareiss) elimination.
fn determinant(matrix: &DMatrix<i32>) -> i128 {
    let n = matrix.nrows();
    let mut m = matrix.map(i128::from);
    let mut sign = 1;
    let mut previous = 1;
    for k in 0..n {
        let Some(pivot) = (k..n).find(|&i| m[(i, k)] != 0) else {
            return 0;
        };
        if pivot != k {
            m.swap_rows(pivot, k);
            sign = -sign;
        }
        for i in k + 1..n {
            for j in k + 1..n {
                m[(i, j)] = (m[(i, j)] * m[(k, k)] - m[(i, k)] * m[(k, j)]) / previous;
            }
        }
        previous = m[(k, k)];
    }
    sign * m[(n - 1, n - 1)]
}

/// "Hermite normal form of (M, N) matrix such that h = basis * r" (moyo/src/math/hnf.rs),
/// column style: `h` is lower triangular with reduced non-negative rows.
#[test]
fn hermite_normal_form() {
    let config = Config::default().tests(20_000).name("hermite_normal_form");
    let report = check(&config, integer_matrices(), |input: IntegerMatrix| {
        let matrix = input.matrix();
        let hnf = HNF::new(&matrix);
        assert_eq!(hnf.h, &matrix * &hnf.r, "h is not basis * r");
        assert_eq!(determinant(&hnf.r).abs(), 1, "r is not unimodular");
        for i in 0..input.nrows {
            for j in 0..input.ncols {
                if j > i {
                    assert_eq!(hnf.h[(i, j)], 0, "h is not lower triangular at ({i}, {j})");
                } else if j < i && i < input.ncols && hnf.h[(i, i)] != 0 {
                    assert!(
                        (0..hnf.h[(i, i)]).contains(&hnf.h[(i, j)]),
                        "h is not reduced at ({i}, {j})"
                    );
                }
            }
        }
    });
    println!("{report}");
    report.assert_passed();
}

/// "d = l * basis * r" (moyo/src/math/snf.rs) with `d` diagonal and `l`, `r` unimodular.
#[test]
fn smith_normal_form() {
    let config = Config::default().tests(20_000).name("smith_normal_form");
    let report = check(&config, integer_matrices(), |input: IntegerMatrix| {
        let matrix = input.matrix();
        let snf = SNF::new(&matrix);
        assert_eq!(snf.d, &snf.l * &matrix * &snf.r, "d is not l * basis * r");
        assert_eq!(determinant(&snf.l).abs(), 1, "l is not unimodular");
        assert_eq!(determinant(&snf.r).abs(), 1, "r is not unimodular");
        for i in 0..input.nrows {
            for j in 0..input.ncols {
                if i != j {
                    assert_eq!(snf.d[(i, j)], 0, "d is not diagonal at ({i}, {j})");
                }
            }
        }
    });
    println!("{report}");
    report.assert_passed();
}

/// The Smith normal form proper: each diagonal entry divides the next.
#[test]
fn smith_normal_form_divisibility() {
    let config = Config::default()
        .tests(20_000)
        .name("smith_normal_form_divisibility");
    let report = check(&config, integer_matrices(), |input: IntegerMatrix| {
        let snf = SNF::new(&input.matrix());
        for i in 1..input.nrows.min(input.ncols) {
            let (previous, current) = (snf.d[(i - 1, i - 1)], snf.d[(i, i)]);
            assert!(
                previous >= 0 && current >= 0,
                "diagonal entries {previous}, {current} are not both non-negative"
            );
            assert!(
                if previous == 0 {
                    current == 0
                } else {
                    current % previous == 0
                },
                "{previous} does not divide {current}"
            );
        }
    });
    println!("{report}");
    report.assert_passed();
}
