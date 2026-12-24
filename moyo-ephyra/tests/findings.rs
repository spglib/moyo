//! Shrunk counterexamples from the properties, as plain tests that fail on the code as
//! it is. Each one names the property that found it.

use moyo::base::{AngleTolerance, Cell, Lattice, RotationMagneticMomentAction};
use moyo::data::{Setting, hall_symbol_entry};
use moyo::math::SNF;
use moyo::{MoyoDataset, MoyoMagneticDataset};
use moyo_ephyra::magnetic::{MagneticRecipe, build_magnetic, standardized_cells_violation};
use moyo_ephyra::{Recipe, build};
use nalgebra::{DMatrix, matrix, vector};

/// Found by `smith_normal_form`: a 4x5 matrix with entries of magnitude at most 8.
#[test]
fn snf_of_small_matrix_overflows() {
    let matrix = DMatrix::from_row_slice(
        4,
        5,
        &[
            0, -4, -3, -7, 2, 0, 3, -6, -8, 0, -7, 3, 2, -1, 2, 1, -6, 7, -7, -5,
        ],
    );
    let snf = SNF::new(&matrix);
    assert_eq!(snf.d, snf.l * matrix * snf.r);
}

/// Found by `smith_normal_form`: here the overflow is in the elimination itself
/// (`l[(i, j)] -= k * l[(s, j)]`), so a build without overflow checks returns a wrapped `l`.
#[test]
fn snf_elimination_overflows() {
    let matrix =
        DMatrix::from_row_slice(4, 4, &[4, -7, 7, 3, 8, 0, 7, -6, 5, -7, 5, -7, -9, 0, 7, 6]);
    let snf = SNF::new(&matrix);
    assert_eq!(snf.d, snf.l * matrix * snf.r);
}

/// Found by `delaunay_reduction`, through its Niggli cross-check: about one basis in a
/// million. "Return a right-handed Niggli reduced lattice and transformation matrix to it."
/// The lattice is primitive tetragonal (a = 2 sqrt(2), c = 20 sqrt(2)) in a skewed basis.
#[test]
fn niggli_reduction_fails_on_a_tetragonal_lattice() {
    let mut basis =
        Lattice::new(matrix![2.0, 0.0, 0.0; 12.0, 2.0, 0.0; -20.0, 14.0, 20.0] * 2f64.sqrt()).basis;
    // Unimodular change of basis: add k times column i to column j.
    for (i, j, k) in [
        (2, 0, -3.0),
        (0, 1, 3.0),
        (0, 2, -3.0),
        (2, 0, -3.0),
        (2, 0, -1.0),
        (0, 2, -2.0),
    ] {
        let shifted = basis.column(j) + k * basis.column(i);
        basis.set_column(j, &shifted);
    }
    assert_eq!(Lattice { basis }.niggli_reduce().err(), None);
}

/// Found by `smith_normal_form_divisibility`: `d` is diagonal, but not the Smith normal
/// form, whose diagonal entries each divide the next (here it would be 1, 10, 0).
#[test]
fn snf_diagonal_is_not_a_divisor_chain() {
    let matrix = DMatrix::from_row_slice(3, 4, &[0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0]);
    let snf = SNF::new(&matrix);
    assert_eq!((snf.d[(0, 0)], snf.d[(1, 1)], snf.d[(2, 2)]), (1, 10, 0));
}

/// Found by `constructed_crystal`. "`Setting.HallNumber`: allows users to specify a
/// "Hall number" (an integer from 1 to 530) directly." (apps/landing/docs/standardization.md)
/// P112 with unique axis c is Hall number 4.
#[test]
fn hall_number_setting_rejects_unique_axis_c() {
    let lattice = Lattice::new(matrix![4.0, 0.0, 0.0; 1.0, 5.0, 0.0; 0.0, 0.0, 6.0]);
    let positions = vec![
        vector![0.1, 0.2, 0.3],
        vector![-0.1, -0.2, 0.3],
        vector![0.4, 0.15, 0.7],
        vector![-0.4, -0.15, 0.7],
    ];
    let cell = Cell::new(lattice, positions, vec![1, 1, 2, 2]);
    let standard = MoyoDataset::new(
        &cell,
        1e-4,
        AngleTolerance::Default,
        Setting::Standard,
        true,
    )
    .unwrap();
    assert_eq!(standard.number, 3);
    assert_eq!(hall_symbol_entry(4).unwrap().number, 3);
    let dataset = MoyoDataset::new(
        &cell,
        1e-4,
        AngleTolerance::Default,
        Setting::HallNumber(4),
        true,
    );
    assert_eq!(dataset.map(|dataset| dataset.hall_number), Ok(4));
}

/// Every Hall setting describes the crystal built in that setting.
#[test]
fn hall_number_setting_rejects_its_own_crystal() {
    let rejected: Vec<_> = (1..=530)
        .filter(|&hall_number| {
            let case = build(&Recipe {
                hall_number,
                lattice: [40, 50, 60, 7, 2, 4],
                seeds: vec![[339, 77, 222], [100, 215, 501], [611, 402, 55]],
                supercell: [1, 1, 1, 0, 0, 0],
                shears: vec![],
                origin_shift: [0; 3],
                euler: [0; 3],
                mirror: false,
                shuffle: 0,
                noise: 0,
                symprec_exp: -4,
                setting: 2,
                rotate_basis: true,
            });
            let standard = MoyoDataset::new(
                &case.cell,
                case.symprec,
                AngleTolerance::Default,
                Setting::Standard,
                true,
            );
            assert_eq!(standard.unwrap().number, case.number);
            MoyoDataset::new(
                &case.cell,
                case.symprec,
                AngleTolerance::Default,
                case.setting,
                true,
            )
            .is_err()
        })
        .collect();
    assert!(
        rejected.is_empty(),
        "{} of 530 Hall settings are rejected: {rejected:?}",
        rejected.len()
    );
}

/// Found by `constructed_magnetic_crystal`. The standardized magnetic cells of a
/// crystal built in the database setting of each UNI number have the symmetry of
/// that database representative, as `test_strained_noncollinear_standardization`
/// (moyo/tests/test_moyo_magnetic_dataset.rs) asserts for pyrochlore.
#[test]
fn standardized_magnetic_cell_is_not_in_the_uni_setting() {
    let broken: Vec<_> = (1..=1651)
        .filter(|&uni_number| {
            let case = build_magnetic(&MagneticRecipe {
                uni_number,
                // With a < b < c instead (40, 50, 60), no UNI number fails.
                lattice: [60, 50, 40, 7, 2, 4],
                seeds: vec![
                    ([339, 77, 222], [3, -14, 8]),
                    ([100, 215, 501], [-9, 5, 11]),
                ],
                shears: vec![],
                origin_shift: [0; 3],
                euler: [0; 3],
                shuffle: 0,
            });
            let dataset = MoyoMagneticDataset::new(
                &case.magnetic_cell,
                1e-4,
                AngleTolerance::Default,
                None,
                RotationMagneticMomentAction::Axial,
                true,
            )
            .unwrap();
            assert_eq!(dataset.uni_number, uni_number);
            standardized_cells_violation(&dataset).is_some()
        })
        .collect();
    assert!(
        broken.is_empty(),
        "{} of 1651 UNI numbers: {broken:?}",
        broken.len()
    );
}
