use nalgebra::{Matrix3, matrix, vector};

use moyo::base::{
    AngleTolerance, Lattice, LayerLattice, MagneticOperation, MagneticOperations, MoyoError,
    Operation, Operations, Rotation, Rotations, UnimodularTransformation,
};
use moyo::data::{
    HallSymbol, LayerSetting, Setting, hall_symbol_entry, magnetic_operations_from_uni_number,
    operations_from_layer_number, operations_from_number,
};
use moyo::identify::{LayerGroup, MagneticSpaceGroup, PointGroup, SpaceGroup};

fn project_rotations(operations: &Operations) -> Rotations {
    operations
        .iter()
        .map(|operation| operation.rotation)
        .collect()
}

fn rebases() -> [UnimodularTransformation; 2] {
    [1, -1].map(|sign| {
        UnimodularTransformation::new(
            matrix![0, sign, 2; 1, 0, 1; 0, 0, -1],
            vector![0.13, 0.27, 0.19],
        )
    })
}

fn assert_operations(actual: &Operations, expected: &Operations, periodic_axes: usize) {
    assert_eq!(actual.len(), expected.len());
    for operation in actual {
        assert!(
            expected.iter().any(|reference| {
                let mut diff = operation.translation - reference.translation;
                for i in 0..periodic_axes {
                    diff[i] -= diff[i].round();
                }
                operation.rotation == reference.rotation && diff.norm() < 1e-8
            }),
            "operation {operation:?} missing from database representative"
        );
    }
}

#[test]
fn space_group_witness_from_lattice() {
    // Screw axes, a cubic group, and a centered monoclinic primitive cell.
    for (number, conventional_basis) in [
        (76, Matrix3::from_diagonal(&vector![4.0, 4.0, 6.0])),
        (
            144,
            matrix![4.0, -2.0, 0.0; 0.0, 12.0_f64.sqrt(), 0.0; 0.0, 0.0, 6.0],
        ),
        (212, Matrix3::from_diagonal(&vector![4.0, 4.0, 4.0])),
        (5, matrix![3.0, 0.0, -1.0; 0.0, 4.0, 0.0; 0.0, 0.0, 5.0]),
        (48, Matrix3::from_diagonal(&vector![3.0, 4.0, 5.0])),
    ] {
        let hall_number = Setting::Standard.hall_number(number).unwrap();
        let symbol = HallSymbol::from_hall_number(hall_number).unwrap();
        let lattice = Lattice {
            basis: conventional_basis
                * symbol
                    .centering
                    .linear()
                    .map(f64::from)
                    .try_inverse()
                    .unwrap(),
        };
        let reference = symbol.primitive_traverse();
        for rebase in rebases() {
            let input = rebase.transform_operations(&reference);
            let input_lattice = rebase.transform_lattice(&lattice);
            for setting in [
                Setting::Standard,
                Setting::Spglib,
                Setting::HallNumber(hall_number),
            ] {
                let group =
                    SpaceGroup::from_lattice(&input_lattice, &input, setting, 1e-8).unwrap();
                assert_eq!(group.number, number);
                assert_eq!(group.transformation.determinant(), rebase.determinant());
                let target =
                    operations_from_number(number, Setting::HallNumber(group.hall_number), true)
                        .unwrap();
                assert_operations(
                    &group.transformation.transform_operations(&input),
                    &target,
                    3,
                );
            }
        }
    }
}

#[test]
fn point_group_witness_from_lattice() {
    // These primitive P settings have the same rotations as their arithmetic
    // point-group representatives (C4, C3, and O, respectively).
    for (number, basis) in [
        (76, Matrix3::from_diagonal(&vector![4.0, 4.0, 6.0])),
        (
            144,
            matrix![4.0, -2.0, 0.0; 0.0, 12.0_f64.sqrt(), 0.0; 0.0, 0.0, 6.0],
        ),
        (212, Matrix3::from_diagonal(&vector![4.0, 4.0, 4.0])),
    ] {
        let reference = operations_from_number(number, Setting::Standard, true).unwrap();
        let reference_rotations = project_rotations(&reference);
        let arithmetic_number = hall_symbol_entry(Setting::Standard.hall_number(number).unwrap())
            .unwrap()
            .arithmetic_number;
        for rebase in rebases() {
            let input = rebase.transform_operations(&reference);
            let group = PointGroup::from_lattice(
                &rebase.transform_lattice(&Lattice { basis }),
                &project_rotations(&input),
            )
            .unwrap();
            assert_eq!(group.arithmetic_number, arithmetic_number);
            let witness = UnimodularTransformation::from_linear(group.prim_trans_mat);
            assert_eq!(witness.determinant(), rebase.determinant());
            let actual = project_rotations(&witness.transform_operations(&input));
            assert_eq!(actual.len(), reference_rotations.len());
            assert!(
                actual
                    .iter()
                    .all(|rotation| reference_rotations.contains(rotation))
            );
        }
    }
}

#[test]
fn magnetic_space_group_witness_from_lattice() {
    // P4_1 reference groups of construct types I, II, III, and IV.
    for uni_number in [667, 668, 669, 670] {
        let reference = magnetic_operations_from_uni_number(uni_number, true).unwrap();
        let lattice = Lattice {
            basis: Matrix3::from_diagonal(&vector![4.0, 4.0, 6.0]),
        };
        for rebase in rebases() {
            let input = rebase.transform_magnetic_operations(&reference);
            let group =
                MagneticSpaceGroup::from_lattice(&rebase.transform_lattice(&lattice), &input, 1e-8)
                    .unwrap();
            assert_eq!(group.uni_number, uni_number);
            assert_eq!(group.transformation.determinant(), rebase.determinant());
            let actual = group.transformation.transform_magnetic_operations(&input);
            for time_reversal in [false, true] {
                let spatial_parts = |operations: &moyo::base::MagneticOperations| {
                    operations
                        .iter()
                        .filter(|op| op.time_reversal == time_reversal)
                        .map(|op| op.operation.clone())
                        .collect()
                };
                assert_operations(&spatial_parts(&actual), &spatial_parts(&reference), 3);
            }
        }
    }
}

#[test]
fn layer_group_witness_from_lattice() {
    let reference = operations_from_layer_number(8, LayerSetting::Standard, true).unwrap();
    let rebase = UnimodularTransformation::new(
        matrix![0, -1, 0; 1, 4, 0; 0, 0, 1],
        vector![0.13, 0.27, 0.19],
    );
    let lattice = LayerLattice::new(
        rebase.transform_lattice(&Lattice {
            basis: Matrix3::from_diagonal(&vector![3.0, 4.0, 5.0]),
        }),
        1e-4,
        AngleTolerance::Default,
    )
    .unwrap();
    let input = rebase.transform_operations(&reference);
    let group = LayerGroup::from_lattice(&lattice, &input, LayerSetting::Standard, 1e-8).unwrap();
    assert_eq!(group.number, 8);
    // Only a and b are periodic: a wrong shift along c must not be hidden by wrapping.
    assert_operations(
        &group.transformation.transform_operations(&input),
        &reference,
        2,
    );
}

/// The identity and one integer matrix that is not a crystallographic rotation, for each
/// such matrix.
fn non_crystallographic_operations() -> Vec<Operations> {
    let rotations: [Rotation; 7] = [
        Rotation::zeros(),
        matrix![2, 0, 0; 0, 1, 0; 0, 0, 1],
        matrix![3, 1, 0; 2, 1, 0; 0, 0, 1],
        matrix![i32::MAX, 0, 0; 0, i32::MAX, 0; 0, 0, i32::MAX],
        Rotation::from_element(i32::MAX),
        Rotation::from_element(i32::MIN),
        // Trace and determinant of the inversion, but of infinite order
        matrix![-1, 1, 0; 0, -1, 0; 0, 0, -1],
    ];
    rotations
        .into_iter()
        .map(|rotation| {
            vec![
                Operation::identity(),
                Operation::new(rotation, vector![0.0, 0.0, 0.0]),
            ]
        })
        .collect()
}

/// Lattices that are not reduced, so that identification changes the basis of the
/// operations.
fn skewed_lattices() -> [Lattice; 2] {
    rebases().map(|rebase| {
        rebase.transform_lattice(&Lattice {
            basis: Matrix3::from_diagonal(&vector![4.0, 4.0, 6.0]),
        })
    })
}

#[test]
fn point_group_non_crystallographic_rotation_from_lattice() {
    for lattice in skewed_lattices() {
        for operations in non_crystallographic_operations() {
            assert_eq!(
                PointGroup::from_lattice(&lattice, &project_rotations(&operations)).unwrap_err(),
                MoyoError::GeometricCrystalClassIdentificationError
            );
        }
    }
}

#[test]
fn space_group_non_crystallographic_rotation_from_lattice() {
    for lattice in skewed_lattices() {
        for operations in non_crystallographic_operations() {
            assert_eq!(
                SpaceGroup::from_lattice(&lattice, &operations, Setting::Standard, 1e-8)
                    .unwrap_err(),
                MoyoError::GeometricCrystalClassIdentificationError
            );
        }
    }
}

#[test]
fn magnetic_space_group_non_crystallographic_rotation_from_lattice() {
    for lattice in skewed_lattices() {
        for operations in non_crystallographic_operations() {
            for time_reversal in [false, true] {
                // Only the non-crystallographic operation carries the time reversal
                let magnetic_operations = operations
                    .iter()
                    .map(|operation| {
                        MagneticOperation::from_operation(
                            operation.clone(),
                            time_reversal && operation.rotation != Rotation::identity(),
                        )
                    })
                    .collect();
                assert_eq!(
                    MagneticSpaceGroup::from_lattice(&lattice, &magnetic_operations, 1e-8)
                        .unwrap_err(),
                    MoyoError::GeometricCrystalClassIdentificationError
                );
            }
        }
    }
}

#[test]
fn magnetic_space_group_without_ordinary_operation_from_lattice() {
    // No operation at all, and only the time-reversed operations of the P4_1
    // reference groups of construct types II, III, and IV.
    let mut inputs: Vec<MagneticOperations> = vec![vec![]];
    for uni_number in [668, 669, 670] {
        let reference = magnetic_operations_from_uni_number(uni_number, true).unwrap();
        inputs.push(
            reference
                .into_iter()
                .filter(|operation| operation.time_reversal)
                .collect(),
        );
    }
    for lattice in skewed_lattices() {
        for input in &inputs {
            assert_eq!(
                MagneticSpaceGroup::from_lattice(&lattice, input, 1e-8).unwrap_err(),
                MoyoError::ConstructTypeIdentificationError
            );
        }
    }
}

#[test]
fn layer_group_non_crystallographic_rotation_from_lattice() {
    let rebase = UnimodularTransformation::from_linear(matrix![0, -1, 0; 1, 4, 0; 0, 0, 1]);
    let lattice = LayerLattice::new(
        rebase.transform_lattice(&Lattice {
            basis: Matrix3::from_diagonal(&vector![3.0, 4.0, 5.0]),
        }),
        1e-4,
        AngleTolerance::Default,
    )
    .unwrap();
    for operations in non_crystallographic_operations() {
        assert_eq!(
            LayerGroup::from_lattice(&lattice, &operations, LayerSetting::Standard, 1e-8)
                .unwrap_err(),
            MoyoError::GeometricCrystalClassIdentificationError
        );
    }
}

/// Copies of `operations`, each with one translation component that is not finite.
fn non_finite_translations(operations: &Operations) -> Vec<Operations> {
    let mut variants = vec![];
    for i in 0..operations.len() {
        for axis in 0..3 {
            for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut variant = operations.clone();
                variant[i].translation[axis] = value;
                variants.push(variant);
            }
        }
    }
    variants
}

/// P4_1 in the bases of `skewed_lattices`.
fn skewed_space_group_inputs() -> impl Iterator<Item = (Lattice, Operations)> {
    let reference = operations_from_number(76, Setting::Standard, true).unwrap();
    skewed_lattices()
        .into_iter()
        .zip(rebases())
        .map(move |(lattice, rebase)| (lattice, rebase.transform_operations(&reference)))
}

#[test]
fn space_group_nan_epsilon_from_lattice() {
    for (lattice, input) in skewed_space_group_inputs() {
        assert_eq!(
            SpaceGroup::from_lattice(&lattice, &input, Setting::Standard, f64::NAN).unwrap_err(),
            MoyoError::SpaceGroupTypeIdentificationError
        );
    }
}

#[test]
fn space_group_non_finite_translation_from_lattice() {
    for (lattice, input) in skewed_space_group_inputs() {
        for input in non_finite_translations(&input) {
            assert_eq!(
                SpaceGroup::from_lattice(&lattice, &input, Setting::Standard, 1e-8).unwrap_err(),
                MoyoError::SpaceGroupTypeIdentificationError
            );
        }
    }
}

/// P4_1 reference groups of construct types I, II, III, and IV in the bases of
/// `skewed_lattices`.
fn skewed_magnetic_space_group_inputs() -> impl Iterator<Item = (Lattice, MagneticOperations)> {
    [667, 668, 669, 670].into_iter().flat_map(|uni_number| {
        let reference = magnetic_operations_from_uni_number(uni_number, true).unwrap();
        skewed_lattices()
            .into_iter()
            .zip(rebases())
            .map(move |(lattice, rebase)| {
                (lattice, rebase.transform_magnetic_operations(&reference))
            })
    })
}

#[test]
fn magnetic_space_group_nan_epsilon_from_lattice() {
    for (lattice, input) in skewed_magnetic_space_group_inputs() {
        assert_eq!(
            MagneticSpaceGroup::from_lattice(&lattice, &input, f64::NAN).unwrap_err(),
            MoyoError::MagneticSpaceGroupTypeIdentificationError
        );
    }
}

#[test]
fn magnetic_space_group_non_finite_translation_from_lattice() {
    for (lattice, input) in skewed_magnetic_space_group_inputs() {
        let spatial_parts = input.iter().map(|op| op.operation.clone()).collect();
        for spatial_parts in non_finite_translations(&spatial_parts) {
            let input = spatial_parts
                .into_iter()
                .zip(&input)
                .map(|(operation, original)| {
                    MagneticOperation::from_operation(operation, original.time_reversal)
                })
                .collect();
            assert_eq!(
                MagneticSpaceGroup::from_lattice(&lattice, &input, 1e-8).unwrap_err(),
                MoyoError::MagneticSpaceGroupTypeIdentificationError
            );
        }
    }
}

/// Layer group p 2 1 1 (No. 8) in a basis that is not reduced.
fn skewed_layer_group_input() -> (LayerLattice, Operations) {
    let reference = operations_from_layer_number(8, LayerSetting::Standard, true).unwrap();
    let rebase = UnimodularTransformation::new(
        matrix![0, -1, 0; 1, 4, 0; 0, 0, 1],
        vector![0.13, 0.27, 0.19],
    );
    let lattice = LayerLattice::new(
        rebase.transform_lattice(&Lattice {
            basis: Matrix3::from_diagonal(&vector![3.0, 4.0, 5.0]),
        }),
        1e-4,
        AngleTolerance::Default,
    )
    .unwrap();
    (lattice, rebase.transform_operations(&reference))
}

#[test]
fn layer_group_nan_epsilon_from_lattice() {
    let (lattice, input) = skewed_layer_group_input();
    assert_eq!(
        LayerGroup::from_lattice(&lattice, &input, LayerSetting::Standard, f64::NAN).unwrap_err(),
        MoyoError::LayerGroupTypeIdentificationError
    );
}

#[test]
fn layer_group_non_finite_translation_from_lattice() {
    let (lattice, input) = skewed_layer_group_input();
    for input in non_finite_translations(&input) {
        assert_eq!(
            LayerGroup::from_lattice(&lattice, &input, LayerSetting::Standard, 1e-8).unwrap_err(),
            MoyoError::LayerGroupTypeIdentificationError
        );
    }
}
