mod common;

#[macro_use]
extern crate approx;

use nalgebra::{Matrix3, Rotation3, Vector3, matrix, vector};
use std::fs;
use std::path::Path;
use test_log::test;

use moyo::MoyoMagneticDataset;
use moyo::base::{
    AngleTolerance, Collinear, Lattice, MagneticCell, MagneticMoment, NonCollinear,
    RotationMagneticMomentAction,
};
use moyo::data::{
    ConstructType, NUM_MAGNETIC_SPACE_GROUP_TYPES, get_magnetic_space_group_type,
    magnetic_operations_from_uni_number,
};

fn assert_magnetic_dataset_with_default<M: MagneticMoment>(
    magnetic_cell: &MagneticCell<M>,
    symprec: f64,
    action: RotationMagneticMomentAction,
) -> MoyoMagneticDataset<M> {
    assert_magnetic_dataset(
        magnetic_cell,
        symprec,
        AngleTolerance::default(),
        None,
        action,
    )
}

/// Sanity-check MoyoMagneticDataset
fn assert_magnetic_dataset<M: MagneticMoment>(
    magnetic_cell: &MagneticCell<M>,
    symprec: f64,
    angle_tolerance: AngleTolerance,
    mag_symprec: Option<f64>,
    action: RotationMagneticMomentAction,
) -> MoyoMagneticDataset<M> {
    let rotate_basis = true;
    let dataset = MoyoMagneticDataset::new(
        magnetic_cell,
        symprec,
        angle_tolerance,
        mag_symprec,
        action,
        rotate_basis,
    )
    .unwrap();

    // std_mag_cell
    let std_dataset = MoyoMagneticDataset::new(
        &dataset.std_mag_cell,
        symprec,
        angle_tolerance,
        mag_symprec,
        action,
        rotate_basis,
    )
    .unwrap();
    assert_eq!(std_dataset.uni_number, dataset.uni_number);

    // prim_std_mag_cell
    let prim_std_dataset = MoyoMagneticDataset::new(
        &dataset.prim_std_mag_cell,
        symprec,
        angle_tolerance,
        mag_symprec,
        action,
        rotate_basis,
    )
    .unwrap();
    assert_eq!(prim_std_dataset.uni_number, dataset.uni_number);

    common::assert_lattice_standardization(
        &magnetic_cell.cell.lattice.basis,
        &dataset.std_mag_cell.cell.lattice.basis,
        &dataset.prim_std_mag_cell.cell.lattice.basis,
        &dataset.std_linear,
        &dataset.prim_std_linear,
        &dataset.std_rotation_matrix,
    );
    // TODO: std_origin_shift
    // TODO: prim_origin_shift

    assert_eq!(dataset.mapping_std_prim.len(), magnetic_cell.num_atoms());

    dataset
}

#[test]
fn test_with_rutile() {
    let lattice = Lattice::new(Matrix3::identity());
    let positions = vec![
        // Ti (2a)
        vector![0.0, 0.0, 0.0],
        vector![0.5, 0.5, 0.5],
        // O (4f)
        vector![0.3, 0.3, 0.0],
        vector![0.7, 0.7, 0.0],
        vector![0.2, 0.8, 0.5],
        vector![0.8, 0.2, 0.5],
    ];
    let numbers = vec![0, 0, 1, 1, 1, 1];

    let symprec = 1e-4;
    let action = RotationMagneticMomentAction::Polar;

    {
        // Type-I, 136.495: -P 4n 2n
        let magmoms = vec![
            Collinear(0.7),
            Collinear(0.7),
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
        ];
        let magnetic_cell =
            MagneticCell::new(lattice.clone(), positions.clone(), numbers.clone(), magmoms);
        let dataset = assert_magnetic_dataset_with_default(&magnetic_cell, symprec, action);

        assert_eq!(dataset.uni_number, 1155);
    }

    {
        // Type-II, "136.496": -P 4n 2n 1'
        let magmoms = vec![
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
        ];
        let magnetic_cell =
            MagneticCell::new(lattice.clone(), positions.clone(), numbers.clone(), magmoms);
        let dataset = assert_magnetic_dataset_with_default(&magnetic_cell, symprec, action);

        assert_eq!(dataset.uni_number, 1156);
    }

    {
        // Type-III, "136.498": -P 4n' 2n'
        let magmoms = vec![
            Collinear(0.7),
            Collinear(-0.7),
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
            Collinear(0.0),
        ];
        let magnetic_cell =
            MagneticCell::new(lattice.clone(), positions.clone(), numbers.clone(), magmoms);
        let dataset = assert_magnetic_dataset_with_default(&magnetic_cell, symprec, action);

        assert_eq!(dataset.uni_number, 1158);
        assert_eq!(dataset.num_magnetic_operations(), 16);
        assert_eq!(dataset.orbits, vec![0, 0, 2, 2, 2, 2]);
        assert_eq!(dataset.std_mag_cell.num_atoms(), 6);
        assert_eq!(dataset.prim_std_mag_cell.num_atoms(), 6);
        assert_eq!(dataset.mapping_std_prim, vec![0, 1, 2, 3, 4, 5]);
    }
}

#[test]
fn test_with_rutile_type4() {
    let lattice = Lattice::new(matrix![
        5.0, 0.0, 0.0;
        0.0, 5.0, 0.0;
        0.0, 0.0, 6.0;
    ]);
    let positions = vec![
        // Ti (2a)
        vector![0.0, 0.0, 0.0],
        vector![0.5, 0.5, 0.25],
        // O (4f)
        vector![0.3, 0.3, 0.0],
        vector![0.7, 0.7, 0.0],
        vector![0.2, 0.8, 0.25],
        vector![0.8, 0.2, 0.25],
        // Ti (2a)
        vector![0.0, 0.0, 0.5],
        vector![0.5, 0.5, 0.75],
        // O (4f)
        vector![0.3, 0.3, 0.5],
        vector![0.7, 0.7, 0.5],
        vector![0.2, 0.8, 0.75],
        vector![0.8, 0.2, 0.75],
    ];
    let numbers = vec![0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1];
    let magmoms = vec![
        // Ti (2a)
        Collinear(0.3),
        Collinear(0.3),
        // O (4f)
        Collinear(0.0),
        Collinear(0.0),
        Collinear(0.0),
        Collinear(0.0),
        // Ti (2a)
        Collinear(-0.3),
        Collinear(-0.3),
        // O (4f)
        Collinear(0.0),
        Collinear(0.0),
        Collinear(0.0),
        Collinear(0.0),
    ];
    let magnetic_cell = MagneticCell::new(lattice, positions, numbers, magmoms);

    let symprec = 1e-4;
    let action = RotationMagneticMomentAction::Polar;

    let dataset = assert_magnetic_dataset_with_default(&magnetic_cell, symprec, action);

    assert_eq!(dataset.uni_number, 932);
}

#[test]
fn test_with_pyrochlore() {
    let path = Path::new("tests/assets/pyrochlore.json");
    let magnetic_cell: MagneticCell<NonCollinear> =
        serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-4;
    let action = RotationMagneticMomentAction::Axial;

    let _dataset = assert_magnetic_dataset_with_default(&magnetic_cell, symprec, action);
}

#[test]
fn test_strained_noncollinear_standardization() {
    let original: MagneticCell<NonCollinear> =
        serde_json::from_str(&fs::read_to_string("tests/assets/pyrochlore.json").unwrap()).unwrap();
    let action = RotationMagneticMomentAction::Axial;
    let reference = MoyoMagneticDataset::with_default(&original, 1e-4, action).unwrap();
    let strain = matrix![
        1.0007, 0.0002, -0.0003;
        0.0002, 0.9995, 0.0001;
        -0.0003, 0.0001, 1.0003;
    ];
    for handedness in [1.0, -1.0] {
        let frame = Rotation3::from_euler_angles(0.37, -0.21, 0.13).into_inner()
            * Matrix3::from_diagonal(&vector![1.0, 1.0, handedness]);
        let input = MagneticCell::new(
            original.cell.lattice.rotate(&(frame * strain)),
            original.cell.positions.clone(),
            original.cell.numbers.clone(),
            original
                .magnetic_moments
                .iter()
                .map(|m| m.act_rotation(&frame, action))
                .collect(),
        );
        let mut outputs = Vec::new();
        for rotate_basis in [false, true] {
            let dataset = MoyoMagneticDataset::new(
                &input,
                0.05,
                AngleTolerance::default(),
                Some(0.02),
                action,
                rotate_basis,
            )
            .unwrap();
            assert_eq!(dataset.uni_number, reference.uni_number);
            for (cell, primitive) in [
                (&dataset.std_mag_cell, false),
                (&dataset.prim_std_mag_cell, true),
            ] {
                let operations =
                    magnetic_operations_from_uni_number(dataset.uni_number, primitive).unwrap();
                let metric = cell.cell.lattice.metric_tensor();
                for operation in operations.iter() {
                    let rotation = operation.operation.rotation.map(f64::from);
                    assert_relative_eq!(
                        rotation.transpose() * metric * rotation,
                        metric,
                        epsilon = 1e-10
                    );
                    let cart_rotation = operation.operation.cartesian_rotation(&cell.cell.lattice);
                    assert_relative_eq!(
                        cart_rotation.transpose() * cart_rotation,
                        Matrix3::identity(),
                        epsilon = 1e-12
                    );
                    for (i, position) in cell.cell.positions.iter().enumerate() {
                        let image = rotation * position + operation.operation.translation;
                        let j = cell
                            .cell
                            .positions
                            .iter()
                            .enumerate()
                            .find_map(|(j, target)| {
                                let delta = image - target;
                                (cell.cell.numbers[i] == cell.cell.numbers[j]
                                    && (delta - delta.map(f64::round)).norm() < 1e-12)
                                    .then_some(j)
                            })
                            .unwrap();
                        let image_moment = cell.magnetic_moments[i].act_magnetic_operation(
                            &cart_rotation,
                            operation.time_reversal,
                            action,
                        );
                        assert_relative_eq!(
                            image_moment.0,
                            cell.magnetic_moments[j].0,
                            epsilon = 1e-12
                        );
                    }
                }
            }
            outputs.push(dataset);
        }
        let [fixed, rotated] = outputs.as_slice() else {
            unreachable!()
        };
        assert_relative_eq!(
            fixed.std_rotation_matrix,
            Matrix3::identity(),
            epsilon = 1e-12
        );
        assert_relative_eq!(
            rotated.std_rotation_matrix.determinant(),
            1.0,
            epsilon = 1e-12
        );
        assert_relative_eq!(
            rotated.std_rotation_matrix * fixed.std_mag_cell.cell.lattice.basis,
            rotated.std_mag_cell.cell.lattice.basis,
            epsilon = 1e-12,
        );
        for (fixed_moment, rotated_moment) in fixed
            .std_mag_cell
            .magnetic_moments
            .iter()
            .zip(&rotated.std_mag_cell.magnetic_moments)
        {
            assert_relative_eq!(
                rotated.std_rotation_matrix * fixed_moment.0,
                rotated_moment.0,
                epsilon = 1e-12
            );
        }
    }
}

#[test]
fn test_strained_left_handed_monoclinic_standardization() {
    let action = RotationMagneticMomentAction::Axial;
    let frame = Rotation3::from_euler_angles(0.37, -0.21, 0.13).into_inner();
    let make_cell = |basis| {
        MagneticCell::new(
            Lattice::from_basis(basis).rotate(&frame),
            vec![vector![0.0, 0.0, 0.0]],
            vec![1],
            vec![NonCollinear(frame * vector![0.0, 1.0, 0.0])],
        )
    };
    let original = make_cell([[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [-0.7, 0.0, -6.0]]);
    let reference = MoyoMagneticDataset::with_default(&original, 1e-4, action).unwrap();
    let input = make_cell([
        [4.01, 0.002, 0.0],
        [0.003, 5.01, 0.002],
        [-0.7, 0.004, -6.01],
    ]);

    // A twofold axis along b removes the ab and bc metric terms, preserving ac.
    let mut expected_metric = input.cell.lattice.metric_tensor();
    expected_metric[(0, 1)] = 0.0;
    expected_metric[(1, 0)] = 0.0;
    expected_metric[(1, 2)] = 0.0;
    expected_metric[(2, 1)] = 0.0;
    assert!(expected_metric[(0, 2)].abs() > 1.0);

    for rotate_basis in [false, true] {
        let dataset = MoyoMagneticDataset::new(
            &input,
            0.05,
            AngleTolerance::default(),
            Some(0.02),
            action,
            rotate_basis,
        )
        .unwrap();
        assert_eq!(dataset.uni_number, reference.uni_number);
        for (cell, linear) in [
            (&dataset.std_mag_cell, dataset.std_linear),
            (&dataset.prim_std_mag_cell, dataset.prim_std_linear),
        ] {
            assert!(cell.cell.lattice.basis.determinant() > 0.0);
            assert!(linear.determinant() < 0.0);
            assert_relative_eq!(
                cell.cell.lattice.metric_tensor(),
                linear.transpose() * expected_metric * linear,
                epsilon = 1e-10
            );
        }
    }
}

#[test]
fn test_with_large_mag_symprec() {
    // https://github.com/spglib/moyo/issues/295
    // With these borderline tolerances the magnetic operation set may not be closed.
    // The requirement is only that `MoyoMagneticDataset::new` does not panic; it may
    // either succeed or return a `MoyoError` such as `TooLargeToleranceError`.
    let magnetic_cell = MagneticCell::new(
        Lattice::from_basis([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        vec![[0.0, 0.0, 0.0].into(), [0.25, 0.25, 0.25].into()],
        vec![1, 1],
        vec![Collinear(0.003), Collinear(0.005)],
    );
    let symprec = 1e-2;
    let angle_tolerance = AngleTolerance::default();
    let mag_symprec = 1e-2;
    let action = RotationMagneticMomentAction::Axial;
    let rotate_basis = false;

    let _ = MoyoMagneticDataset::new(
        &magnetic_cell,
        symprec,
        angle_tolerance,
        Some(mag_symprec),
        action,
        rotate_basis,
    );
}

#[rstest::rstest]
#[case::triclinic(3, matrix![3.0, 0.0, 0.0; 0.2, 4.0, 0.0; 0.1, 0.3, 5.0])]
#[case::centered_monoclinic(23, matrix![3.0, 0.0, 0.0; 0.0, 4.0, 0.0; -1.0, 0.0, 5.0])]
#[case::nonsymmorphic_tetragonal(932, matrix![5.0, 0.0, 0.0; 0.0, 5.0, 0.0; 0.0, 0.0, 6.0])]
#[test_log::test]
fn test_type4_position_refinement(
    #[case] uni_number: i32,
    #[case] basis: Matrix3<f64>,
    #[values(Vector3::zeros(), vector![0.83, -0.31, 0.47])] origin_shift: Vector3<f64>,
) {
    check_type4_position_refinement(
        uni_number,
        basis,
        origin_shift,
        [Collinear(1.0), Collinear(2.0)],
        RotationMagneticMomentAction::Polar,
    );
    check_type4_position_refinement(
        uni_number,
        basis,
        origin_shift,
        [
            NonCollinear(vector![0.2, 0.3, 1.0]),
            NonCollinear(vector![0.4, -0.2, 0.7]),
        ],
        RotationMagneticMomentAction::Axial,
    );
}

fn check_type4_position_refinement<M: MagneticMoment>(
    uni_number: i32,
    basis: Matrix3<f64>,
    origin_shift: Vector3<f64>,
    seed_moments: [M; 2],
    action: RotationMagneticMomentAction,
) {
    let lattice = Lattice::new(basis);
    let operations = magnetic_operations_from_uni_number(uni_number, false).unwrap();
    let mut exact_positions = vec![];
    let mut displacements = vec![];
    let mut numbers = vec![];
    let mut moments = vec![];
    for ((species, seed), moment) in [
        (1, vector![0.137, 0.239, 0.371]),
        (2, vector![0.291, 0.113, 0.083]),
    ]
    .into_iter()
    .zip(&seed_moments)
    {
        for operation in &operations {
            let rotation = operation.operation.rotation.map(f64::from);
            // Retain positions outside the unit cell.
            exact_positions.push(rotation * seed + operation.operation.translation + origin_shift);
            // Each unitary orbit stays exact, while anti-translation partners
            // receive opposite displacements. Their exact average is the seed orbit.
            let sign = if operation.time_reversal { -1.0 } else { 1.0 };
            displacements.push(sign * rotation * vector![1.0, -2.0, 3.0]);
            numbers.push(species);
            moments.push(moment.act_magnetic_operation(
                &operation.operation.cartesian_rotation(&lattice),
                operation.time_reversal,
                action,
            ));
        }
    }

    for handedness in [1.0, -1.0] {
        let frame = Rotation3::from_euler_angles(0.37, -0.21, 0.13).into_inner()
            * Matrix3::from_diagonal(&vector![1.0, 1.0, handedness]);
        for perturbation in [0.0, 1e-4] {
            let input = MagneticCell::new(
                lattice.rotate(&frame),
                exact_positions
                    .iter()
                    .zip(&displacements)
                    .map(|(position, delta)| position + perturbation * delta)
                    .collect(),
                numbers.clone(),
                moments
                    .iter()
                    .map(|moment| moment.act_rotation(&frame, action))
                    .collect(),
            );
            for rotate_basis in [false, true] {
                let dataset = MoyoMagneticDataset::new(
                    &input,
                    0.05,
                    AngleTolerance::default(),
                    Some(1e-4),
                    action,
                    rotate_basis,
                )
                .unwrap();
                assert_eq!(dataset.uni_number, uni_number);
                // The expected positions come from the unperturbed orbit, independently
                // of the refinement algorithm. Use the returned input-to-output mapping.
                let linear_inv = dataset.prim_std_linear.try_inverse().unwrap();
                for (i, position) in exact_positions.iter().enumerate() {
                    let j = dataset.mapping_std_prim[i];
                    let expected = linear_inv * (position - dataset.prim_std_origin_shift);
                    let delta = dataset.prim_std_mag_cell.cell.positions[j] - expected;
                    assert!((delta - delta.map(f64::round)).norm() < 1e-12);
                    assert!(
                        dataset.prim_std_mag_cell.magnetic_moments[j].is_close(
                            &input.magnetic_moments[i]
                                .act_rotation(&dataset.std_rotation_matrix, action),
                            1e-12,
                        )
                    );
                }
                // Both outputs must describe the same sites in their respective
                // coordinate systems, including the selected origin.
                let prim_cell = &dataset.prim_std_mag_cell;
                let conv_cell = &dataset.std_mag_cell;
                let mut multiplicities = vec![0; prim_cell.num_atoms()];
                for (i, position) in conv_cell.cell.positions.iter().enumerate() {
                    let prim_position = linear_inv
                        * (dataset.std_linear * position + dataset.std_origin_shift
                            - dataset.prim_std_origin_shift);
                    let j = prim_cell
                        .cell
                        .positions
                        .iter()
                        .enumerate()
                        .find_map(|(j, target)| {
                            let delta = prim_position - target;
                            (conv_cell.cell.numbers[i] == prim_cell.cell.numbers[j]
                                && (delta - delta.map(f64::round)).norm() < 1e-12)
                                .then_some(j)
                        })
                        .expect(
                            "conventional site must match a primitive site at the selected origin",
                        );
                    multiplicities[j] += 1;
                    assert!(
                        conv_cell.magnetic_moments[i]
                            .is_close(&prim_cell.magnetic_moments[j], 1e-12)
                    );
                }
                for multiplicity in multiplicities {
                    assert_eq!(multiplicity * prim_cell.num_atoms(), conv_cell.num_atoms());
                }
                assert_uni_setting(&dataset, action);
            }
        }
    }
}

/// Check that the standardized magnetic cells have the symmetry of the database
/// representative of `dataset.uni_number`
fn assert_uni_setting<M: MagneticMoment>(
    dataset: &MoyoMagneticDataset<M>,
    action: RotationMagneticMomentAction,
) {
    let uni_number = dataset.uni_number;
    for (cell, primitive) in [
        (&dataset.std_mag_cell, false),
        (&dataset.prim_std_mag_cell, true),
    ] {
        let target = magnetic_operations_from_uni_number(uni_number, primitive).unwrap();
        for operation in target {
            let mut visited = vec![false; cell.num_atoms()];
            let cart_rotation = operation.operation.cartesian_rotation(&cell.cell.lattice);
            for (i, position) in cell.cell.positions.iter().enumerate() {
                let image = operation.operation.rotation.map(f64::from) * position
                    + operation.operation.translation;
                let j = cell
                    .cell
                    .positions
                    .iter()
                    .enumerate()
                    .find_map(|(j, target)| {
                        let delta = image - target;
                        (cell.cell.numbers[i] == cell.cell.numbers[j]
                            && (delta - delta.map(f64::round)).norm() < 1e-12)
                            .then_some(j)
                    })
                    .unwrap_or_else(|| {
                        panic!(
                            "UNI {uni_number}, primitive {primitive}: {operation:?}; linear {:?}; origin {:?}",
                            dataset.std_linear, dataset.std_origin_shift,
                        )
                    });
                assert!(!visited[j]);
                visited[j] = true;
                assert!(
                    cell.magnetic_moments[i]
                        .act_magnetic_operation(&cart_rotation, operation.time_reversal, action)
                        .is_close(&cell.magnetic_moments[j], 1e-12),
                    "UNI {uni_number}, primitive {primitive}: {operation:?}",
                );
            }
        }
    }
}

/// Lattices of each lattice system from the least symmetric one. Axis lengths appear in every
/// order the lattice system allows, because the conventional basis is chosen by them.
fn lattices_by_lattice_system() -> Vec<Vec<Lattice>> {
    let orders = [
        [4.0, 5.0, 6.0],
        [4.0, 6.0, 5.0],
        [5.0, 4.0, 6.0],
        [5.0, 6.0, 4.0],
        [6.0, 4.0, 5.0],
        [6.0, 5.0, 4.0],
    ];
    let lattices = |basis: fn(f64, f64, f64) -> [[f64; 3]; 3]| {
        orders
            .iter()
            .map(|&[a, b, c]| Lattice::from_basis(basis(a, b, c)))
            .collect::<Vec<_>>()
    };
    vec![
        lattices(|a, b, c| [[a, 0.0, 0.0], [0.2, b, 0.0], [0.1, 0.3, c]]),
        lattices(|a, b, c| [[a, 0.0, 0.0], [0.0, b, 0.0], [-1.0, 0.0, c]]),
        lattices(|a, b, c| [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]]),
        vec![
            Lattice::from_basis([[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 6.0]]),
            Lattice::from_basis([[6.0, 0.0, 0.0], [0.0, 6.0, 0.0], [0.0, 0.0, 4.0]]),
        ],
        vec![
            Lattice::from_basis([
                [4.0, 0.0, 0.0],
                [-2.0, 12.0_f64.sqrt(), 0.0],
                [0.0, 0.0, 6.0],
            ]),
            Lattice::from_basis([
                [6.0, 0.0, 0.0],
                [-3.0, 27.0_f64.sqrt(), 0.0],
                [0.0, 0.0, 4.0],
            ]),
        ],
        vec![Lattice::from_basis([
            [4.0, 0.0, 0.0],
            [0.0, 4.0, 0.0],
            [0.0, 0.0, 4.0],
        ])],
    ]
}

/// https://github.com/spglib/moyo/issues/531
#[test]
fn test_standardized_magnetic_cells_in_uni_setting() {
    let action = RotationMagneticMomentAction::Axial;
    let lattices_by_lattice_system = lattices_by_lattice_system();
    for uni_number in 1..=NUM_MAGNETIC_SPACE_GROUP_TYPES as i32 {
        let operations = magnetic_operations_from_uni_number(uni_number, false).unwrap();
        let is_type2 = get_magnetic_space_group_type(uni_number)
            .unwrap()
            .construct_type
            == ConstructType::Type2;
        let lattices = lattices_by_lattice_system
            .iter()
            .find(|lattices| {
                let metric = lattices[0].metric_tensor();
                operations.iter().all(|operation| {
                    let rotation = operation.operation.rotation.map(f64::from);
                    (rotation.transpose() * metric * rotation - metric).norm() < 1e-10
                })
            })
            .unwrap();
        for lattice in lattices {
            // Two orbits of general positions, so that the crystal has no more symmetry
            let mut positions: Vec<Vector3<f64>> = vec![];
            let mut numbers = vec![];
            let mut moments = vec![];
            for (species, seed, moment) in [
                (
                    1,
                    vector![0.137, 0.239, 0.371],
                    NonCollinear(vector![0.2, 0.3, 1.0]),
                ),
                (
                    2,
                    vector![0.291, 0.113, 0.083],
                    NonCollinear(vector![0.4, -0.2, 0.7]),
                ),
            ] {
                for operation in &operations {
                    // 1' maps each site to itself, and only a zero moment is invariant
                    if is_type2 && operation.time_reversal {
                        continue;
                    }
                    positions.push(
                        operation.operation.rotation.map(f64::from) * seed
                            + operation.operation.translation,
                    );
                    numbers.push(species);
                    moments.push(if is_type2 {
                        NonCollinear(Vector3::zeros())
                    } else {
                        moment.act_magnetic_operation(
                            &operation.operation.cartesian_rotation(lattice),
                            operation.time_reversal,
                            action,
                        )
                    });
                }
            }
            let input = MagneticCell::new(lattice.clone(), positions, numbers, moments);
            let dataset = MoyoMagneticDataset::with_default(&input, 1e-4, action).unwrap();
            assert_eq!(dataset.uni_number, uni_number);
            assert_uni_setting(&dataset, action);
        }
    }
}
