mod common;

#[macro_use]
extern crate approx;

use nalgebra::{Cholesky, Matrix3, Vector3, matrix, vector};
use std::fs;
use std::path::Path;
use test_log::test;

use moyo::MoyoDataset;
use moyo::base::{
    AngleTolerance, Cell, Lattice, MoyoError, Operation, Permutation, Rotation, Translation,
    UnimodularTransformation,
};
use moyo::data::{HallNumber, HallSymbol, Setting, hall_symbol_entry, operations_from_number};

fn assert_dataset_with_default(cell: &Cell, symprec: f64) -> MoyoDataset {
    assert_dataset(cell, symprec, AngleTolerance::default(), Setting::default())
}

/// Sanity-check MoyoDataset
fn assert_dataset(
    cell: &Cell,
    symprec: f64,
    angle_tolerance: AngleTolerance,
    setting: Setting,
) -> MoyoDataset {
    let rotate_basis = true;
    let dataset = MoyoDataset::new(cell, symprec, angle_tolerance, setting, rotate_basis).unwrap();

    // Check if operations are unique
    let num_operations = dataset.operations.len();
    for i in 0..num_operations {
        for j in i + 1..num_operations {
            if dataset.operations[i].rotation != dataset.operations[j].rotation {
                continue;
            }
            let mut diff = dataset.operations[i].translation - dataset.operations[j].translation;
            diff -= diff.map(|x| x.round());
            assert!(diff.iter().any(|x| x.abs() > 1e-4));
        }
    }

    for operation in dataset.operations.iter() {
        // Check if operation induces permutation
        let permutation =
            permutation_from_operation(cell, &operation.rotation, &operation.translation).unwrap();

        // For pure translation, check if mapped to the same site
        if operation.rotation == Rotation::identity() {
            for i in 0..cell.num_atoms() {
                let j = permutation.apply(i);
                assert_eq!(dataset.mapping_std_prim[i], dataset.mapping_std_prim[j]);
            }
        }

        for i in 0..cell.num_atoms() {
            let j = permutation.apply(i);
            assert_eq!(cell.numbers[i], cell.numbers[j]);
            // Check if belong to the same orbit
            assert_eq!(dataset.orbits[i], dataset.orbits[j]);
        }
    }

    // std_cell
    let std_dataset = MoyoDataset::new(
        &dataset.std_cell,
        symprec,
        angle_tolerance,
        setting,
        rotate_basis,
    )
    .unwrap();
    assert_eq!(std_dataset.number, dataset.number);
    assert_eq!(std_dataset.hall_number, dataset.hall_number);
    assert_eq!(std_dataset.pearson_symbol, dataset.pearson_symbol);
    // TODO: No transformation or rotation for std_cell input
    // assert_eq!(std_dataset.std_linear, Matrix3::identity());
    // assert_relative_eq!(std_dataset.std_origin_shift, Vector3::zeros());
    // assert_relative_eq!(std_dataset.std_rotation_matrix, Matrix3::identity());

    // prim_std_cell
    let prim_std_dataset = MoyoDataset::new(
        &dataset.prim_std_cell,
        symprec,
        angle_tolerance,
        setting,
        rotate_basis,
    )
    .unwrap();
    assert_eq!(prim_std_dataset.number, dataset.number);
    assert_eq!(prim_std_dataset.hall_number, dataset.hall_number);
    assert_eq!(prim_std_dataset.pearson_symbol, dataset.pearson_symbol);

    common::assert_lattice_standardization(
        &cell.lattice.basis,
        &dataset.std_cell.lattice.basis,
        &dataset.prim_std_cell.lattice.basis,
        &dataset.std_linear,
        &dataset.prim_std_linear,
        &dataset.std_rotation_matrix,
    );
    // TODO: std_origin_shift
    // TODO: prim_origin_shift

    // The primitive standardized cell is related to the standardized cell by the fixed
    // primitive-to-conventional matrix of the centering: A_std = A_prim * Q
    let centering_linear = hall_symbol_entry(dataset.hall_number)
        .unwrap()
        .centering
        .linear()
        .map(|e| e as f64);
    assert_relative_eq!(
        dataset.prim_std_cell.lattice.basis * centering_linear,
        dataset.std_cell.lattice.basis,
        epsilon = 1e-8
    );

    assert_eq!(dataset.mapping_std_prim.len(), cell.num_atoms());

    // Check handedness
    assert!(dataset.std_cell.lattice.basis.determinant() > 0.0);
    assert!(dataset.prim_std_cell.lattice.basis.determinant() > 0.0);
    assert_eq!(
        dataset.std_linear.determinant().signum(),
        cell.lattice.basis.determinant().signum()
    );
    assert_eq!(
        dataset.prim_std_linear.determinant().signum(),
        cell.lattice.basis.determinant().signum()
    );
    assert!(dataset.std_rotation_matrix.determinant() > 0.0);

    dataset
}

/// O(num_atoms^2)
fn permutation_from_operation(
    cell: &Cell,
    rotation: &Rotation,
    translation: &Translation,
) -> Option<Permutation> {
    let mut visited = vec![false; cell.num_atoms()];
    let mut mapping = vec![0; cell.num_atoms()];
    for i in 0..cell.num_atoms() {
        let new_pos = rotation.map(|e| e as f64) * cell.positions[i] + translation;
        let mut overlap = false;
        for j in 0..cell.num_atoms() {
            if visited[j] {
                continue;
            }
            let mut diff = new_pos - cell.positions[j];
            diff -= diff.map(|x| x.round());
            if diff.iter().all(|x| x.abs() < 1e-4) {
                visited[j] = true;
                mapping[i] = j;
                overlap = true;
                break;
            }
        }
        if !overlap {
            return None;
        }
    }
    Some(Permutation::new(mapping))
}

#[test]
fn test_noisy_bcc_long_supercell() {
    for n in [16, 24, 32] {
        let lattice = Lattice::new(Matrix3::from_diagonal(&vector![
            2.87 * n as f64,
            2.87,
            2.87
        ]));
        let inverse = lattice.basis.try_inverse().unwrap();
        let positions = [0.0, 0.5]
            .into_iter()
            .flat_map(|x| (0..n).map(move |i| vector![(x + i as f64) / n as f64, x, x]))
            .enumerate()
            .map(|(i, position)| {
                let i = i as f64;
                position + inverse * (0.01 * vector![i.sin(), (1.7 * i).cos(), (2.3 * i).sin()])
            })
            .collect();
        let cell = Cell::new(lattice, positions, vec![26; 2 * n]);
        let dataset = MoyoDataset::with_default(&cell, 0.1).unwrap();

        assert_eq!(dataset.number, 229, "{n} conventional bcc cells");
        assert_eq!(dataset.prim_std_cell.num_atoms(), 1);
        assert_eq!(dataset.mapping_std_prim, vec![0; 2 * n]);
        assert_relative_eq!(
            dataset.prim_std_linear.determinant().abs(),
            1.0 / (2 * n) as f64,
            epsilon = 1e-12
        );
    }
}

#[test]
fn test_with_fcc() {
    let lattice = Lattice::new(Matrix3::identity());
    let positions = vec![
        vector![0.0, 0.0, 0.0],
        vector![0.0, 0.5, 0.5],
        vector![0.5, 0.0, 0.5],
        vector![0.5, 0.5, 0.0],
    ];
    let numbers = vec![0, 0, 0, 0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 225); // Fm-3m
    assert_eq!(dataset.hall_number, 523);
    assert_eq!(dataset.num_operations(), 48 * 4);
    assert_eq!(dataset.orbits, vec![0, 0, 0, 0]);
    assert_eq!(dataset.wyckoffs, vec!['a', 'a', 'a', 'a']);
    assert_eq!(dataset.pearson_symbol, "cF4");
}

#[test]
fn test_normalizer_wyckoff_positions_perovskite() {
    // Cubic perovskite ABO3, Pm-3m (No. 221):
    //   A at 1a (0,0,0), B at 1b (1/2,1/2,1/2), O at 3c (face centers).
    let a = 4.0;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        0.0, a, 0.0;
        0.0, 0.0, a;
    ]);
    let positions = vec![
        Vector3::new(0.0, 0.0, 0.0), // A (1a)
        Vector3::new(0.5, 0.5, 0.5), // B (1b)
        Vector3::new(0.5, 0.5, 0.0), // O (3c)
        Vector3::new(0.5, 0.0, 0.5), // O (3c)
        Vector3::new(0.0, 0.5, 0.5), // O (3c)
    ];
    let numbers = vec![0, 1, 2, 2, 2];
    let cell = Cell::new(lattice, positions, numbers);
    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_eq!(dataset.number, 221); // Pm-3m
    assert_eq!(dataset.orbits, vec![0, 1, 2, 2, 2]);
    assert_eq!(dataset.wyckoffs, vec!['a', 'b', 'c', 'c', 'c']);

    let result = dataset.normalizer_wyckoff_positions(false, true).unwrap();
    let normalizer = dataset.euclidean_normalizer(false).unwrap();

    // Per-atom Wyckoff letters in `std_cell` order, as a string.
    let word =
        |seq: &[moyo::data::WyckoffPosition]| -> String { seq.iter().map(|w| w.letter).collect() };

    // Identity setting (this dataset's own): A->a, B->b, O->c.
    assert_eq!(word(&result.wyckoffs), "abccc");

    // Two distinct Wyckoff sequences under the normalizer: the identity "abccc"
    // and "baddd" -- the Euclidean normalizer of Pm-3m is Im-3m, whose extra
    // (1/2,1/2,1/2) translation swaps Wyckoff a<->b and c<->d.
    let sequences: std::collections::BTreeSet<String> = result
        .coset_representatives
        .iter()
        .map(|(_, seq)| word(seq))
        .collect();
    assert_eq!(
        sequences,
        ["abccc".to_string(), "baddd".to_string()]
            .into_iter()
            .collect()
    );

    // Multiplicity is invariant: {1, 1, 3, 3, 3} for every sequence.
    for (_, seq) in result.coset_representatives.iter() {
        let mut mults: Vec<usize> = seq.iter().map(|w| w.multiplicity).collect();
        mults.sort();
        assert_eq!(mults, vec![1, 1, 3, 3, 3]);
    }

    // Orbit-stabilizer: |stabilizer| * (#distinct sequences) == |normalizer|.
    assert_eq!(
        result.stabilizer.len() * result.coset_representatives.len(),
        normalizer.operations().len()
    );

    // The `primitive` flag only changes the basis of the returned operations;
    // the Wyckoff sequences and the stabilizer size are basis-independent.
    let result_conv = dataset.normalizer_wyckoff_positions(false, false).unwrap();
    assert_eq!(result_conv.stabilizer.len(), result.stabilizer.len());
    let sequences_conv: std::collections::BTreeSet<String> = result_conv
        .coset_representatives
        .iter()
        .map(|(_, seq)| word(seq))
        .collect();
    assert_eq!(sequences_conv, sequences);
}

/// Distinct images of `position` under `operations`, reduced into the unit cell.
fn expand_sites(position: &Vector3<f64>, operations: &[Operation]) -> Vec<Vector3<f64>> {
    let mut sites: Vec<Vector3<f64>> = vec![];
    for op in operations {
        let new_site =
            (op.rotation.map(|e| e as f64) * position + op.translation).map(|e| e.rem_euclid(1.0));
        let overlap = sites.iter().any(|site| {
            let mut diff = site - new_site;
            diff -= diff.map(|x| x.round());
            diff.iter().all(|x| x.abs() < 1e-6)
        });
        if !overlap {
            sites.push(new_site);
        }
    }
    sites
}

#[test]
fn test_normalizer_wyckoff_positions_ag3po4() {
    // Ag3PO4, P-43n (No. 218). The canonical Euclidean-normalizer example
    // (crystal-symmetry-primer Sec. 6.2 / ITA Sec. 3.5.3.2): the normalizer
    // produces equivalent descriptions in which Ag's Wyckoff position is
    // interchanged between 6c and 6d, while P stays 2a and O stays 8e.
    //
    // Asymmetric unit: P at 2a (0,0,0), Ag at 6d (1/4,0,1/2), O at 8e (x,x,x)
    // with x = 0.1486.
    let a = 6.0;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        0.0, a, 0.0;
        0.0, 0.0, a;
    ]);
    let operations = operations_from_number(218, Setting::default(), false).unwrap();
    let asymmetric_unit = [
        (0, Vector3::new(0.0, 0.0, 0.0)),          // P  (2a)
        (1, Vector3::new(0.25, 0.0, 0.5)),         // Ag (6d)
        (2, Vector3::new(0.1486, 0.1486, 0.1486)), // O  (8e)
    ];
    let mut positions = vec![];
    let mut numbers = vec![];
    for (number, rep) in asymmetric_unit {
        for site in expand_sites(&rep, &operations) {
            positions.push(site);
            numbers.push(number);
        }
    }
    let cell = Cell::new(lattice, positions, numbers);
    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_eq!(dataset.number, 218); // P-43n
    assert_eq!(dataset.std_cell.num_atoms(), 16); // 2 P + 6 Ag + 8 O

    let result = dataset.normalizer_wyckoff_positions(false, true).unwrap();
    let normalizer = dataset.euclidean_normalizer(false).unwrap();

    // Two distinct Wyckoff sequences (Ag = 6c or 6d), and the orbit-stabilizer
    // relation holds.
    assert_eq!(result.coset_representatives.len(), 2);
    assert_eq!(
        result.stabilizer.len() * result.coset_representatives.len(),
        normalizer.operations().len()
    );

    // In every equivalent description P stays 2a and O stays 8e; Ag is 6c or
    // 6d. Multiplicities are invariant throughout.
    let mut ag_letters = std::collections::BTreeSet::new();
    for (_, seq) in result.coset_representatives.iter() {
        for (i, w) in seq.iter().enumerate() {
            match dataset.std_cell.numbers[i] {
                0 => {
                    assert_eq!(w.letter, 'a');
                    assert_eq!(w.multiplicity, 2);
                }
                1 => {
                    assert!(w.letter == 'c' || w.letter == 'd', "Ag should be 6c or 6d");
                    assert_eq!(w.multiplicity, 6);
                    ag_letters.insert(w.letter);
                }
                2 => {
                    assert_eq!(w.letter, 'e');
                    assert_eq!(w.multiplicity, 8);
                }
                other => panic!("unexpected atomic number {}", other),
            }
        }
    }

    // The normalizer interchanges Ag's Wyckoff position 6c <-> 6d, so both
    // letters must appear across the equivalent descriptions.
    assert_eq!(ag_letters.into_iter().collect::<Vec<_>>(), vec!['c', 'd']);
}

#[test]
fn test_with_rutile() {
    let a = 4.603;
    let c = 2.969;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        0.0, a, 0.0;
        0.0, 0.0, c;
    ]);
    let x_4f = 0.3046;
    let positions = vec![
        Vector3::new(0.0, 0.0, 0.0),                // Ti(2a)
        Vector3::new(0.5, 0.5, 0.5),                // Ti(2a)
        Vector3::new(x_4f, x_4f, 0.0),              // O(4f)
        Vector3::new(-x_4f, -x_4f, 0.0),            // O(4f)
        Vector3::new(-x_4f + 0.5, x_4f + 0.5, 0.5), // O(4f)
        Vector3::new(x_4f + 0.5, -x_4f + 0.5, 0.5), // O(4f)
    ];
    let numbers = vec![0, 0, 1, 1, 1, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 136); // P4_2/mnm
    assert_eq!(dataset.hall_number, 419);
    assert_eq!(dataset.num_operations(), 16);
    assert_eq!(dataset.orbits, vec![0, 0, 2, 2, 2, 2]);
    assert_eq!(dataset.wyckoffs, vec!['a', 'a', 'f', 'f', 'f', 'f']);
    assert_eq!(dataset.pearson_symbol, "tP6");
}

#[test]
fn test_with_hcp() {
    // hcp, P6_3/mmc (No. 194)
    // https://next-gen.materialsproject.org/materials/mp-153
    let a = 3.17;
    let c = 5.14;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        -a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0;
        0.0, 0.0, c;
    ]);
    let positions = vec![
        // 2c
        Vector3::new(1.0 / 3.0, 2.0 / 3.0, 1.0 / 4.0),
        Vector3::new(2.0 / 3.0, 1.0 / 3.0, 3.0 / 4.0),
    ];
    let numbers = vec![0, 0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 194);
    assert_eq!(dataset.hall_number, 488);
    assert_eq!(dataset.num_operations(), 24);
    assert_eq!(dataset.orbits, vec![0, 0]);
    // 2c and 2d belong to the same Wyckoff set
    assert_eq!(dataset.wyckoffs[0], dataset.wyckoffs[1]);
    if dataset.wyckoffs[0] != 'c' && dataset.wyckoffs[0] != 'd' {
        panic!("Unexpected Wyckoff letter: {}", dataset.wyckoffs[0]);
    }
    assert_eq!(dataset.pearson_symbol, "hP2");
}

#[test]
fn test_with_wurtzite() {
    // P6_3mc (No. 186)
    // https://next-gen.materialsproject.org/materials/mp-560588
    let a = 3.81;
    let c = 6.24;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        -a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0;
        0.0, 0.0, c;
    ]);
    let z1_2b = 0.00014;
    let z2_2b = 0.37486;
    let positions = vec![
        // 2b
        Vector3::new(1.0 / 3.0, 2.0 / 3.0, z1_2b),
        Vector3::new(2.0 / 3.0, 1.0 / 3.0, z1_2b + 0.5),
        // 2b
        Vector3::new(1.0 / 3.0, 2.0 / 3.0, z2_2b),
        Vector3::new(2.0 / 3.0, 1.0 / 3.0, z2_2b + 0.5),
    ];
    let numbers = vec![0, 0, 1, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 186);
    assert_eq!(dataset.hall_number, 480);
    assert_eq!(dataset.num_operations(), 12);
    assert_eq!(dataset.orbits, vec![0, 0, 2, 2]);
    // 2a and 2b belong to the same Wyckoff set
    assert_eq!(dataset.wyckoffs[0], dataset.wyckoffs[1]);
    if dataset.wyckoffs[0] != 'a' && dataset.wyckoffs[0] != 'b' {
        panic!("Unexpected Wyckoff letter: {}", dataset.wyckoffs[0]);
    }
    assert_eq!(dataset.pearson_symbol, "hP4");
}

#[test]
fn test_with_corundum() {
    // Corundum structure, R-3c (No. 167)
    // https://materialsproject.org/materials/mp-1143
    let a = 4.80502783;
    let c = 13.11625361;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        -a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0;
        0.0, 0.0, c;
    ]);
    let positions = vec![
        // Al (12c)
        Vector3::new(0.33333333, 0.66666667, 0.81457067),
        Vector3::new(0.66666667, 0.33333333, 0.68542933),
        Vector3::new(0.00000000, 0.00000000, 0.64790400),
        Vector3::new(0.33333333, 0.66666667, 0.51876267),
        Vector3::new(0.00000000, 0.00000000, 0.14790400),
        Vector3::new(0.33333333, 0.66666667, 0.01876267),
        Vector3::new(0.66666667, 0.33333333, 0.98123733),
        Vector3::new(0.00000000, 0.00000000, 0.85209600),
        Vector3::new(0.66666667, 0.33333333, 0.48123733),
        Vector3::new(0.00000000, 0.00000000, 0.35209600),
        Vector3::new(0.33333333, 0.66666667, 0.31457067),
        Vector3::new(0.66666667, 0.33333333, 0.18542933),
        // O (18e)
        Vector3::new(0.36052117, 0.33333333, 0.58333333),
        Vector3::new(0.69385450, 0.69385450, 0.75000000),
        Vector3::new(0.97281217, 0.63947883, 0.58333333),
        Vector3::new(0.66666667, 0.02718783, 0.58333333),
        Vector3::new(0.00000000, 0.30614550, 0.75000000),
        Vector3::new(0.30614550, 0.00000000, 0.75000000),
        Vector3::new(0.02718783, 0.66666667, 0.91666667),
        Vector3::new(0.36052117, 0.02718783, 0.08333333),
        Vector3::new(0.63947883, 0.97281217, 0.91666667),
        Vector3::new(0.33333333, 0.36052117, 0.91666667),
        Vector3::new(0.66666667, 0.63947883, 0.08333333),
        Vector3::new(0.97281217, 0.33333333, 0.08333333),
        Vector3::new(0.69385450, 0.00000000, 0.25000000),
        Vector3::new(0.02718783, 0.36052117, 0.41666667),
        Vector3::new(0.30614550, 0.30614550, 0.25000000),
        Vector3::new(0.00000000, 0.69385450, 0.25000000),
        Vector3::new(0.33333333, 0.97281217, 0.41666667),
        Vector3::new(0.63947883, 0.66666667, 0.41666667),
    ];
    let numbers = vec![
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    ];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 167);
    assert_eq!(dataset.hall_number, 460); // Hexagonal setting
    assert_eq!(dataset.num_operations(), 36);
    assert_eq!(
        dataset.orbits,
        vec![
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12,
            12, 12, 12, 12, 12,
        ]
    );
    assert_eq!(
        dataset.wyckoffs,
        vec![
            'c', 'c', 'c', 'c', 'c', 'c', 'c', 'c', 'c', 'c', 'c', 'c', 'e', 'e', 'e', 'e', 'e',
            'e', 'e', 'e', 'e', 'e', 'e', 'e', 'e', 'e', 'e', 'e', 'e', 'e',
        ]
    );
    assert_eq!(dataset.pearson_symbol, "hR30");
}

#[test]
#[allow(non_snake_case)]
fn test_with_hexagonal_Sc() {
    // P6_122 (No. 178)
    // https://legacy.materialsproject.org/materials/mp-601273/
    let a = 3.234;
    let c = 16.386;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        -a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0;
        0.0, 0.0, c;
    ]);
    let x_6a = 0.4702;
    let positions = vec![
        // 6a
        Vector3::new(x_6a, 0.0, 0.0),
        Vector3::new(0.0, x_6a, 1.0 / 3.0),
        Vector3::new(-x_6a, -x_6a, 2.0 / 3.0),
        Vector3::new(-x_6a, 0.0, 0.5),
        Vector3::new(0.0, -x_6a, 5.0 / 6.0),
        Vector3::new(x_6a, x_6a, 1.0 / 6.0),
    ];
    let numbers = vec![0, 0, 0, 0, 0, 0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 178);
    assert_eq!(dataset.hall_number, 472);
    assert_eq!(dataset.num_operations(), 12);
    assert_eq!(dataset.orbits, vec![0, 0, 0, 0, 0, 0]);
    assert_eq!(dataset.wyckoffs, vec!['a', 'a', 'a', 'a', 'a', 'a']);
    assert_eq!(dataset.pearson_symbol, "hP6");
}

#[test]
#[allow(non_snake_case)]
fn test_with_trigonal_Sc() {
    // https://next-gen.materialsproject.org/materials/mp-1055932
    let lattice = Lattice::new(matrix![
        -0.882444, 0.564392, -3.041088;
        -1.66822, -2.81974, -0.089223;
        -1.521212, 2.804144, -0.808507;
    ]);
    let positions = vec![Vector3::new(0.999917, 3.2999999999999996e-05, 1.7e-05)];
    let numbers = vec![0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-1; // This structure is distorted

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 166);
    assert_eq!(dataset.hall_number, 458);
    assert_eq!(dataset.num_operations(), 12); // Rhombohedral setting
    assert_eq!(dataset.orbits, vec![0]);
    if dataset.wyckoffs[0] != 'a' && dataset.wyckoffs[0] != 'b' {
        panic!("Unexpected Wyckoff letter: {}", dataset.wyckoffs[0]);
    }
    assert_eq!(dataset.pearson_symbol, "hR3");
}

#[test]
#[allow(non_snake_case)]
fn test_with_clathrate_Si() {
    // https://next-gen.materialsproject.org/materials/mp-1201492/
    // Pa-3
    let path = Path::new("tests/assets/mp-1201492.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-4;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 205);
    assert_eq!(dataset.hall_number, 501);
    assert_eq!(dataset.num_operations(), 24);
}

#[test]
fn test_with_mp_1197586() {
    // https://next-gen.materialsproject.org/materials/mp-1197586
    let path = Path::new("tests/assets/mp-1197586.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-3; // 1e-4 gives C2/m

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 194); // P6_3/mmc
    assert_eq!(dataset.hall_number, 488);
    assert_eq!(dataset.num_operations(), 24);
}

#[test]
fn test_with_mp_1185639() {
    // https://next-gen.materialsproject.org/materials/mp-1185639
    let path = Path::new("tests/assets/mp-1185639.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-2;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 187); // P-6m2
    assert_eq!(dataset.hall_number, 481);
    assert_eq!(dataset.num_operations(), 12);
}

#[test]
fn test_with_mp_1221598() {
    // https://next-gen.materialsproject.org/materials/mp-1221598
    let path = Path::new("tests/assets/mp-1221598.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-1;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 225); // Fm-3m
}

#[test]
fn test_with_mp_569901() {
    let path = Path::new("tests/assets/mp-569901.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-1;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);

    assert_eq!(dataset.number, 118); // P-4n2
}

#[test]
fn test_with_mp_30665() {
    let path = Path::new("tests/assets/mp-30665.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-1;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);
}

#[test]
fn test_monotonic_symmetry_recovery() {
    let path = Path::new("tests/assets/mp-1277787.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 5e-2;
    let dataset1 = MoyoDataset::with_default(&cell, symprec).unwrap();

    let symprec = 1e-1;
    let dataset2 = MoyoDataset::with_default(&cell, symprec).unwrap();

    assert!(dataset1.number <= dataset2.number);
}

#[test]
fn test_with_mp_550745() {
    let path = Path::new("tests/assets/mp-550745.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-2;
    let angle_tolerance = AngleTolerance::Radian(0.1);
    let setting = Setting::default();

    let dataset = assert_dataset(&cell, symprec, angle_tolerance, setting);
    assert_dataset(&dataset.std_cell, symprec, angle_tolerance, setting);
    assert_dataset(&dataset.prim_std_cell, symprec, angle_tolerance, setting);
}

#[test]
fn test_niggli_reduction_corner_cases() {
    // https://github.com/spglib/moyo/issues/35
    let symprec = 1e-5;

    for path in vec![
        Path::new("tests/assets/wbm-1-42389.json"),
        Path::new("tests/assets/wbm-1-42433.json"),
    ] {
        let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

        let dataset = assert_dataset_with_default(&cell, symprec);
        assert_dataset_with_default(&dataset.std_cell, symprec);
        assert_dataset_with_default(&dataset.prim_std_cell, symprec);
    }
}

#[rstest::rstest]
#[case::monoclinic("AB_mC8_15_e_a.json")]
#[case::triclinic("issue206.json")]
#[test_log::test]
fn test_standardization_coordinate_correspondence(#[case] filename: &str) {
    let path = Path::new("tests/assets").join(filename);
    let mut cell: Cell = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
    // Exercise origin-shift composition as well as the basis selection.
    for position in &mut cell.positions {
        *position += vector![0.13, 0.17, 0.19];
    }

    let unrotated = MoyoDataset::new(
        &cell,
        1e-4,
        AngleTolerance::default(),
        Setting::default(),
        false,
    )
    .unwrap();
    let rotated = MoyoDataset::with_default(&cell, 1e-4).unwrap();
    assert!(unrotated.prim_std_origin_shift.norm() > 1e-3);
    assert_relative_eq!(unrotated.std_rotation_matrix, Matrix3::identity());
    assert_relative_eq!(rotated.std_linear, unrotated.std_linear);
    assert_relative_eq!(rotated.std_origin_shift, unrotated.std_origin_shift);
    assert_relative_eq!(rotated.prim_std_linear, unrotated.prim_std_linear);
    assert_relative_eq!(
        rotated.prim_std_origin_shift,
        unrotated.prim_std_origin_shift
    );
    assert_eq!(rotated.mapping_std_prim, unrotated.mapping_std_prim);
    assert_eq!(rotated.wyckoffs, unrotated.wyckoffs);

    for dataset in [&unrotated, &rotated] {
        assert_relative_eq!(
            dataset.std_cell.lattice.basis,
            dataset.std_rotation_matrix * cell.lattice.basis * dataset.std_linear,
            epsilon = 1e-8
        );
        assert_relative_eq!(
            dataset.prim_std_cell.lattice.basis,
            dataset.std_rotation_matrix * cell.lattice.basis * dataset.prim_std_linear,
            epsilon = 1e-8
        );
        let prim_inverse = dataset.prim_std_linear.try_inverse().unwrap();
        let conv_inverse = dataset.std_linear.try_inverse().unwrap();
        for (i, position) in cell.positions.iter().enumerate() {
            let j = dataset.mapping_std_prim[i];
            assert_eq!(cell.numbers[i], dataset.prim_std_cell.numbers[j]);
            let mut diff = prim_inverse * (position - dataset.prim_std_origin_shift)
                - dataset.prim_std_cell.positions[j];
            diff -= diff.map(|x| x.round());
            assert_relative_eq!(diff, Vector3::zeros(), epsilon = 1e-7);

            let conv_position = conv_inverse * (position - dataset.std_origin_shift);
            assert!(
                dataset
                    .std_cell
                    .positions
                    .iter()
                    .zip(&dataset.std_cell.numbers)
                    .any(|(candidate, number)| {
                        let mut diff = conv_position - candidate;
                        diff -= diff.map(|x| x.round());
                        *number == cell.numbers[i] && diff.abs().max() < 1e-7
                    })
            );
        }
    }
}

#[test]
fn test_primitive_symmetry_search_corner_case() {
    // https://github.com/spglib/moyo/issues/38
    let path = Path::new("tests/assets/wbm-1-29497.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-2;

    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_dataset_with_default(&dataset.prim_std_cell, symprec);
}

#[test]
fn test_with_high_symprec_and_angle_tolerance() {
    let lattice = Lattice::new(Matrix3::identity());
    let positions = vec![
        vector![0.0, 0.0, 0.0],
        vector![0.0, 0.5, 0.5],
        vector![0.5, 0.0, 0.5],
        vector![0.5, 0.5, 0.0],
    ];
    let numbers = vec![0, 0, 0, 0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 0.1;
    let angle_tolerance = AngleTolerance::Radian(1.0);

    let _ = MoyoDataset::new(&cell, symprec, angle_tolerance, Setting::default(), true).unwrap();
}

#[test]
fn test_retry_after_nonclosed_bravais_candidates() {
    // The direct and reciprocal lattices from #519 both admit a shear at 5 degrees.
    let lattice = Lattice::from_basis([
        [4.34026484, 0.0, 0.30398041],
        [2.15948739, 3.7649053, 0.30398012],
        [0.0, 0.0, 31.13740311],
    ]);
    let reciprocal = Lattice {
        basis: lattice.basis.try_inverse().unwrap().transpose(),
    };
    let angle_tolerance = 5.0_f64.to_radians();

    for (lattice, symprec) in [(lattice, 1e-5), (reciprocal, 0.01)] {
        let cell = Cell::new(lattice, vec![Vector3::zeros()], vec![1]);
        let dataset = MoyoDataset::new(
            &cell,
            symprec,
            AngleTolerance::Radian(angle_tolerance),
            Setting::default(),
            true,
        )
        .unwrap();
        assert_eq!(dataset.number, 166);
        assert_eq!(dataset.operations.len(), 12);
        assert!(
            matches!(dataset.angle_tolerance, AngleTolerance::Radian(angle) if angle < angle_tolerance)
        );
    }
}

#[test]
fn test_wyckoff_position_assignment() {
    let symprec = 1e-4;

    {
        // https://github.com/CompRhys/aviary/pull/96#issuecomment-2628703353
        // The input C2/c cell is strongly skewed: a = 7.65, b = 13.18, c = 11.74 A,
        // beta = 38.9 deg.
        //
        // Behavior before the affine-normalizer admissibility test: the correction
        // search could only flip signs of the in-plane axes (c' = c - a changes the
        // c-glide into an n-glide unless the origin is shifted), so the standardized
        // cell kept |c| = 11.74 A with beta = 141.1 deg and assigned the Fe sites to
        // 4a, giving the Wyckoff sequence `eeeeaaaa` of the AFLOW label of this asset.
        //
        // Behavior after admitting affine-normalizer corrections (bounded [-1, 1]
        // candidates): c' = c - a with the origin shift (1/4, 1/4, 0) is admitted, so
        // c is reduced to 7.52 A and the Fe sites land on the equivalent 4d, but the a
        // axis stays unreduced (a = 18.18 A, beta = 155.6 deg) because a' = a - 2c'
        // is outside the candidate search.
        //
        // Behavior now: the Delaunay-triple candidates reduce the a-c plane, giving
        // spglib 2.7.0's standardized cell (a = 7.65, b = 13.18, c = 7.52 A,
        // beta = 101.4 deg) with the same Wyckoff sequence `eeeedddd`.
        let path = Path::new("tests/assets/AB_mC8_15_e_a.json");
        let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();
        let dataset = MoyoDataset::with_default(&cell, symprec).unwrap();
        assert_eq!(dataset.number, 15); // C2/c
        let (a, b, c) = std_cell_lengths(&dataset);
        assert_relative_eq!(a, 7.6539, epsilon = 1e-4);
        assert_relative_eq!(b, 13.1793, epsilon = 1e-4);
        assert_relative_eq!(c, 7.5231, epsilon = 1e-4);
        let basis = dataset.std_cell.lattice.basis;
        let beta = (basis.column(0).dot(&basis.column(2)) / (a * c))
            .acos()
            .to_degrees();
        assert_relative_eq!(beta, 101.36, epsilon = 1e-2);
        assert_eq!(
            dataset.wyckoffs,
            vec!['e', 'e', 'e', 'e', 'd', 'd', 'd', 'd']
        );

        // The shear c' = c - a is an affine but not a Euclidean normalizer element
        // for this metric, so 4a is not reachable from the chosen cell by an
        // isometry: the Euclidean normalizer of C2/c (P 1 2/m 1 with halved axes)
        // only exchanges 4d with 4c, via the origin shift (0, 0, 1/2).
        let result = dataset.normalizer_wyckoff_positions(false, false).unwrap();
        let sequences: std::collections::BTreeSet<String> = result
            .coset_representatives
            .iter()
            .map(|(_, seq)| seq.iter().map(|w| w.letter).collect())
            .collect();
        assert_eq!(
            sequences,
            ["eeeecccc".to_string(), "eeeedddd".to_string()]
                .into_iter()
                .collect()
        );
    }

    {
        // https://github.com/spglib/moyo/issues/54
        let path = Path::new("tests/assets/wyckoff_edge_case.json");
        let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

        let dataset = MoyoDataset::with_default(&cell, symprec).unwrap();
        assert_eq!(
            dataset.wyckoffs,
            vec!['e', 'e', 'e', 'e', 'a', 'a', 'a', 'a']
        );
    }
}

#[test]
fn test_handedness() {
    // A P 3_1 fractional orbit in a left-handed basis is physically P 3_2 (145).
    let a = 1.0;
    let c = 2.0;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        -a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0;
        0.0, 0.0, -c;  // left-handed
    ]);
    let x1_3a = 0.1;
    let y1_3a = 0.2;
    let z1_3a = 0.3;
    let x2_3a = 0.4;
    let y2_3a = 0.5;
    let z2_3a = 0.6;
    let positions = vec![
        vector![x1_3a, y1_3a, z1_3a],
        vector![-y1_3a, x1_3a - y1_3a, z1_3a + 1.0 / 3.0],
        vector![-x1_3a + y1_3a, -x1_3a, z1_3a + 2.0 / 3.0],
        vector![x2_3a, y2_3a, z2_3a],
        vector![-y2_3a, x2_3a - y2_3a, z2_3a + 1.0 / 3.0],
        vector![-x2_3a + y2_3a, -x2_3a, z2_3a + 2.0 / 3.0],
    ];
    let numbers = vec![0, 0, 0, 1, 1, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_eq!(dataset.number, 145);

    let rebase = UnimodularTransformation::from_linear(matrix![1, 0, 0; 0, 1, 0; 0, 0, -1]);
    let right_handed_cell = rebase.transform_cell(&cell);
    for (original, rebased) in cell.positions.iter().zip(&right_handed_cell.positions) {
        assert_relative_eq!(
            cell.lattice.cartesian_coords(original),
            right_handed_cell.lattice.cartesian_coords(rebased),
            epsilon = 1e-12
        );
    }
    let right_handed_dataset = assert_dataset_with_default(&right_handed_cell, symprec);
    assert_eq!(right_handed_dataset.number, dataset.number);
}

#[test]
fn test_issue206_triclinic_symmetrization() {
    // https://github.com/spglib/moyo/issues/206
    let path = Path::new("tests/assets/issue206.json");
    let cell: Cell = serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();

    let symprec = 1e-8;
    assert_dataset_with_default(&cell, symprec);
}

#[test]
fn test_with_nickeline() {
    // P6_3/mmc (No. 194)
    // https://aflowlib.org/prototype-encyclopedia/AB_hP4_194_c_a-001/
    let a = 3.61;
    let c = 5.04;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        -a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0;
        0.0, 0.0, c;
    ]);
    let positions = vec![
        // 2a
        Vector3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 0.5),
        // 2c
        Vector3::new(1.0 / 3.0, 2.0 / 3.0, 1.0 / 4.0),
        Vector3::new(2.0 / 3.0, 1.0 / 3.0, 3.0 / 4.0),
    ];
    let numbers = vec![0, 0, 1, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;

    // Check idempotency
    let dataset = MoyoDataset::new(
        &cell,
        symprec,
        AngleTolerance::default(),
        Setting::default(),
        false,
    )
    .unwrap();

    assert_eq!(dataset.number, 194);
    assert_eq!(dataset.orbits, vec![0, 0, 2, 2]);
    assert_eq!(dataset.pearson_symbol, "hP4");
    assert_relative_eq!(
        dataset.prim_std_cell.lattice.basis,
        cell.lattice.basis,
        epsilon = 1e-8
    );
    assert_eq!(dataset.wyckoffs, vec!['a', 'a', 'c', 'c']);
    assert_relative_eq!(dataset.prim_std_linear, Matrix3::identity(), epsilon = 1e-8);
    assert_relative_eq!(
        dataset.prim_std_origin_shift,
        Vector3::zeros(),
        epsilon = 1e-8
    );
}

#[test]
fn test_monoclinic_non_acute_angle() {
    // Primitive monoclinic lattice (unique axis b) whose `a`-`c` basis vectors
    // subtend an acute angle (beta ~ 72 deg). A single atom at the origin gives
    // space group P2/m (#10). The supplement transformation that flips beta to
    // its obtuse partner preserves both the 2/m generators and the (trivial)
    // primitive centering, so standardization must follow the ITA convention
    // and return a non-acute monoclinic angle. Before the tie-break fix this
    // input standardized to an acute beta (cos beta ~ 0.31).
    let lattice = Lattice::new(matrix![
        4.0, 0.0, 0.0;
        0.0, 5.0, 0.0;
        1.0, 0.0, 3.1;
    ]);
    let positions = vec![Vector3::new(0.0, 0.0, 0.0)];
    let numbers = vec![0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_eq!(dataset.number, 10); // P2/m

    // Every angle of the standardized conventional cell must be non-acute.
    let basis = dataset.std_cell.lattice.basis;
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let vi = basis.column(i);
        let vj = basis.column(j);
        let cos_angle = vi.dot(&vj) / (vi.norm() * vj.norm());
        assert!(
            cos_angle < 1e-6,
            "acute angle between basis vectors {i} and {j}: cos = {cos_angle}"
        );
    }

    // P2/m admits the a <-> c swap, and both assignments of the reduced in-plane pair
    // (|a| = 4.0, |c| = sqrt(1 + 3.1^2) ~ 3.2573) tie on skewness and on the signed
    // cosine, so the lexicographic (a, b, c) tie-break must put the shorter one on a.
    let (a, b, c) = std_cell_lengths(&dataset);
    assert!(a <= c + 1e-6, "a={a} should be <= c={c}");
    assert_relative_eq!(a, (1.0_f64 + 3.1_f64 * 3.1_f64).sqrt(), epsilon = 1e-6);
    assert_relative_eq!(b, 5.0, epsilon = 1e-6);
    assert_relative_eq!(c, 4.0, epsilon = 1e-6);
}

#[test]
fn test_monoclinic_c_centered_reduced_cell() {
    // CrS in C2/c (#15), given in its reduced conventional cell (beta = 101.6 deg).
    // Source: seekpath's test suite,
    // https://github.com/giovannipizzi/seekpath/blob/develop/seekpath/hpkot/band_path_data/mC2/POSCAR_inversion
    // (Cr1 S1). Standardization used to return
    // the equivalent but far longer cell a' = 2c - a (a = 13.5 A, beta = 164 deg)
    // because the correction search was bounded to matrix entries in [-1, 1] and the
    // C-centering forbids a' = a + c. The reduced a-c basis must be recovered, with
    // beta non-acute and the primitive cell derived from the conventional one.
    let lattice = Lattice::new(matrix![
        3.826, 0.0, 0.0;
        0.0, 5.913, 0.0;
        -1.2243633483, 0.0, 5.9646339479;
    ]);
    let positions = vec![
        Vector3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 0.5),
        Vector3::new(0.5, 0.5, 0.0),
        Vector3::new(0.5, 0.5, 0.5),
        Vector3::new(0.0, 0.32, 0.25),
        Vector3::new(0.0, 0.68, 0.75),
        Vector3::new(0.5, 0.82, 0.25),
        Vector3::new(0.5, 0.18, 0.75),
    ];
    let numbers = vec![0, 0, 0, 0, 1, 1, 1, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_eq!(dataset.number, 15); // C2/c

    let (a, b, c) = std_cell_lengths(&dataset);
    assert_relative_eq!(a, 3.826, epsilon = 1e-6);
    assert_relative_eq!(b, 5.913, epsilon = 1e-6);
    assert_relative_eq!(c, 6.0890, epsilon = 1e-4);
    let basis = dataset.std_cell.lattice.basis;
    let cos_beta = basis.column(0).dot(&basis.column(2)) / (a * c);
    assert_relative_eq!(cos_beta.acos().to_degrees(), 101.6, epsilon = 1e-3);

    // The primitive standardized cell is the reduced one, too (not a' = 2c - a).
    let prim_basis = dataset.prim_std_cell.lattice.basis;
    for i in 0..3 {
        assert!(prim_basis.column(i).norm() < 6.1);
    }
}

#[test]
fn test_orthorhombic_axis_order_imma() {
    // BaZn2 in Imma (#74), given with a > b. Source: seekpath's test suite,
    // https://github.com/giovannipizzi/seekpath/blob/develop/seekpath/hpkot/band_path_data/oI3/POSCAR_inversion
    // (oI3Y, BPOSCAR-0030435). Swapping a and b maps Imma onto itself only together
    // with an origin shift by (1/4, 1/4, 1/4), so the swap is admissible and a <= b
    // must be imposed.
    let lattice = Lattice::new(matrix![
        8.1511447228, 0.0, 0.0;
        0.0, 5.0461430197, 0.0;
        0.0, 0.0, 7.8659149208;
    ]);
    let positions = vec![
        Vector3::new(0.672436615, 0.75, 0.410128745),
        Vector3::new(0.827563385, 0.75, 0.089871255),
        Vector3::new(0.672436615, 0.25, 0.589871255),
        Vector3::new(0.827563385, 0.25, 0.910128745),
        Vector3::new(0.172436615, 0.25, 0.910128745),
        Vector3::new(0.327563385, 0.25, 0.589871255),
        Vector3::new(0.172436615, 0.75, 0.089871255),
        Vector3::new(0.327563385, 0.75, 0.410128745),
        Vector3::new(0.5, 0.75, 0.8073779),
        Vector3::new(0.0, 0.75, 0.6926221),
        Vector3::new(0.0, 0.25, 0.3073779),
        Vector3::new(0.5, 0.25, 0.1926221),
    ];
    let numbers = vec![0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_eq!(dataset.number, 74); // Imma

    let (a, b, c) = std_cell_lengths(&dataset);
    assert_relative_eq!(a, 5.0461430197, epsilon = 1e-6);
    assert_relative_eq!(b, 8.1511447228, epsilon = 1e-6);
    assert_relative_eq!(c, 7.8659149208, epsilon = 1e-6);
}

#[test]
fn test_orthorhombic_axis_order_f_centered() {
    // CuO in Fmmm (#69), given with the axes unsorted. Source: seekpath's test suite,
    // https://github.com/giovannipizzi/seekpath/blob/develop/seekpath/hpkot/band_path_data/oF1/POSCAR_inversion
    // (oF1Y, BPOSCAR-0614565), with the axes permuted. All six axis permutations keep
    // Fmmm, but a permutation maps the three F-centering translations onto each other
    // rather than fixing each one, so the centering check must compare them as a set.
    // Lengths must be fully sorted.
    let lattice = Lattice::new(matrix![
        11.4917672795, 0.0, 0.0;
        0.0, 2.7462061223, 0.0;
        0.0, 0.0, 7.26235854;
    ]);
    let positions = vec![
        Vector3::new(0.5, 0.5, 0.5),
        Vector3::new(0.0, 0.5, 0.0),
        Vector3::new(0.0, 0.0, 0.5),
        Vector3::new(0.5, 0.0, 0.0),
        Vector3::new(0.60212009, 0.0, 0.5),
        Vector3::new(0.89787991, 0.5, 0.5),
        Vector3::new(0.10212009, 0.0, 0.0),
        Vector3::new(0.39787991, 0.5, 0.0),
        Vector3::new(0.10212009, 0.5, 0.5),
        Vector3::new(0.39787991, 0.0, 0.5),
        Vector3::new(0.60212009, 0.5, 0.0),
        Vector3::new(0.89787991, 0.0, 0.0),
    ];
    let numbers = vec![0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_eq!(dataset.number, 69); // Fmmm

    let (a, b, c) = std_cell_lengths(&dataset);
    assert_relative_eq!(a, 2.7462061223, epsilon = 1e-6);
    assert_relative_eq!(b, 7.26235854, epsilon = 1e-6);
    assert_relative_eq!(c, 11.4917672795, epsilon = 1e-6);
}

/// Lengths of the standardized conventional basis vectors `(a, b, c)`.
fn std_cell_lengths(dataset: &MoyoDataset) -> (f64, f64, f64) {
    let basis = dataset.std_cell.lattice.basis;
    (
        basis.column(0).norm(),
        basis.column(1).norm(),
        basis.column(2).norm(),
    )
}

#[test]
fn test_orthorhombic_axis_order_pmmm() {
    // A single atom at the origin in an orthorhombic lattice gives Pmmm (#47),
    // whose point group mmm permits all six axis permutations. Standardization
    // must therefore sort the basis-vector lengths fully into a <= b <= c.
    let lattice = Lattice::new(matrix![
        5.0, 0.0, 0.0;
        0.0, 4.0, 0.0;
        0.0, 0.0, 3.0;
    ]);
    let positions = vec![Vector3::new(0.0, 0.0, 0.0)];
    let numbers = vec![0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_eq!(dataset.number, 47); // Pmmm

    let (a, b, c) = std_cell_lengths(&dataset);
    assert!(a <= b + 1e-6 && b <= c + 1e-6, "a={a}, b={b}, c={c}");
    assert_relative_eq!(a, 3.0, epsilon = 1e-6);
    assert_relative_eq!(b, 4.0, epsilon = 1e-6);
    assert_relative_eq!(c, 5.0, epsilon = 1e-6);
}

#[test]
fn test_orthorhombic_axis_order_pmm2() {
    // Two different atoms along the third lattice vector keep the two-fold axis
    // and both mirrors but break inversion (a single atom would be
    // centrosymmetric), giving Pmm2 (#25). Only the a<->b swap preserves the
    // operation set, so the two-fold axis length (5.0) must stay on c while
    // a <= b is imposed -- the longest axis (7.0) is *not* sorted to c.
    let lattice = Lattice::new(matrix![
        7.0, 0.0, 0.0;
        0.0, 3.0, 0.0;
        0.0, 0.0, 5.0;
    ]);
    let positions = vec![Vector3::new(0.0, 0.0, 0.1), Vector3::new(0.0, 0.0, 0.4)];
    let numbers = vec![0, 1];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_eq!(dataset.number, 25); // Pmm2

    let (a, b, c) = std_cell_lengths(&dataset);
    assert!(a <= b + 1e-6, "a={a} should be <= b={b}");
    // The two-fold axis (length 5.0) is preserved on c, even though b > c.
    assert_relative_eq!(c, 5.0, epsilon = 1e-6);
    assert_relative_eq!(a, 3.0, epsilon = 1e-6);
    assert_relative_eq!(b, 7.0, epsilon = 1e-6);
}

#[test]
fn test_orthorhombic_axis_order_c_centered() {
    // Two equal atoms at (0,0,0) and (1/2,1/2,0) make a C-centered orthorhombic
    // cell with point group mmm: Cmmm (#65). The side-face centering ties a and b
    // together, so only the a<->b swap is allowed (the seekpath side-face
    // exception): a <= b is imposed but c is left untouched.
    let lattice = Lattice::new(matrix![
        7.0, 0.0, 0.0;
        0.0, 3.0, 0.0;
        0.0, 0.0, 5.0;
    ]);
    let positions = vec![Vector3::new(0.0, 0.0, 0.0), Vector3::new(0.5, 0.5, 0.0)];
    let numbers = vec![0, 0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_eq!(dataset.number, 65); // Cmmm

    let (a, b, c) = std_cell_lengths(&dataset);
    assert!(a <= b + 1e-6, "a={a} should be <= b={b}");
    // c is not moved by the side-face centering exception.
    assert_relative_eq!(c, 5.0, epsilon = 1e-6);
}

#[test]
fn test_orthorhombic_axis_order_pnma() {
    // Pnma (#62) is non-symmorphic; the maintainer flagged groups like this as
    // tricky. Here we only check that standardization keeps the space group and
    // operation set intact (an illegal axis swap would change `number`), and that
    // re-standardizing the result is self-consistent.
    let a = 7.0;
    let b = 5.0;
    let c = 9.0;
    let lattice = Lattice::new(matrix![
        a, 0.0, 0.0;
        0.0, b, 0.0;
        0.0, 0.0, c;
    ]);
    // General 4c site (.m. site symmetry) of Pnma in the standard setting.
    let (x, z) = (0.18, 0.04);
    let positions = vec![
        Vector3::new(x, 0.25, z),
        Vector3::new(-x + 0.5, 0.75, z + 0.5),
        Vector3::new(-x, 0.75, -z),
        Vector3::new(x + 0.5, 0.25, -z + 0.5),
    ];
    let numbers = vec![0, 0, 0, 0];
    let cell = Cell::new(lattice, positions, numbers);

    let symprec = 1e-4;
    let dataset = assert_dataset_with_default(&cell, symprec);
    assert_dataset_with_default(&dataset.std_cell, symprec);
    assert_eq!(dataset.number, 62); // Pnma
    assert_eq!(dataset.num_operations(), 8);
}

#[test]
fn test_with_rocksalt_supercell() {
    // Rocksalt 3x3x3 supercell, Fm-3m (No. 225). Each pure translation becomes an
    // extra column of the matrix `transformation_matrix_from_translations` hands to
    // `HNF::new`, so a perfect supercell is the worst case for the primitive-cell
    // reduction. 3x3x3 rather than 2x2x2 puts the coordinates on sixths, making the
    // supercell periodicity coprime to the fcc centering instead of refining it.
    // The wide `HNF` itself is covered by `math::hnf::tests::test_hnf_wide`.
    let n = 3;
    let base_positions = [
        vector![0.0, 0.0, 0.0],
        vector![0.0, 0.5, 0.5],
        vector![0.5, 0.0, 0.5],
        vector![0.5, 0.5, 0.0],
        vector![0.5, 0.5, 0.5],
        vector![0.5, 0.0, 0.0],
        vector![0.0, 0.5, 0.0],
        vector![0.0, 0.0, 0.5],
    ];
    let base_numbers = [0, 0, 0, 0, 1, 1, 1, 1];

    let lattice = Lattice::new(Matrix3::identity() * (5.0 * n as f64));
    let mut positions = vec![];
    let mut numbers = vec![];
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let shift = vector![i as f64, j as f64, k as f64];
                for (position, number) in base_positions.iter().zip(base_numbers.iter()) {
                    positions.push((position + shift) / n as f64);
                    numbers.push(*number);
                }
            }
        }
    }
    let cell = Cell::new(lattice, positions, numbers);
    assert_eq!(cell.num_atoms(), 8 * n * n * n);

    let symprec = 1e-5;
    let dataset = assert_dataset_with_default(&cell, symprec);

    assert_eq!(dataset.number, 225); // Fm-3m
    // 48 point-group operations x 4 fcc centerings x n^3 supercell translations
    assert_eq!(dataset.num_operations(), 48 * 4 * n * n * n);
    // Reduced back to the 2-atom rocksalt primitive cell
    assert_eq!(dataset.prim_std_cell.num_atoms(), 2);
    assert_eq!(dataset.std_cell.num_atoms(), 8);
    assert_eq!(dataset.pearson_symbol, "cF8");
    // Every Na is one orbit, every Cl the other
    assert_eq!(
        dataset
            .orbits
            .iter()
            .collect::<std::collections::HashSet<_>>()
            .len(),
        2
    );
}

/// Every Hall setting is accepted for a crystal in that setting (issue #530)
#[test]
fn test_hall_number_setting_with_every_hall_number() {
    let generic_metric = matrix![
        16.0, 2.8, 0.8;
        2.8, 25.49, 2.0;
        0.8, 2.0, 36.2;
    ];
    for hall_number in 1..=530 {
        let hall_symbol = HallSymbol::from_hall_number(hall_number).unwrap();
        let operations = hall_symbol.traverse();
        let lattice_points = hall_symbol.centering.lattice_points();

        // Average a generic metric tensor over the point group to get a compatible lattice
        let metric = operations
            .iter()
            .map(|operation| operation.rotation.map(f64::from))
            .fold(Matrix3::zeros(), |sum, rotation| {
                sum + rotation.transpose() * generic_metric * rotation
            })
            / operations.len() as f64;
        let lattice = Lattice::new(Cholesky::new(metric).unwrap().l());

        let mut positions = vec![];
        let mut numbers = vec![];
        for (number, seed) in [
            (1, vector![0.137, 0.239, 0.371]),
            (2, vector![0.291, 0.113, 0.083]),
        ] {
            for operation in operations.iter() {
                for lattice_point in lattice_points.iter() {
                    positions.push(
                        operation.rotation.map(f64::from) * seed
                            + operation.translation
                            + lattice_point,
                    );
                    numbers.push(number);
                }
            }
        }
        let cell = Cell::new(lattice, positions, numbers);

        let dataset = assert_dataset(
            &cell,
            1e-4,
            AngleTolerance::default(),
            Setting::HallNumber(hall_number),
        );
        assert_eq!(dataset.hall_number, hall_number);
        assert_eq!(
            dataset.operations.len(),
            operations.len() * lattice_points.len()
        );
    }
}

/// A Hall number outside the database is reported as unknown, while a Hall number of
/// another space group stays an identification failure
#[rstest::rstest]
#[case::zero(0, MoyoError::UnknownHallNumberError)]
#[case::above_database(531, MoyoError::UnknownHallNumberError)]
#[case::negative(-1, MoyoError::UnknownHallNumberError)]
#[case::i32_min(i32::MIN, MoyoError::UnknownHallNumberError)]
#[case::i32_max(i32::MAX, MoyoError::UnknownHallNumberError)]
#[case::another_space_group(1, MoyoError::SpaceGroupTypeIdentificationError)]
#[test_log::test]
fn test_hall_number_setting_with_rejected_hall_number(
    #[case] hall_number: HallNumber,
    #[case] expected: MoyoError,
) {
    // fcc, Fm-3m (No. 225)
    let lattice = Lattice::new(Matrix3::identity());
    let positions = vec![
        vector![0.0, 0.0, 0.0],
        vector![0.0, 0.5, 0.5],
        vector![0.5, 0.0, 0.5],
        vector![0.5, 0.5, 0.0],
    ];
    let numbers = vec![0, 0, 0, 0];
    let cell = Cell::new(lattice, positions, numbers);

    let result = MoyoDataset::new(
        &cell,
        1e-4,
        AngleTolerance::default(),
        Setting::HallNumber(hall_number),
        true,
    );
    assert_eq!(result.unwrap_err(), expected);
}
