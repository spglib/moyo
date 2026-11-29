//! What moyo documents for every `MoyoDataset`, checked without moyo's own search code.
//!
//! Sources: the field docs of `MoyoDataset` (moyo/src/lib.rs) and the returned-cell
//! specification (apps/landing/docs/standardization.md). Each check has its own
//! `assert!` line so that ephyra tells failures apart by location.

use std::collections::HashMap;

use moyo::MoyoDataset;
use moyo::base::{Cell, Operation, Rotation, Translation};
use moyo::data::{HallSymbol, Setting, hall_symbol_entry, iter_wyckoff_positions_from_hall_number};
use nalgebra::{Matrix3, Vector3};

/// Cartesian tolerance for identities the specification states "within numerical roundoff".
const ROUNDOFF: f64 = 1e-8;

pub fn check_dataset(
    cell: &Cell,
    symprec: f64,
    setting: Setting,
    rotate_basis: bool,
    dataset: &MoyoDataset,
) {
    let num_atoms = cell.num_atoms();
    // moyo may retry with another tolerance; operations are judged by the looser one.
    let tolerance = 2.0 * symprec.max(dataset.symprec);
    let sites = Sites::new(cell, tolerance);

    // ------------------------------------------------------------------------
    // Operations: "Symmetry operations in the input cell"
    // ------------------------------------------------------------------------
    let metric = cell.lattice.metric_tensor();
    // A rotation that moves the ends of the basis vectors by symprec changes the metric
    // by about symprec over their length.
    let shortest = (0..3)
        .map(|i| cell.lattice.basis.column(i).norm())
        .fold(f64::INFINITY, f64::min);
    let mut translations_by_rotation: HashMap<Rotation, Vec<Translation>> = HashMap::new();
    for operation in &dataset.operations {
        let rotation = operation.rotation.map(f64::from);
        let residual = (rotation.transpose() * metric * rotation - metric).norm() / metric.norm();
        assert!(
            residual < 2.0 * tolerance / shortest,
            "operation {operation:?} changes the metric by {residual:e}"
        );
        let permutation = sites.permutation(&rotation, &operation.translation, tolerance);
        assert!(
            permutation.is_ok(),
            "operation {operation:?} is not a symmetry of the input: {permutation:?}"
        );
        let permutation = permutation.unwrap();
        for (i, &j) in permutation.iter().enumerate() {
            assert_eq!(
                dataset.orbits[i], dataset.orbits[j],
                "operation {operation:?} maps site {i} to {j}"
            );
            if operation.rotation == Rotation::identity() {
                assert_eq!(
                    dataset.mapping_std_prim[i], dataset.mapping_std_prim[j],
                    "translation {operation:?}"
                );
            }
        }
        let seen = translations_by_rotation
            .entry(operation.rotation)
            .or_default();
        let duplicate = seen
            .iter()
            .any(|other| distance(cell, &(operation.translation - other)) < tolerance);
        assert!(!duplicate, "operation {operation:?} is listed twice");
        seen.push(operation.translation);
    }
    let identity = translations_by_rotation
        .get(&Rotation::identity())
        .is_some_and(|translations| translations.iter().any(|t| distance(cell, t) < tolerance));
    assert!(identity, "the identity is not among the operations");
    for lhs in &dataset.operations {
        for rhs in &dataset.operations {
            let product = lhs.clone() * rhs.clone();
            let closed =
                translations_by_rotation
                    .get(&product.rotation)
                    .is_some_and(|translations| {
                        translations
                            .iter()
                            .any(|t| distance(cell, &(product.translation - t)) < 3.0 * tolerance)
                    });
            assert!(
                closed,
                "operations are not closed: {lhs:?} * {rhs:?} = {product:?} is missing"
            );
        }
    }

    // ------------------------------------------------------------------------
    // Identification
    // ------------------------------------------------------------------------
    let entry = hall_symbol_entry(dataset.hall_number).expect("hall_number is in the database");
    assert_eq!(dataset.number, entry.number);
    assert_eq!(dataset.hm_symbol, entry.hm_short);
    match setting {
        Setting::HallNumber(hall_number) => assert_eq!(dataset.hall_number, hall_number),
        _ => assert_eq!(
            Some(dataset.hall_number),
            setting.hall_number(dataset.number)
        ),
    }

    // ------------------------------------------------------------------------
    // Standardized cells: "must satisfy the space group of the selected Hall symbol"
    // ------------------------------------------------------------------------
    let hall_symbol = HallSymbol::from_hall_number(dataset.hall_number).unwrap();
    let centering = entry.centering;
    let std_cell = &dataset.std_cell;
    let prim_std_cell = &dataset.prim_std_cell;
    let mut conventional_operations = hall_symbol.traverse();
    conventional_operations.extend(
        hall_symbol
            .centering_translations
            .iter()
            .map(|t| Operation::new(Rotation::identity(), *t)),
    );
    check_symmetric(std_cell, &conventional_operations, "std_cell");
    check_symmetric(
        prim_std_cell,
        &hall_symbol.primitive_traverse(),
        "prim_std_cell",
    );

    assert!(
        std_cell.lattice.basis.determinant() > 0.0,
        "std_cell is left-handed"
    );
    assert!(
        prim_std_cell.lattice.basis.determinant() > 0.0,
        "prim_std_cell is left-handed"
    );
    assert_eq!(
        std_cell.num_atoms(),
        prim_std_cell.num_atoms() * centering.order()
    );
    assert_eq!(
        dataset.pearson_symbol[2..],
        std_cell.num_atoms().to_string()
    );
    let scale = std_cell.lattice.basis.norm();
    let from_primitive = prim_std_cell.lattice.basis * centering.linear().map(f64::from);
    assert!(
        (from_primitive - std_cell.lattice.basis).norm() < ROUNDOFF * scale,
        "std and prim_std lattices differ"
    );

    // Cartesian orientation
    let rotation = dataset.std_rotation_matrix;
    assert!(
        (rotation.transpose() * rotation - Matrix3::identity()).norm() < ROUNDOFF,
        "std_rotation_matrix is not orthogonal"
    );
    assert!(
        rotation.determinant() > 0.0,
        "std_rotation_matrix is improper"
    );
    if rotate_basis {
        for (row, col) in [(1, 0), (2, 0), (2, 1)] {
            assert!(
                std_cell.lattice.basis[(row, col)].abs() < ROUNDOFF * scale,
                "std_cell basis is not upper triangular"
            );
        }
        for i in 0..3 {
            assert!(
                std_cell.lattice.basis[(i, i)] > 0.0,
                "std_cell basis has a non-positive diagonal entry"
            );
        }
    } else {
        assert!(
            (rotation - Matrix3::identity()).norm() < ROUNDOFF,
            "std_rotation_matrix is not the identity"
        );
    }

    // Transformations: A_std = R U A P_std, with U symmetric positive definite
    let input_basis = cell.lattice.basis;
    let handedness = input_basis.determinant().signum();
    assert_eq!(dataset.std_linear.determinant().signum(), handedness);
    assert_eq!(dataset.prim_std_linear.determinant().signum(), handedness);
    let prim_std_linear_inv = dataset
        .prim_std_linear
        .try_inverse()
        .expect("prim_std_linear is invertible");
    assert!(
        (prim_std_linear_inv - prim_std_linear_inv.map(f64::round)).norm() < ROUNDOFF,
        "prim_std_linear^-1 is not integral"
    );
    let std_linear_inv = dataset
        .std_linear
        .try_inverse()
        .expect("std_linear is invertible");
    let stretch = rotation.transpose()
        * std_cell.lattice.basis
        * (input_basis * dataset.std_linear).try_inverse().unwrap();
    assert!(
        (stretch - stretch.transpose()).norm() < ROUNDOFF,
        "lattice refinement is not a symmetric stretch"
    );
    assert!(
        stretch.symmetric_eigen().eigenvalues.min() > 0.0,
        "lattice refinement is not positive definite"
    );
    let prim_from_input = rotation * stretch * input_basis * dataset.prim_std_linear;
    assert!(
        (prim_from_input - prim_std_cell.lattice.basis).norm() < ROUNDOFF * scale,
        "prim_std_cell has another stretch or rotation"
    );

    // Sites: x_std = P^-1 (x - p), up to refinement
    assert_eq!(dataset.mapping_std_prim.len(), num_atoms);
    let refinement = 2.0 * tolerance + 1e-6;
    let std_sites = Sites::new(std_cell, refinement);
    for i in 0..num_atoms {
        let j = dataset.mapping_std_prim[i];
        assert_eq!(
            cell.numbers[i], prim_std_cell.numbers[j],
            "mapping_std_prim changes the species of site {i}"
        );
        let in_prim = prim_std_linear_inv * (cell.positions[i] - dataset.prim_std_origin_shift);
        let moved = distance(prim_std_cell, &(in_prim - prim_std_cell.positions[j]));
        assert!(
            moved < refinement,
            "site {i} is {moved:e} away from prim_std_cell site {j}"
        );
        let in_std = std_linear_inv * (cell.positions[i] - dataset.std_origin_shift);
        assert!(
            std_sites
                .find(&in_std, cell.numbers[i], refinement)
                .is_some(),
            "site {i} is not in std_cell"
        );
    }

    // ------------------------------------------------------------------------
    // Site symmetry
    // ------------------------------------------------------------------------
    assert_eq!(dataset.orbits.len(), num_atoms);
    assert_eq!(dataset.wyckoffs.len(), num_atoms);
    assert_eq!(dataset.site_symmetry_symbols.len(), num_atoms);
    let mut orbit_sizes = vec![0; num_atoms];
    for i in 0..num_atoms {
        let representative = dataset.orbits[i];
        orbit_sizes[representative] += 1;
        assert_eq!(
            dataset.orbits[representative], representative,
            "orbit of site {i} has no representative"
        );
        assert_eq!(
            cell.numbers[i], cell.numbers[representative],
            "orbit of site {i} mixes species"
        );
        assert_eq!(
            dataset.wyckoffs[i], dataset.wyckoffs[representative],
            "orbit of site {i} mixes Wyckoff letters"
        );
    }
    for i in 0..num_atoms {
        let wyckoff = iter_wyckoff_positions_from_hall_number(dataset.hall_number)
            .find(|w| w.letter == dataset.wyckoffs[i]);
        assert!(
            wyckoff.is_some(),
            "Wyckoff letter {} is not in Hall setting {}",
            dataset.wyckoffs[i],
            dataset.hall_number
        );
        let wyckoff = wyckoff.unwrap();
        assert_eq!(
            dataset.site_symmetry_symbols[i], wyckoff.site_symmetry,
            "site {i}, Wyckoff letter {}",
            wyckoff.letter
        );
        // Every site of the conventional cell appears num_atoms / std_cell.num_atoms() times in the input.
        let orbit_size_in_std_cell = orbit_sizes[dataset.orbits[i]] * std_cell.num_atoms();
        assert_eq!(
            orbit_size_in_std_cell,
            wyckoff.multiplicity * num_atoms,
            "site {i}, Wyckoff letter {}",
            wyckoff.letter
        );
    }
}

/// Smallest distance between two sites, over the 27 nearest images.
pub fn min_distance(basis: &Matrix3<f64>, positions: &[Vector3<f64>]) -> f64 {
    let mut min = f64::INFINITY;
    for (i, lhs) in positions.iter().enumerate() {
        for rhs in &positions[..i] {
            let delta = lhs - rhs;
            let delta = delta - delta.map(f64::round);
            for shift in (-1..=1).flat_map(|a| {
                (-1..=1).flat_map(move |b| (-1..=1).map(move |c| Vector3::new(a, b, c)))
            }) {
                min = min.min((basis * (delta + shift.map(f64::from))).norm());
            }
        }
    }
    min
}

/// The specification: every target operation preserves the metric and induces a
/// species-preserving permutation of the sites, within numerical roundoff.
fn check_symmetric(cell: &Cell, operations: &[Operation], name: &str) {
    let metric = cell.lattice.metric_tensor();
    let sites = Sites::new(cell, ROUNDOFF);
    for operation in operations {
        let rotation = operation.rotation.map(f64::from);
        let residual = (rotation.transpose() * metric * rotation - metric).norm() / metric.norm();
        assert!(
            residual < ROUNDOFF,
            "{name}: target operation {operation:?} changes the metric by {residual:e}"
        );
        let permutation = sites.permutation(&rotation, &operation.translation, ROUNDOFF);
        assert!(
            permutation.is_ok(),
            "{name}: target operation {operation:?} is not a symmetry: {permutation:?}"
        );
    }
}

/// Cartesian length of a fractional displacement, modulo lattice translations.
fn distance(cell: &Cell, delta: &Vector3<f64>) -> f64 {
    (cell.lattice.basis * (delta - delta.map(f64::round))).norm()
}

/// Sites of a cell in a grid of fractional coordinates, for lookups within a tolerance.
pub struct Sites<'a> {
    cell: &'a Cell,
    grid: i64,
    buckets: HashMap<[i64; 3], Vec<usize>>,
}

impl<'a> Sites<'a> {
    pub fn new(cell: &'a Cell, tolerance: f64) -> Self {
        let inverse = cell
            .lattice
            .basis
            .try_inverse()
            .expect("lattice is not degenerate");
        let fractional_tolerance =
            tolerance * (0..3).map(|i| inverse.row(i).norm()).fold(0.0, f64::max);
        let grid = ((1.0 / fractional_tolerance.max(1e-3)).floor() as i64).max(1);
        let mut sites = Self {
            cell,
            grid,
            buckets: HashMap::new(),
        };
        for (i, position) in cell.positions.iter().enumerate() {
            sites
                .buckets
                .entry(sites.key(position))
                .or_default()
                .push(i);
        }
        sites
    }

    fn key(&self, position: &Vector3<f64>) -> [i64; 3] {
        [0, 1, 2]
            .map(|i| (position[i].rem_euclid(1.0) * self.grid as f64).floor() as i64 % self.grid)
    }

    /// The nearest site of species `number` within `tolerance` of `position`.
    fn find(&self, position: &Vector3<f64>, number: i32, tolerance: f64) -> Option<usize> {
        let key = self.key(position);
        let mut nearest = None;
        for shift in
            (-1..=1).flat_map(|a| (-1..=1).flat_map(move |b| (-1..=1).map(move |c| [a, b, c])))
        {
            let neighbor = [0, 1, 2].map(|i| (key[i] + shift[i]).rem_euclid(self.grid));
            for &j in self.buckets.get(&neighbor).into_iter().flatten() {
                let separation = distance(self.cell, &(position - self.cell.positions[j]));
                if self.cell.numbers[j] == number
                    && separation < tolerance
                    && nearest.is_none_or(|(_, other)| separation < other)
                {
                    nearest = Some((j, separation));
                }
            }
        }
        nearest.map(|(j, _)| j)
    }

    /// The permutation of sites induced by `x -> rotation * x + translation`.
    pub fn permutation(
        &self,
        rotation: &Matrix3<f64>,
        translation: &Vector3<f64>,
        tolerance: f64,
    ) -> Result<Vec<usize>, String> {
        let num_atoms = self.cell.num_atoms();
        let mut visited = vec![false; num_atoms];
        let mut permutation = Vec::with_capacity(num_atoms);
        for i in 0..num_atoms {
            let image = rotation * self.cell.positions[i] + translation;
            let j = self
                .find(&image, self.cell.numbers[i], tolerance)
                .ok_or_else(|| format!("site {i} has no image"))?;
            if visited[j] {
                return Err(format!("two sites map to site {j}"));
            }
            visited[j] = true;
            permutation.push(j);
        }
        Ok(permutation)
    }
}
