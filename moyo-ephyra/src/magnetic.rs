//! Magnetic crystals with a known magnetic space group, and what holds for their dataset.

use std::ops::ControlFlow;

use ephyra::{Gen, GenExt, Source};
use moyo::MoyoMagneticDataset;
use moyo::base::{Cell, Lattice, MagneticCell, MagneticOperation, NonCollinear};
use moyo::data::{MagneticHallSymbol, magnetic_operations_from_uni_number};
use nalgebra::{Cholesky, Matrix3, Rotation3, Vector3};

use crate::oracle::Sites;
use crate::{GRID, splitmix64};

const DEFAULT_LATTICE: [i32; 6] = [40, 50, 60, 7, 2, 4];

#[derive(Clone, Debug, PartialEq)]
pub struct MagneticRecipe {
    /// UNI number (1 - 1651) of the magnetic group the crystal is built from.
    pub uni_number: i32,
    /// As in [`crate::Recipe::lattice`].
    pub lattice: [i32; 6],
    /// One orbit per seed: a position, numerators over [`GRID`], and a Cartesian moment
    /// in tenths. The species is the seed's index.
    pub seeds: Vec<([i32; 3], [i32; 3])>,
    /// As in [`crate::Recipe::shears`].
    pub shears: Vec<[i32; 3]>,
    /// Origin shift, numerators over [`GRID`].
    pub origin_shift: [i32; 3],
    /// Euler angles of a rigid rotation, in tenths of a radian.
    pub euler: [i32; 3],
    /// Seed of the site permutation; 0 keeps the order.
    pub shuffle: u32,
}

#[derive(Clone, Debug)]
pub struct MagneticCase {
    pub magnetic_cell: MagneticCell<NonCollinear>,
    /// Magnetic operations of the constructed group in the input cell.
    pub num_operations: usize,
    pub min_distance: f64,
}

pub fn magnetic_recipes() -> impl Gen<Value = MagneticRecipe> {
    (|g: &mut Source| MagneticRecipe {
        uni_number: g.int(1..=1651),
        lattice: [
            g.int(30..=90),
            g.int(30..=90),
            g.int(30..=90),
            g.int(-15..=15),
            g.int(-15..=15),
            g.int(-15..=15),
        ],
        seeds: (0..g.int(1..=3))
            .map(|_| {
                (
                    [g.int(1..GRID), g.int(1..GRID), g.int(1..GRID)],
                    [g.int(-20..=20), g.int(-20..=20), g.int(-20..=20)],
                )
            })
            .collect(),
        shears: (0..g.int(0..=3))
            .map(|_| {
                let i = g.int(0..3);
                [i, (i + g.int(1..=2)) % 3, *g.pick(&[-2, -1, 1, 2])]
            })
            .collect(),
        origin_shift: if g.bool() {
            [g.int(0..GRID), g.int(0..GRID), g.int(0..GRID)]
        } else {
            [0; 3]
        },
        euler: if g.bool() {
            [g.int(-31..=31), g.int(-31..=31), g.int(-31..=31)]
        } else {
            [0; 3]
        },
        shuffle: if g.bool() { g.int(1..=u32::MAX) } else { 0 },
    })
    .with_shrink(
        |recipe: &MagneticRecipe, visit: &mut dyn FnMut(MagneticRecipe) -> ControlFlow<()>| {
            for i in 0..recipe.seeds.len() {
                if recipe.seeds.len() > 1 {
                    let mut seeds = recipe.seeds.clone();
                    seeds.remove(i);
                    visit(MagneticRecipe {
                        seeds,
                        ..recipe.clone()
                    })?;
                }
            }
            for i in 0..recipe.shears.len() {
                let mut shears = recipe.shears.clone();
                shears.remove(i);
                visit(MagneticRecipe {
                    shears,
                    ..recipe.clone()
                })?;
            }
            if recipe.origin_shift != [0; 3] {
                visit(MagneticRecipe {
                    origin_shift: [0; 3],
                    ..recipe.clone()
                })?;
            }
            if recipe.euler != [0; 3] {
                visit(MagneticRecipe {
                    euler: [0; 3],
                    ..recipe.clone()
                })?;
            }
            if recipe.shuffle != 0 {
                visit(MagneticRecipe {
                    shuffle: 0,
                    ..recipe.clone()
                })?;
            }
            if recipe.lattice != DEFAULT_LATTICE {
                visit(MagneticRecipe {
                    lattice: DEFAULT_LATTICE,
                    ..recipe.clone()
                })?;
            }
            ControlFlow::Continue(())
        },
    )
}

pub fn build_magnetic(recipe: &MagneticRecipe) -> MagneticCase {
    let hall_symbol = MagneticHallSymbol::from_uni_number(recipe.uni_number).unwrap();
    let coset = hall_symbol.traverse();
    let rotations: Vec<Matrix3<f64>> = coset
        .iter()
        .map(|op| op.operation.rotation.map(f64::from))
        .collect();
    let lattice_points = hall_symbol.centering.lattice_points();

    let [a, b, c, d, e, f] = recipe.lattice.map(|v| f64::from(v) / 10.0);
    let rows = Matrix3::new(a, 0.0, 0.0, d, b, 0.0, e, f, c);
    let generic_metric = rows * rows.transpose();
    let metric = rotations.iter().fold(Matrix3::zeros(), |sum, w| {
        sum + w.transpose() * generic_metric * w
    }) / rotations.len() as f64;
    let metric = (metric + metric.transpose()) / 2.0;
    let mut basis = Cholesky::new(metric).unwrap().l().transpose();
    let basis_inv = basis.try_inverse().unwrap();

    // Each site gets the average of the moments carried to it, which is the part of the
    // seed moment that its site symmetry allows (zero wherever 1' is in the group).
    let mut positions: Vec<Vector3<f64>> = vec![];
    let mut numbers = vec![];
    let mut moment_sums: Vec<Vector3<f64>> = vec![];
    let mut moment_counts: Vec<f64> = vec![];
    for (species, (seed, moment)) in recipe.seeds.iter().enumerate() {
        let seed = Vector3::from(*seed).map(|n| f64::from(n) / f64::from(GRID));
        let moment = Vector3::from(*moment).map(|m| f64::from(m) / 10.0);
        let start = positions.len();
        for (operation, rotation) in coset.iter().zip(&rotations) {
            let cartesian_rotation = basis * rotation * basis_inv;
            let sign = if operation.time_reversal { -1.0 } else { 1.0 };
            let image_moment =
                sign * cartesian_rotation.determinant().round() * cartesian_rotation * moment;
            for lattice_point in &lattice_points {
                let image = (rotation * seed + operation.operation.translation + lattice_point)
                    .map(|x| x.rem_euclid(1.0));
                let site = positions[start..].iter().position(|other| {
                    let delta = image - other;
                    (delta - delta.map(f64::round)).norm() < 1e-6
                });
                match site {
                    Some(site) => {
                        moment_sums[start + site] += image_moment;
                        moment_counts[start + site] += 1.0;
                    }
                    None => {
                        positions.push(image);
                        numbers.push(species as i32 + 1);
                        moment_sums.push(image_moment);
                        moment_counts.push(1.0);
                    }
                }
            }
        }
    }
    let mut moments: Vec<Vector3<f64>> = moment_sums
        .iter()
        .zip(&moment_counts)
        .map(|(sum, count)| sum / *count)
        .collect();
    let min_distance = crate::min_distance(&basis, &positions);

    // Change of basis and origin: A' = A P, x' = P^-1 (x - p). Moments are Cartesian.
    let mut linear = Matrix3::<f64>::identity();
    for &[i, j, k] in &recipe.shears {
        let shifted = linear.column(j as usize) + f64::from(k) * linear.column(i as usize);
        linear.set_column(j as usize, &shifted);
    }
    let linear_inv = linear.try_inverse().unwrap().map(f64::round);
    let origin_shift = Vector3::from(recipe.origin_shift).map(|n| f64::from(n) / f64::from(GRID));
    positions = positions
        .iter()
        .map(|x| linear_inv * (x - origin_shift))
        .collect();
    basis *= linear;

    let [roll, pitch, yaw] = recipe.euler.map(|n| f64::from(n) / 10.0);
    let rigid_rotation = Rotation3::from_euler_angles(roll, pitch, yaw).into_inner();
    basis = rigid_rotation * basis;
    moments = moments.iter().map(|m| rigid_rotation * m).collect();

    if recipe.shuffle != 0 {
        let mut state = u64::from(recipe.shuffle);
        for i in (1..positions.len()).rev() {
            let j = (splitmix64(&mut state) % (i as u64 + 1)) as usize;
            positions.swap(i, j);
            numbers.swap(i, j);
            moments.swap(i, j);
        }
    }

    MagneticCase {
        magnetic_cell: MagneticCell::new(
            Lattice { basis },
            positions,
            numbers,
            moments.into_iter().map(NonCollinear).collect(),
        ),
        num_operations: coset.len() * lattice_points.len(),
        min_distance,
    }
}

/// Every listed magnetic operation maps the magnetic cell onto itself, as an axial
/// vector field, and sites it relates are in the same orbit.
pub fn check_magnetic_dataset(
    magnetic_cell: &MagneticCell<NonCollinear>,
    symprec: f64,
    dataset: &MoyoMagneticDataset<NonCollinear>,
) {
    let tolerance = 2.0 * symprec.max(dataset.symprec);
    let mag_tolerance = 2.0 * symprec.max(dataset.mag_symprec);
    let violation = magnetic_symmetry_violation(
        magnetic_cell,
        &dataset.magnetic_operations,
        tolerance,
        mag_tolerance,
    );
    assert!(violation.is_none(), "input cell: {violation:?}");

    assert_eq!(dataset.orbits.len(), magnetic_cell.num_atoms());
    let sites = Sites::new(&magnetic_cell.cell, tolerance);
    for operation in &dataset.magnetic_operations {
        let rotation = operation.operation.rotation.map(f64::from);
        let permutation = sites
            .permutation(&rotation, &operation.operation.translation, tolerance)
            .unwrap();
        for (i, &j) in permutation.iter().enumerate() {
            assert_eq!(
                dataset.orbits[i], dataset.orbits[j],
                "operation {operation:?} maps site {i} to {j}"
            );
        }
    }
    assert!(
        dataset.std_mag_cell.cell.lattice.basis.determinant() > 0.0,
        "std_mag_cell is left-handed"
    );
    assert!(
        dataset.prim_std_mag_cell.cell.lattice.basis.determinant() > 0.0,
        "prim_std_mag_cell is left-handed"
    );
}

/// How the standardized magnetic cells break the database representative of
/// `dataset.uni_number`, if they do. moyo's own
/// `test_strained_noncollinear_standardization` asserts this symmetry for one structure.
pub fn standardized_cells_violation(dataset: &MoyoMagneticDataset<NonCollinear>) -> Option<String> {
    [
        (&dataset.std_mag_cell, false, "std_mag_cell"),
        (&dataset.prim_std_mag_cell, true, "prim_std_mag_cell"),
    ]
    .into_iter()
    .find_map(|(magnetic_cell, primitive, name)| {
        let operations =
            magnetic_operations_from_uni_number(dataset.uni_number, primitive).unwrap();
        magnetic_symmetry_violation(magnetic_cell, &operations, 1e-6, 1e-6)
            .map(|violation| format!("{name}: {violation}"))
    })
}

/// The first of `operations` that does not map the magnetic cell onto itself.
pub fn magnetic_symmetry_violation(
    magnetic_cell: &MagneticCell<NonCollinear>,
    operations: &[MagneticOperation],
    tolerance: f64,
    mag_tolerance: f64,
) -> Option<String> {
    let cell: &Cell = &magnetic_cell.cell;
    let sites = Sites::new(cell, tolerance);
    let basis = cell.lattice.basis;
    let basis_inv = basis.try_inverse().unwrap();
    for operation in operations {
        let rotation = operation.operation.rotation.map(f64::from);
        let permutation =
            match sites.permutation(&rotation, &operation.operation.translation, tolerance) {
                Ok(permutation) => permutation,
                Err(error) => {
                    return Some(format!(
                        "{operation:?} is not a symmetry of the sites: {error}"
                    ));
                }
            };
        let cartesian_rotation = basis * rotation * basis_inv;
        let sign = if operation.time_reversal { -1.0 } else { 1.0 };
        for (i, &j) in permutation.iter().enumerate() {
            let image = sign
                * cartesian_rotation.determinant().round()
                * cartesian_rotation
                * magnetic_cell.magnetic_moments[i].0;
            let residual = (image - magnetic_cell.magnetic_moments[j].0).norm();
            if residual > mag_tolerance {
                return Some(format!(
                    "{operation:?} carries the moment of site {i} to {j} off by {residual:e}"
                ));
            }
        }
    }
    None
}
