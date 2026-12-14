//! Generators and oracles for property-based tests of moyo with ephyra.
//!
//! A [`Recipe`] is a small integer description of a crystal with a known space group:
//! a Hall setting, a lattice invariant under it, orbits of a few seed points, and a
//! change of basis, origin, orientation and site order that hides the setting.
//! [`build`] turns it into a [`Case`]; [`check_dataset`] holds what moyo documents for
//! every dataset, whatever the input.

pub mod magnetic;
pub mod oracle;

use std::ops::ControlFlow;

use ephyra::{Gen, GenExt, Source};
use moyo::base::{Cell, Lattice};
use moyo::data::{HallSymbol, Setting, hall_symbol_entry};
use nalgebra::{Cholesky, Matrix3, Rotation3, Vector3};

pub use oracle::{check_dataset, min_distance};

/// Denominator of seed coordinates and origin shifts.
pub const GRID: i32 = 720;
/// Orbits are dropped (never the first) to keep the conventional cell at most this large.
pub const MAX_ATOMS: usize = 200;
/// Supercells are only built from conventional cells at most this large.
pub const MAX_ATOMS_FOR_SUPERCELL: usize = 48;

const DEFAULT_LATTICE: [i32; 6] = [40, 50, 60, 7, 2, 4];
const IDENTITY_SUPERCELL: [i32; 6] = [1, 1, 1, 0, 0, 0];
const DEFAULT_SYMPREC_EXP: i32 = -4;
const ENANTIOMORPHIC_PAIRS: [(i32, i32); 11] = [
    (76, 78),
    (91, 95),
    (92, 96),
    (144, 145),
    (151, 153),
    (152, 154),
    (169, 170),
    (171, 172),
    (178, 179),
    (180, 181),
    (212, 213),
];
/// Coordinates on symmetry elements of some setting.
const SPECIAL: [i32; 12] = [0, 90, 120, 180, 240, 270, 360, 450, 480, 540, 600, 630];

#[derive(Clone, Debug, PartialEq)]
pub struct Recipe {
    /// Hall number (1 - 530) of the group the crystal is built from.
    pub hall_number: i32,
    /// `[a, b, c, d, e, f]` in tenths: rows `(a,0,0), (d,b,0), (e,f,c)` of a generic
    /// basis whose metric is averaged over the point group.
    pub lattice: [i32; 6],
    /// One orbit per seed, numerators over [`GRID`]; the species is the seed's index.
    pub seeds: Vec<[i32; 3]>,
    /// `[a, c, f, b, d, e]` of the lower-triangular supercell matrix
    /// `(a,0,0), (b,c,0), (d,e,f)`.
    pub supercell: [i32; 6],
    /// Elementary column operations `[i, j, k]`: add `k` times column `i` to column `j`.
    pub shears: Vec<[i32; 3]>,
    /// Origin shift, numerators over [`GRID`].
    pub origin_shift: [i32; 3],
    /// Euler angles of a rigid rotation, in tenths of a radian.
    pub euler: [i32; 3],
    /// Mirror the Cartesian frame, giving a left-handed basis.
    pub mirror: bool,
    /// Seed of the site permutation; 0 keeps the order.
    pub shuffle: u32,
    /// Seed of displacements of at most 0.09 symprec; 0 leaves the sites exact.
    pub noise: u32,
    /// symprec is `10^symprec_exp`.
    pub symprec_exp: i32,
    /// 0: Standard, 1: Spglib, 2: `HallNumber(hall_number)`.
    pub setting: u8,
    pub rotate_basis: bool,
}

/// A crystal built from a [`Recipe`], with what is known about it by construction.
#[derive(Clone, Debug)]
pub struct Case {
    pub cell: Cell,
    pub symprec: f64,
    pub setting: Setting,
    pub rotate_basis: bool,
    /// Space-group number of the Hall setting the crystal was built from.
    pub number: i32,
    /// Operations of that group expressible in the input cell: rotations that are
    /// integral in the input basis, times the lattice translations inside the cell.
    pub num_operations: usize,
    /// Operations of that group modulo the input lattice, integral or not.
    pub group_size: usize,
    /// Index of the input lattice in the conventional lattice.
    pub supercell_index: usize,
    /// Smallest interatomic distance.
    pub min_distance: f64,
    pub noisy: bool,
}

pub fn recipes() -> impl Gen<Value = Recipe> {
    (|g: &mut Source| {
        let num_seeds = *g.weighted(&[(3, 1usize), (4, 2), (3, 3)]);
        Recipe {
            hall_number: g.int(1..=530),
            lattice: [
                g.int(30..=90),
                g.int(30..=90),
                g.int(30..=90),
                g.int(-15..=15),
                g.int(-15..=15),
                g.int(-15..=15),
            ],
            seeds: (0..num_seeds)
                .map(|_| [coordinate(g), coordinate(g), coordinate(g)])
                .collect(),
            supercell: if g.bool_with(0.3) {
                let [a, c, f] = *g.pick(&[
                    [2, 1, 1],
                    [1, 2, 1],
                    [1, 1, 2],
                    [3, 1, 1],
                    [1, 1, 3],
                    [2, 2, 1],
                ]);
                [a, c, f, g.int(0..c), g.int(0..f), g.int(0..f)]
            } else {
                IDENTITY_SUPERCELL
            },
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
            mirror: g.bool_with(0.3),
            shuffle: if g.bool() { g.int(1..=u32::MAX) } else { 0 },
            noise: if g.bool_with(0.3) {
                g.int(1..=u32::MAX)
            } else {
                0
            },
            symprec_exp: *g.weighted(&[(1, -5), (3, -4), (1, -3)]),
            setting: g.int(0..=2),
            rotate_basis: g.bool_with(0.7),
        }
    })
    .with_shrink(shrink_recipe)
}

pub fn build(recipe: &Recipe) -> Case {
    let entry = hall_symbol_entry(recipe.hall_number).unwrap();
    let hall_symbol = HallSymbol::from_hall_number(recipe.hall_number).unwrap();
    let coset = hall_symbol.traverse();
    let rotations: Vec<Matrix3<f64>> = coset.iter().map(|op| op.rotation.map(f64::from)).collect();
    let lattice_points = entry.centering.lattice_points();

    // A generic metric, averaged over the point group so that the group preserves it.
    let [a, b, c, d, e, f] = recipe.lattice.map(|v| f64::from(v) / 10.0);
    let rows = Matrix3::new(a, 0.0, 0.0, d, b, 0.0, e, f, c);
    let generic_metric = rows * rows.transpose();
    let metric = rotations.iter().fold(Matrix3::zeros(), |sum, w| {
        sum + w.transpose() * generic_metric * w
    }) / rotations.len() as f64;
    let metric = (metric + metric.transpose()) / 2.0;
    let mut basis = Cholesky::new(metric).unwrap().l().transpose();

    let mut positions: Vec<Vector3<f64>> = vec![];
    let mut numbers = vec![];
    for (species, seed) in recipe.seeds.iter().enumerate() {
        let seed = Vector3::from(*seed).map(|n| f64::from(n) / f64::from(GRID));
        let start = positions.len();
        for (operation, rotation) in coset.iter().zip(&rotations) {
            for lattice_point in &lattice_points {
                let image = (rotation * seed + operation.translation + lattice_point)
                    .map(|x| x.rem_euclid(1.0));
                if positions[start..].iter().all(|other| {
                    let delta = image - other;
                    (delta - delta.map(f64::round)).norm() > 1e-6
                }) {
                    positions.push(image);
                }
            }
        }
        if species > 0 && positions.len() > MAX_ATOMS {
            positions.truncate(start);
            break;
        }
        numbers.resize(positions.len(), species as i32 + 1);
    }
    let min_distance = min_distance(&basis, &positions);

    // Supercell: A' = A H, x' = H^-1 (x + t) for the lattice points t inside it.
    let [ha, hc, hf, hb, hd, he] = if positions.len() <= MAX_ATOMS_FOR_SUPERCELL {
        recipe.supercell
    } else {
        IDENTITY_SUPERCELL
    };
    let supercell = Matrix3::new(ha, 0, 0, hb, hc, 0, hd, he, hf).map(f64::from);
    let supercell_inv = supercell.try_inverse().unwrap();
    let supercell_index = (ha * hc * hf) as usize;
    let translations: Vec<Vector3<f64>> = (0..ha)
        .flat_map(|i| {
            (0..hc).flat_map(move |j| (0..hf).map(move |k| Vector3::new(i, j, k).map(f64::from)))
        })
        .collect();
    positions = positions
        .iter()
        .flat_map(|x| translations.iter().map(move |t| supercell_inv * (x + t)))
        .collect();
    numbers = numbers
        .iter()
        .flat_map(|&number| std::iter::repeat_n(number, supercell_index))
        .collect();
    basis *= supercell;
    let compatible_rotations = rotations
        .iter()
        .filter(|&w| {
            let in_supercell = supercell_inv * w * supercell;
            (in_supercell - in_supercell.map(f64::round)).norm() < 1e-8
        })
        .count();

    // Change of basis and origin: A' = A P, x' = P^-1 (x - p).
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

    // Rigid motion of the Cartesian frame.
    let [roll, pitch, yaw] = recipe.euler.map(|n| f64::from(n) / 10.0);
    basis = Rotation3::from_euler_angles(roll, pitch, yaw).into_inner() * basis;
    if recipe.mirror {
        basis = Matrix3::from_diagonal(&Vector3::new(1.0, 1.0, -1.0)) * basis;
    }

    if recipe.shuffle != 0 {
        let mut state = u64::from(recipe.shuffle);
        for i in (1..positions.len()).rev() {
            let j = (splitmix64(&mut state) % (i as u64 + 1)) as usize;
            positions.swap(i, j);
            numbers.swap(i, j);
        }
    }

    // Mirroring the frame mirrors the crystal, which swaps enantiomorphic space-group types.
    let number = ENANTIOMORPHIC_PAIRS
        .iter()
        .find_map(|&(left, right)| match entry.number {
            n if recipe.mirror && n == left => Some(right),
            n if recipe.mirror && n == right => Some(left),
            _ => None,
        })
        .unwrap_or(entry.number);

    let symprec = 10f64.powi(recipe.symprec_exp);
    if recipe.noise != 0 {
        let mut state = u64::from(recipe.noise);
        let basis_inv = basis.try_inverse().unwrap();
        let mut uniform =
            || (splitmix64(&mut state) >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0;
        for position in positions.iter_mut() {
            *position +=
                basis_inv * (0.05 * symprec * Vector3::new(uniform(), uniform(), uniform()));
        }
    }

    Case {
        cell: Cell::new(Lattice { basis }, positions, numbers),
        symprec,
        setting: match recipe.setting {
            0 => Setting::Standard,
            1 => Setting::Spglib,
            // The mirror image of an enantiomorphic group has no description in this setting.
            _ if number != entry.number => Setting::Standard,
            _ => Setting::HallNumber(recipe.hall_number),
        },
        rotate_basis: recipe.rotate_basis,
        number,
        num_operations: compatible_rotations * lattice_points.len() * supercell_index,
        group_size: rotations.len() * lattice_points.len() * supercell_index,
        supercell_index,
        min_distance,
        noisy: recipe.noise != 0,
    }
}

/// A handful of sites on a coarse grid in a lattice that is often special: nothing is
/// known about its symmetry, but coincidences and pseudo-symmetry are common.
#[derive(Clone, Debug, PartialEq)]
pub struct Soup {
    /// 0: triclinic, 1: orthogonal, 2: hexagonal, 3: face-centered, 4: body-centered.
    pub family: u8,
    /// `[a, b, c, d, e, f]` in tenths, as in [`Recipe::lattice`]; each family uses a part.
    pub lattice: [i32; 6],
    /// Denominator of the positions; a small one makes symmetric arrangements common.
    pub grid: i32,
    /// Distinct positions, numerators over `grid`, with their species.
    pub sites: Vec<([i32; 3], i32)>,
    /// symprec is `10^symprec_exp`.
    pub symprec_exp: i32,
}

pub fn soups() -> impl Gen<Value = Soup> {
    (|g: &mut Source| {
        let grid = *g.pick(&[2, 3, 4, 6, 12]);
        let num_species = g.int(1..=2);
        let mut sites: Vec<([i32; 3], i32)> = vec![];
        for _ in 0..g.int(1..=12) {
            let position = [g.int(0..grid), g.int(0..grid), g.int(0..grid)];
            if sites.iter().all(|(other, _)| *other != position) {
                sites.push((position, g.int(1..=num_species)));
            }
        }
        // Few distinct lengths, so that equal axes are common.
        let length = |g: &mut Source| *g.pick(&[30, 40, 40, 50, 64]);
        Soup {
            family: g.int(0..=4),
            lattice: [
                length(g),
                length(g),
                length(g),
                g.int(-15..=15),
                g.int(-15..=15),
                g.int(-15..=15),
            ],
            grid,
            sites,
            symprec_exp: g.int(-6..=-2),
        }
    })
    .with_shrink(shrink_soup)
}

impl Soup {
    pub fn cell(&self) -> Cell {
        let [a, b, c, d, e, f] = self.lattice.map(|v| f64::from(v) / 10.0);
        let rows = match self.family {
            0 => Matrix3::new(a, 0.0, 0.0, d, b, 0.0, e, f, c),
            1 => Matrix3::new(a, 0.0, 0.0, 0.0, b, 0.0, 0.0, 0.0, c),
            2 => Matrix3::new(
                a,
                0.0,
                0.0,
                -a / 2.0,
                a * 3f64.sqrt() / 2.0,
                0.0,
                0.0,
                0.0,
                c,
            ),
            3 => Matrix3::new(0.0, a, a, a, 0.0, a, a, a, 0.0) / 2.0,
            _ => Matrix3::new(-a, a, a, a, -a, a, a, a, -a) / 2.0,
        };
        Cell::new(
            Lattice::new(rows),
            self.sites
                .iter()
                .map(|(position, _)| {
                    Vector3::from(*position).map(|n| f64::from(n) / f64::from(self.grid))
                })
                .collect(),
            self.sites.iter().map(|(_, number)| *number).collect(),
        )
    }

    pub fn symprec(&self) -> f64 {
        10f64.powi(self.symprec_exp)
    }
}

fn shrink_soup(soup: &Soup, visit: &mut dyn FnMut(Soup) -> ControlFlow<()>) -> ControlFlow<()> {
    for i in 0..soup.sites.len() {
        if soup.sites.len() > 1 {
            let mut sites = soup.sites.clone();
            sites.remove(i);
            visit(Soup {
                sites,
                ..soup.clone()
            })?;
        }
    }
    if soup.sites.iter().any(|(_, number)| *number != 1) {
        let sites = soup
            .sites
            .iter()
            .map(|(position, _)| (*position, 1))
            .collect();
        visit(Soup {
            sites,
            ..soup.clone()
        })?;
    }
    if soup.lattice != DEFAULT_LATTICE {
        visit(Soup {
            lattice: DEFAULT_LATTICE,
            ..soup.clone()
        })?;
    }
    if soup.symprec_exp != DEFAULT_SYMPREC_EXP {
        visit(Soup {
            symprec_exp: DEFAULT_SYMPREC_EXP,
            ..soup.clone()
        })?;
    }
    ControlFlow::Continue(())
}

fn coordinate(g: &mut Source) -> i32 {
    if g.bool_with(0.3) {
        *g.pick(&SPECIAL)
    } else {
        g.int(0..GRID)
    }
}

/// Each candidate resets one part of the recipe to its plainest value.
fn shrink_recipe(
    recipe: &Recipe,
    visit: &mut dyn FnMut(Recipe) -> ControlFlow<()>,
) -> ControlFlow<()> {
    for i in 0..recipe.seeds.len() {
        if recipe.seeds.len() > 1 {
            let mut seeds = recipe.seeds.clone();
            seeds.remove(i);
            visit(Recipe {
                seeds,
                ..recipe.clone()
            })?;
        }
    }
    if recipe.supercell != IDENTITY_SUPERCELL {
        visit(Recipe {
            supercell: IDENTITY_SUPERCELL,
            ..recipe.clone()
        })?;
    }
    for i in 0..recipe.shears.len() {
        let mut shears = recipe.shears.clone();
        shears.remove(i);
        visit(Recipe {
            shears,
            ..recipe.clone()
        })?;
    }
    if recipe.origin_shift != [0; 3] {
        visit(Recipe {
            origin_shift: [0; 3],
            ..recipe.clone()
        })?;
    }
    if recipe.euler != [0; 3] {
        visit(Recipe {
            euler: [0; 3],
            ..recipe.clone()
        })?;
    }
    if recipe.mirror {
        visit(Recipe {
            mirror: false,
            ..recipe.clone()
        })?;
    }
    if recipe.shuffle != 0 {
        visit(Recipe {
            shuffle: 0,
            ..recipe.clone()
        })?;
    }
    if recipe.noise != 0 {
        visit(Recipe {
            noise: 0,
            ..recipe.clone()
        })?;
    }
    if recipe.lattice != DEFAULT_LATTICE {
        visit(Recipe {
            lattice: DEFAULT_LATTICE,
            ..recipe.clone()
        })?;
    }
    if recipe.symprec_exp != DEFAULT_SYMPREC_EXP {
        visit(Recipe {
            symprec_exp: DEFAULT_SYMPREC_EXP,
            ..recipe.clone()
        })?;
    }
    if recipe.setting != 0 {
        visit(Recipe {
            setting: 0,
            ..recipe.clone()
        })?;
    }
    if !recipe.rotate_basis {
        visit(Recipe {
            rotate_basis: true,
            ..recipe.clone()
        })?;
    }
    ControlFlow::Continue(())
}

pub(crate) fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}
