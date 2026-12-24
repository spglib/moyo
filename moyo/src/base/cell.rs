use std::collections::BTreeMap;

use nalgebra::{Matrix3, Vector3};

use crate::utils::to_3_slice;
use serde::{Deserialize, Deserializer, Serialize, de};
use union_find::{QuickFindUf, UnionByRank, UnionFind};

use super::lattice::Lattice;
use super::permutation::Permutation;

/// Fractional coordinates
pub type Position = Vector3<f64>;
/// Atomic number
pub type AtomicSpecie = i32;

#[derive(Debug, Clone, Serialize)]
/// Representing a crystal structure
pub struct Cell {
    /// Lattice of the cell.
    pub lattice: Lattice,
    /// `positions[i]` is a fractional coordinates of the i-th site.
    pub positions: Vec<Position>,
    /// `numbers[i]` is an atomic number of the i-th site.
    pub numbers: Vec<AtomicSpecie>,
}

impl Cell {
    pub fn new(lattice: Lattice, positions: Vec<Position>, numbers: Vec<AtomicSpecie>) -> Self {
        if positions.len() != numbers.len() {
            panic!("positions and numbers should be the same length");
        }
        Self {
            lattice,
            positions,
            numbers,
        }
    }

    /// Return the number of atoms in the cell.
    pub fn num_atoms(&self) -> usize {
        self.positions.len()
    }

    /// Returns fractional positions as a vector of `[f64; 3]` arrays.
    ///
    /// Each `[f64; 3]` contains the fractional coordinates `[x, y, z]`
    /// of a site in the cell.
    ///
    /// This is a convenience method for users who do not depend on `nalgebra`.
    /// It is equivalent to converting each `Vector3<f64>` in `self.positions`.
    pub fn positions_as_arrays(&self) -> Vec<[f64; 3]> {
        self.positions.iter().map(|p| to_3_slice(p)).collect()
    }

    /// Rotate the cell by the given rotation matrix.
    pub fn rotate(&self, rotation_matrix: &Matrix3<f64>) -> Self {
        Self::new(
            self.lattice.rotate(rotation_matrix),
            self.positions.clone(),
            self.numbers.clone(),
        )
    }
}

impl<'de> Deserialize<'de> for Cell {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        // The fields are deserialized through a mirror before the lengths are compared.
        // The mirror shares the name so that errors still refer to `struct Cell`.
        #[derive(Deserialize)]
        struct Cell {
            lattice: Lattice,
            positions: Vec<Position>,
            numbers: Vec<AtomicSpecie>,
        }

        let Cell {
            lattice,
            positions,
            numbers,
        } = Cell::deserialize(deserializer)?;
        if positions.len() != numbers.len() {
            return Err(de::Error::custom(
                "positions and numbers should be the same length",
            ));
        }
        Ok(Self {
            lattice,
            positions,
            numbers,
        })
    }
}

/// If and only if the `i`th and `j`th atoms are equivalent, `orbits[i] == orbits[j]`.
/// For each orbit, only one of them satisfies `orbits[i] == i`.
pub fn orbits_from_permutations(num_atoms: usize, permutations: &[Permutation]) -> Vec<usize> {
    let mut uf = QuickFindUf::<UnionByRank>::new(num_atoms);
    for permutation in permutations.iter() {
        for i in 0..num_atoms {
            uf.union(i, permutation.apply(i));
        }
    }
    let mut identifier_mapping = BTreeMap::new();
    for i in 0..num_atoms {
        identifier_mapping.entry(uf.find(i)).or_insert(i);
    }

    (0..num_atoms)
        .map(|i| *identifier_mapping.get(&uf.find(i)).unwrap())
        .collect()
}

#[cfg(test)]
mod tests {
    use std::panic;

    use nalgebra::{Matrix3, matrix, vector};
    use rstest::rstest;
    use serde_json::{Value, json};

    use super::{Cell, orbits_from_permutations};
    use crate::base::lattice::Lattice;
    use crate::base::permutation::Permutation;

    /// JSON of a cell with the given numbers of positions and atomic numbers
    fn cell_json(num_positions: usize, num_numbers: usize) -> Value {
        json!({
            "lattice": {"basis": [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]},
            "positions": vec![[0.0, 0.0, 0.0]; num_positions],
            "numbers": vec![1; num_numbers],
        })
    }

    #[test]
    fn test_orbits_from_permutations() {
        {
            let num_atoms = 3;
            let permutations = vec![Permutation::new(vec![2, 1, 0])];
            assert_eq!(
                orbits_from_permutations(num_atoms, &permutations),
                vec![0, 1, 0]
            );
        }
        {
            let num_atoms = 3;
            let permutations = vec![Permutation::new(vec![1, 0, 2])];
            assert_eq!(
                orbits_from_permutations(num_atoms, &permutations),
                vec![0, 0, 2]
            );
        }
    }

    #[test]
    fn test_mismatched_length() {
        let lattice = Lattice::new(Matrix3::<f64>::identity());
        let positions = vec![vector![0.0, 0.0, 0.0], vector![0.5, 0.5, 0.5]];
        let numbers = vec![1];

        let result = panic::catch_unwind(|| Cell::new(lattice, positions, numbers));
        assert!(result.is_err());
    }

    #[test]
    fn test_json_round_trip() {
        let cell = Cell::new(
            Lattice::new(matrix![
                1.0, 0.0, 0.0;
                0.0, 2.0, 0.0;
                0.5, 0.0, 3.0;
            ]),
            vec![vector![0.0, 0.0, 0.0], vector![0.25, 0.5, 0.75]],
            vec![1, 8],
        );

        let serialized = serde_json::to_string(&cell).unwrap();
        assert_eq!(
            serialized,
            r#"{"lattice":{"basis":[1.0,0.0,0.0,0.0,2.0,0.0,0.5,0.0,3.0]},"positions":[[0.0,0.0,0.0],[0.25,0.5,0.75]],"numbers":[1,8]}"#
        );

        let deserialized: Cell = serde_json::from_str(&serialized).unwrap();
        assert_eq!(deserialized.lattice.basis, cell.lattice.basis);
        assert_eq!(deserialized.positions, cell.positions);
        assert_eq!(deserialized.numbers, cell.numbers);
    }

    #[test]
    fn test_deserialize_empty_cell() {
        let cell: Cell = serde_json::from_value(cell_json(0, 0)).unwrap();
        assert_eq!(cell.num_atoms(), 0);
        assert!(cell.numbers.is_empty());
    }

    #[rstest]
    #[case::more_positions(2, 1)]
    #[case::more_numbers(1, 2)]
    fn test_deserialize_mismatched_length(
        #[case] num_positions: usize,
        #[case] num_numbers: usize,
    ) {
        let json = cell_json(num_positions, num_numbers);
        for result in [
            serde_json::from_str::<Cell>(&json.to_string()),
            serde_json::from_value::<Cell>(json),
        ] {
            let message = result.unwrap_err().to_string();
            assert!(
                message.contains("positions and numbers should be the same length"),
                "{message}"
            );
        }
    }
}
