use core::fmt::Debug;

use nalgebra::Vector3;

use crate::utils::to_3_slice;
use serde::{Deserialize, Deserializer, Serialize, de};

use super::action::RotationMagneticMomentAction;
use super::cell::{AtomicSpecie, Cell, Position};
use super::lattice::Lattice;
use super::operation::{CartesianRotation, TimeReversal};

pub trait MagneticMoment: Sized + Clone + Debug {
    fn act_rotation(
        &self,
        cartesian_rotation: &CartesianRotation,
        action: RotationMagneticMomentAction,
    ) -> Self;

    fn act_time_reversal(&self, time_reversal: TimeReversal) -> Self;

    fn is_close(&self, other: &Self, mag_symprec: f64) -> bool;

    fn average(magnetic_moments: &[Self]) -> Self;

    fn act_magnetic_operation(
        &self,
        cartesian_rotation: &CartesianRotation,
        time_reversal: TimeReversal,
        action: RotationMagneticMomentAction,
    ) -> Self {
        let rotated = self.act_rotation(cartesian_rotation, action);
        rotated.act_time_reversal(time_reversal)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Collinear(pub f64);

impl MagneticMoment for Collinear {
    fn act_rotation(
        &self,
        cartesian_rotation: &CartesianRotation,
        action: RotationMagneticMomentAction,
    ) -> Self {
        match action {
            RotationMagneticMomentAction::Polar => Self(self.0),
            RotationMagneticMomentAction::Axial => {
                let det = cartesian_rotation.determinant().round();
                Self(det * self.0)
            }
        }
    }

    fn act_time_reversal(&self, time_reversal: TimeReversal) -> Self {
        if time_reversal {
            Self(-self.0)
        } else {
            Self(self.0)
        }
    }

    fn is_close(&self, other: &Self, mag_symprec: f64) -> bool {
        (self.0 - other.0).abs() < mag_symprec
    }

    fn average(magnetic_moments: &[Self]) -> Self {
        let sum = magnetic_moments.iter().map(|m| m.0).sum::<f64>();
        Collinear(sum / magnetic_moments.len() as f64)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NonCollinear(pub Vector3<f64>);

impl MagneticMoment for NonCollinear {
    fn act_rotation(
        &self,
        cartesian_rotation: &CartesianRotation,
        action: RotationMagneticMomentAction,
    ) -> Self {
        match action {
            RotationMagneticMomentAction::Polar => Self(cartesian_rotation * self.0),
            RotationMagneticMomentAction::Axial => {
                let det = cartesian_rotation.determinant().round();
                Self(det * cartesian_rotation * self.0)
            }
        }
    }

    fn act_time_reversal(&self, time_reversal: TimeReversal) -> Self {
        if time_reversal {
            Self(-self.0)
        } else {
            Self(self.0)
        }
    }

    fn is_close(&self, other: &Self, mag_symprec: f64) -> bool {
        // L2 norm
        (self.0 - other.0).norm() < mag_symprec
    }

    fn average(magnetic_moments: &[Self]) -> Self {
        let sum = magnetic_moments
            .iter()
            .map(|m| m.0)
            .fold(Vector3::zeros(), |acc, x| acc + x);
        NonCollinear(sum / magnetic_moments.len() as f64)
    }
}

impl NonCollinear {
    /// Returns the magnetic moment vector as a `[f64; 3]` array.
    pub fn as_array(&self) -> [f64; 3] {
        to_3_slice(&self.0)
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct MagneticCell<M: MagneticMoment> {
    pub cell: Cell,
    pub magnetic_moments: Vec<M>,
}

impl<M: MagneticMoment> MagneticCell<M> {
    pub fn new(
        lattice: Lattice,
        positions: Vec<Position>,
        numbers: Vec<AtomicSpecie>,
        magnetic_moments: Vec<M>,
    ) -> Self {
        let cell = Cell::new(lattice, positions, numbers);
        Self::from_cell(cell, magnetic_moments)
    }

    pub fn from_cell(cell: Cell, magnetic_moments: Vec<M>) -> Self {
        if cell.positions.len() != magnetic_moments.len() {
            panic!("positions and magnetic_moments should be the same length");
        }

        Self {
            cell,
            magnetic_moments,
        }
    }

    pub fn num_atoms(&self) -> usize {
        self.cell.num_atoms()
    }
}

impl<'de, M> Deserialize<'de> for MagneticCell<M>
where
    M: MagneticMoment + Deserialize<'de>,
{
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        // The fields are deserialized through a mirror before the lengths are compared.
        // The mirror shares the name so that errors still refer to `struct MagneticCell`.
        #[derive(Deserialize)]
        struct MagneticCell<M> {
            cell: Cell,
            magnetic_moments: Vec<M>,
        }

        let MagneticCell {
            cell,
            magnetic_moments,
        } = MagneticCell::<M>::deserialize(deserializer)?;
        if cell.positions.len() != magnetic_moments.len() {
            return Err(de::Error::custom(
                "positions and magnetic_moments should be the same length",
            ));
        }
        Ok(Self {
            cell,
            magnetic_moments,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::panic;

    use nalgebra::{matrix, vector};
    use rstest::rstest;
    use serde::Serialize;
    use serde::de::DeserializeOwned;
    use serde_json::{Value, json};

    use super::{Collinear, MagneticCell, MagneticMoment, NonCollinear};
    use crate::base::cell::Cell;
    use crate::base::lattice::Lattice;

    fn two_site_cell() -> Cell {
        Cell::new(
            Lattice::new(matrix![
                1.0, 0.0, 0.0;
                0.0, 2.0, 0.0;
                0.5, 0.0, 3.0;
            ]),
            vec![vector![0.0, 0.0, 0.0], vector![0.25, 0.5, 0.75]],
            vec![1, 8],
        )
    }

    /// JSON of a magnetic cell with `num_sites` sites and the given magnetic moments
    fn magnetic_cell_json(num_sites: usize, magnetic_moments: Value) -> Value {
        json!({
            "cell": {
                "lattice": {"basis": [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]},
                "positions": vec![[0.0, 0.0, 0.0]; num_sites],
                "numbers": vec![1; num_sites],
            },
            "magnetic_moments": magnetic_moments,
        })
    }

    /// Check that `magnetic_cell` serializes to `expected` and that `expected` deserializes back
    /// to a magnetic cell with the same serialization.
    fn assert_json_round_trip<M>(magnetic_cell: &MagneticCell<M>, expected: &str)
    where
        M: MagneticMoment + Serialize + DeserializeOwned,
    {
        assert_eq!(serde_json::to_string(magnetic_cell).unwrap(), expected);

        let deserialized: MagneticCell<M> = serde_json::from_str(expected).unwrap();
        assert_eq!(deserialized.num_atoms(), magnetic_cell.num_atoms());
        assert_eq!(serde_json::to_string(&deserialized).unwrap(), expected);
    }

    /// Error message of deserializing `json` as a magnetic cell with moments of type `M`
    fn deserialization_error<M>(json: Value) -> String
    where
        M: MagneticMoment + DeserializeOwned,
    {
        serde_json::from_value::<MagneticCell<M>>(json)
            .unwrap_err()
            .to_string()
    }

    #[test]
    fn test_mismatched_length() {
        let result =
            panic::catch_unwind(|| MagneticCell::from_cell(two_site_cell(), vec![Collinear(1.0)]));
        assert!(result.is_err());
    }

    #[test]
    fn test_collinear_json_round_trip() {
        let magnetic_cell =
            MagneticCell::from_cell(two_site_cell(), vec![Collinear(0.5), Collinear(-0.5)]);
        assert_json_round_trip(
            &magnetic_cell,
            r#"{"cell":{"lattice":{"basis":[1.0,0.0,0.0,0.0,2.0,0.0,0.5,0.0,3.0]},"positions":[[0.0,0.0,0.0],[0.25,0.5,0.75]],"numbers":[1,8]},"magnetic_moments":[0.5,-0.5]}"#,
        );
    }

    #[test]
    fn test_non_collinear_json_round_trip() {
        let magnetic_cell = MagneticCell::from_cell(
            two_site_cell(),
            vec![
                NonCollinear(vector![0.0, 0.0, 0.5]),
                NonCollinear(vector![0.25, 0.0, -0.5]),
            ],
        );
        assert_json_round_trip(
            &magnetic_cell,
            r#"{"cell":{"lattice":{"basis":[1.0,0.0,0.0,0.0,2.0,0.0,0.5,0.0,3.0]},"positions":[[0.0,0.0,0.0],[0.25,0.5,0.75]],"numbers":[1,8]},"magnetic_moments":[[0.0,0.0,0.5],[0.25,0.0,-0.5]]}"#,
        );
    }

    #[test]
    fn test_deserialize_empty_magnetic_cell() {
        let collinear: MagneticCell<Collinear> =
            serde_json::from_value(magnetic_cell_json(0, json!([]))).unwrap();
        assert_eq!(collinear.num_atoms(), 0);
        assert!(collinear.magnetic_moments.is_empty());

        let non_collinear: MagneticCell<NonCollinear> =
            serde_json::from_value(magnetic_cell_json(0, json!([]))).unwrap();
        assert_eq!(non_collinear.num_atoms(), 0);
        assert!(non_collinear.magnetic_moments.is_empty());
    }

    #[rstest]
    #[case::fewer_moments(2, 1)]
    #[case::more_moments(1, 2)]
    fn test_deserialize_mismatched_length(#[case] num_sites: usize, #[case] num_moments: usize) {
        let collinear = magnetic_cell_json(num_sites, json!(vec![1.0; num_moments]));
        let non_collinear =
            magnetic_cell_json(num_sites, json!(vec![[0.0, 0.0, 1.0]; num_moments]));
        for message in [
            deserialization_error::<Collinear>(collinear),
            deserialization_error::<NonCollinear>(non_collinear),
        ] {
            assert!(
                message.contains("positions and magnetic_moments should be the same length"),
                "{message}"
            );
        }
    }

    #[test]
    fn test_deserialize_mismatched_numbers() {
        // The lengths of the embedded cell are checked as well
        let mut json = magnetic_cell_json(2, json!([1.0, 1.0]));
        json["cell"]["numbers"] = json!([1]);
        let message = deserialization_error::<Collinear>(json);
        assert!(
            message.contains("positions and numbers should be the same length"),
            "{message}"
        );
    }
}
