use crate::base::Rotation;

#[derive(Debug, Copy, Clone, PartialEq)]
pub enum RotationType {
    Rotation1,      // 1
    Rotation2,      // 2
    Rotation3,      // 3
    Rotation4,      // 4
    Rotation6,      // 6
    RotoInversion1, // -1 = S2
    RotoInversion2, // -2 = m = S1
    RotoInversion3, // -3 = S6^-1
    RotoInversion4, // -4 = S4^-1
    RotoInversion6, // -6 = S3^-1
}

/// Return `None` if the trace and determinant are not those of a crystallographic rotation.
pub fn identify_rotation_type(rotation: &Rotation) -> Option<RotationType> {
    let tr = rotation.map(i64::from).trace();
    let det = rotation.map(|e| e as f64).determinant().round() as i64;

    match (tr, det) {
        (3, 1) => Some(RotationType::Rotation1),
        (-1, 1) => Some(RotationType::Rotation2),
        (0, 1) => Some(RotationType::Rotation3),
        (1, 1) => Some(RotationType::Rotation4),
        (2, 1) => Some(RotationType::Rotation6),
        (-3, -1) => Some(RotationType::RotoInversion1),
        (1, -1) => Some(RotationType::RotoInversion2),
        (0, -1) => Some(RotationType::RotoInversion3),
        (-1, -1) => Some(RotationType::RotoInversion4),
        (-2, -1) => Some(RotationType::RotoInversion6),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use nalgebra::matrix;

    use super::*;

    #[test]
    fn test_identify_rotation_type_non_crystallographic() {
        for rotation in [
            Rotation::zeros(),
            matrix![2, 0, 0; 0, 1, 0; 0, 0, 1],
            Rotation::from_diagonal_element(i32::MAX),
        ] {
            assert_eq!(identify_rotation_type(&rotation), None);
        }
    }
}
