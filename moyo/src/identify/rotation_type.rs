use crate::base::{MoyoError, Rotation};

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

/// Return `None` if the trace and the determinant belong to no crystallographic rotation.
pub fn identify_rotation_type(rotation: &Rotation) -> Option<RotationType> {
    // i128 holds the trace and the determinant of any i32 matrix exactly
    let wide = rotation.map(i128::from);
    let tr = wide.trace();
    let det = wide.column(0).dot(&wide.column(1).cross(&wide.column(2)));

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

/// Identify the types of `rotations`, failing if one of them is not a crystallographic rotation.
pub fn identify_rotation_types<'a>(
    rotations: impl IntoIterator<Item = &'a Rotation>,
) -> Result<Vec<RotationType>, MoyoError> {
    rotations
        .into_iter()
        .map(|rotation| {
            identify_rotation_type(rotation)
                .ok_or(MoyoError::GeometricCrystalClassIdentificationError)
        })
        .collect()
}

/// Integer matrices whose trace and determinant belong to no crystallographic rotation
#[cfg(test)]
pub fn non_crystallographic_rotations() -> Vec<Rotation> {
    use nalgebra::matrix;

    vec![
        // Singular
        Rotation::zeros(),
        // Determinant 2
        matrix![2, 0, 0; 0, 1, 0; 0, 0, 1],
        // Unimodular, but of infinite order (trace 5)
        matrix![3, 1, 0; 2, 1, 0; 0, 0, 1],
        // Trace and determinant beyond the range of i32
        matrix![i32::MAX, 0, 0; 0, i32::MAX, 0; 0, 0, i32::MAX],
        Rotation::from_element(i32::MAX),
        Rotation::from_element(i32::MIN),
    ]
}
