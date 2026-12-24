use nalgebra::Matrix3;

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

/// Return `None` if `rotation` is not a crystallographic rotation, i.e. an integer matrix of
/// finite order.
pub fn identify_rotation_type(rotation: &Rotation) -> Option<RotationType> {
    // i128 holds every quantity below exactly for any i32 matrix
    let wide = rotation.map(i128::from);
    let squared = wide * wide;
    let tr = wide.trace();
    let det = wide.column(0).dot(&wide.column(1).cross(&wide.column(2)));

    let rotation_type = match (tr, det) {
        (3, 1) => RotationType::Rotation1,
        (-1, 1) => RotationType::Rotation2,
        (0, 1) => RotationType::Rotation3,
        (1, 1) => RotationType::Rotation4,
        (2, 1) => RotationType::Rotation6,
        (-3, -1) => RotationType::RotoInversion1,
        (1, -1) => RotationType::RotoInversion2,
        (0, -1) => RotationType::RotoInversion3,
        (-1, -1) => RotationType::RotoInversion4,
        (-2, -1) => RotationType::RotoInversion6,
        _ => return None,
    };

    // The characteristic polynomial is x^3 - tr x^2 + c x - det, where c is the sum of the
    // principal minors of order two. A rotation has c = tr * det. With all three coefficients
    // the eigenvalues are those of a rotation of this type.
    let sum_of_minors = (tr * tr - squared.trace()) / 2;
    if sum_of_minors != tr * det {
        return None;
    }
    let finite_order = match rotation_type {
        // An eigenvalue repeats, so the order is finite only if the square is the identity
        RotationType::Rotation1
        | RotationType::Rotation2
        | RotationType::RotoInversion1
        | RotationType::RotoInversion2 => squared == Matrix3::identity(),
        // The eigenvalues are distinct roots of unity, so the matrix is diagonalizable
        _ => true,
    };
    finite_order.then_some(rotation_type)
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

/// Integer matrices that are not crystallographic rotations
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
        // Trace and determinant of 1, 2, -1 and m, but of infinite order
        matrix![1, 1, 0; 0, 1, 0; 0, 0, 1],
        matrix![1, 0, 0; 0, -1, 1; 0, 0, -1],
        matrix![-1, 1, 0; 0, -1, 0; 0, 0, -1],
        matrix![-1, 0, 0; 0, 1, 1; 0, 0, 1],
        // Trace and determinant of 3, 4, 6, -3, -4 and -6, but another sum of minors
        matrix![0, 0, 1; 1, 0, -5; 0, 1, 0],
        matrix![0, 0, 1; 1, 0, -5; 0, 1, 1],
        matrix![0, 0, 1; 1, 0, -5; 0, 1, 2],
        matrix![0, 0, -1; 1, 0, -5; 0, 1, 0],
        matrix![0, 0, -1; 1, 0, -5; 0, 1, -1],
        matrix![0, 0, -1; 1, 0, -5; 0, 1, -2],
    ]
}

#[cfg(test)]
mod tests {
    use nalgebra::matrix;

    use super::*;
    use crate::data::HallSymbol;

    #[test]
    fn test_identify_rotation_type_non_crystallographic() {
        for rotation in non_crystallographic_rotations() {
            assert_eq!(identify_rotation_type(&rotation), None, "{rotation}");
        }
    }

    #[test]
    fn test_identify_rotation_type_sheared_basis() {
        // A change of basis keeps the type, also when it makes the entries large
        let shear = matrix![1_i64, 20000, 0; 0, 1, 0; 0, 0, 1];
        let shear_inv = matrix![1_i64, -20000, 0; 0, 1, 0; 0, 0, 1];
        for hall_number in 1..=530 {
            let hall_symbol = HallSymbol::from_hall_number(hall_number).unwrap();
            for operation in hall_symbol.primitive_traverse() {
                let rotation_type = identify_rotation_type(&operation.rotation);
                assert!(rotation_type.is_some());

                let sheared = (shear_inv * operation.rotation.map(i64::from) * shear)
                    .map(|e| i32::try_from(e).unwrap());
                assert_eq!(identify_rotation_type(&sheared), rotation_type);
            }
        }
    }
}
