use std::collections::HashMap;

use log::debug;
use nalgebra::{Dyn, Matrix3, OMatrix, OVector, U3, Vector3};
use serde::Serialize;

use super::point_group::PointGroup;
use super::rotation_type::identify_rotation_types;
use crate::base::{
    Lattice, MoyoError, Operations, OriginShift, ProperUnimodularTransformation, UnimodularLinear,
    UnimodularTransformation, project_rotations,
};
use crate::data::{
    ArithmeticNumber, Centering, GeometricCrystalClass, HallNumber, HallSymbol, Number,
    PointGroupRepresentative, Setting, arithmetic_crystal_class_entry, hall_symbol_entry,
};
use crate::math::SNF;

#[derive(Debug, Clone, Serialize)]
pub struct SpaceGroup {
    pub number: Number,
    pub hall_number: HallNumber,
    /// Transformation to the representative for `hall_number` in primitive
    pub transformation: UnimodularTransformation,
}

impl SpaceGroup {
    /// Identify the space group from the primitive operations.
    /// Operations must use a reduced primitive basis with a right-handed reference
    /// orientation. Use [`Self::from_lattice`] when the input lattice is available.
    /// epsilon: tolerance for comparing translation parts
    pub fn new(
        prim_operations: &Operations,
        setting: Setting,
        epsilon: f64,
    ) -> Result<Self, MoyoError> {
        if !can_match_origin_shift(prim_operations, epsilon) {
            return Err(MoyoError::SpaceGroupTypeIdentificationError);
        }

        // point_group.trans_mat: self -> primitive
        let prim_rotations = project_rotations(prim_operations);
        let point_group = PointGroup::new(&prim_rotations)?;
        debug!(
            "Arithmetic crystal class: No. {}",
            point_group.arithmetic_number
        );

        for hall_number in setting.hall_numbers() {
            let entry = hall_symbol_entry(hall_number).unwrap();
            if entry.arithmetic_number != point_group.arithmetic_number {
                continue;
            }

            let hall_symbol = HallSymbol::from_hall_number(hall_number)
                .ok_or(MoyoError::SpaceGroupTypeIdentificationError)?;
            let db_prim_generators = hall_symbol.primitive_generators();

            // Try several correction transformation matrices for monoclinic and orthorhombic
            for trans_mat_corr in
                correction_transformation_matrices(entry.arithmetic_number, hall_symbol.centering)
            {
                let trans_mat = point_group.prim_trans_mat * trans_mat_corr;
                if let Some(origin_shift) =
                    match_origin_shift(prim_operations, &trans_mat, &db_prim_generators, epsilon)
                {
                    debug!(
                        "Matched with Hall number {} (No. {})",
                        hall_number, entry.number
                    );
                    return Ok(Self {
                        number: entry.number,
                        hall_number,
                        transformation: ProperUnimodularTransformation::new(
                            trans_mat,
                            origin_shift,
                        )
                        .into(),
                    });
                }
            }
        }

        Err(MoyoError::SpaceGroupTypeIdentificationError)
    }

    /// Identify primitive operations expressed in either handedness.
    ///
    /// The returned `(P, p)` maps the original input to the database primitive
    /// setting: `A_db = A_input P` and `x_db = P^-1 (x_input - p)`.
    /// Its determinant has the sign of the input basis determinant.
    pub fn from_lattice(
        lattice: &Lattice,
        prim_operations: &Operations,
        setting: Setting,
        epsilon: f64,
    ) -> Result<Self, MoyoError> {
        // Reject non-crystallographic rotations before the basis change multiplies them
        identify_rotation_types(&project_rotations(prim_operations))?;
        let (_, reduced_trans_mat) = lattice.minkowski_reduce()?;
        let to_reduced = UnimodularTransformation::from_linear(reduced_trans_mat);
        let reduced_prim_operations = to_reduced.transform_operations(prim_operations);

        let reduced_space_group = Self::new(&reduced_prim_operations, setting, epsilon)?;
        Ok(SpaceGroup {
            number: reduced_space_group.number,
            hall_number: reduced_space_group.hall_number,
            // A_db = (A_input T) P; the reduced-basis origin shift also maps through T.
            transformation: to_reduced * reduced_space_group.transformation,
        })
    }

    pub fn from_hall_number_and_transformation(
        hall_number: HallNumber,
        transformation: UnimodularTransformation,
    ) -> Result<Self, MoyoError> {
        let entry =
            hall_symbol_entry(hall_number).ok_or(MoyoError::SpaceGroupTypeIdentificationError)?;
        Ok(Self {
            number: entry.number,
            hall_number,
            transformation,
        })
    }
}

/// Candidate transformations from the primitive basis of the arithmetic crystal class
/// representative to the primitive basis of a Hall setting with `hall_centering`.
fn correction_transformation_matrices(
    arithmetic_number: ArithmeticNumber,
    hall_centering: Centering,
) -> Vec<UnimodularLinear> {
    let geometric_crystal_class = arithmetic_crystal_class_entry(arithmetic_number)
        .unwrap()
        .geometric_crystal_class;

    // conventional -> conventional(standard)
    let convs = match geometric_crystal_class {
        // Monoclinic crystal system
        GeometricCrystalClass::C2 | GeometricCrystalClass::C1h | GeometricCrystalClass::C2h => {
            // Changes of the basis vectors normal to the unique axis b. Translations and
            // centerings are half-integral, so the six classes modulo 2 suffice.
            let cell_choices = [
                UnimodularLinear::identity(),
                // b2 to b1
                UnimodularLinear::new(
                    0, 0, -1, //
                    0, 1, 0, //
                    1, 0, -1, //
                ),
                // b3 to b1
                UnimodularLinear::new(
                    -1, 0, 1, //
                    0, 1, 0, //
                    -1, 0, 0, //
                ),
            ];
            // c-ba
            let swap = UnimodularLinear::new(
                0, 0, 1, //
                0, -1, 0, //
                1, 0, 0, //
            );
            let in_plane = cell_choices
                .iter()
                .copied()
                .chain(cell_choices.iter().map(|cell_choice| cell_choice * swap));
            // Unique axis b, c, and a
            let unique_axes = [
                UnimodularLinear::identity(),
                // cab
                UnimodularLinear::new(
                    0, 0, 1, //
                    1, 0, 0, //
                    0, 1, 0, //
                ),
                // bca
                UnimodularLinear::new(
                    0, 1, 0, //
                    0, 0, 1, //
                    1, 0, 0, //
                ),
            ];
            unique_axes
                .iter()
                .flat_map(|unique_axis| in_plane.clone().map(move |m| m * unique_axis))
                .collect()
        }
        // Orthorhombic crystal system
        GeometricCrystalClass::D2 | GeometricCrystalClass::C2v | GeometricCrystalClass::D2h => {
            vec![
                // abc
                UnimodularLinear::identity(),
                // ba-c
                UnimodularLinear::new(
                    0, 1, 0, //
                    1, 0, 0, //
                    0, 0, -1, //
                ),
                // cab
                UnimodularLinear::new(
                    0, 0, 1, //
                    1, 0, 0, //
                    0, 1, 0, //
                ),
                // -cba
                UnimodularLinear::new(
                    0, 0, -1, //
                    0, 1, 0, //
                    1, 0, 0, //
                ),
                // bca
                UnimodularLinear::new(
                    0, 1, 0, //
                    0, 0, 1, //
                    1, 0, 0, //
                ),
                // a-cb
                UnimodularLinear::new(
                    1, 0, 0, //
                    0, 0, -1, //
                    0, 1, 0, //
                ),
            ]
        }
        // m-3
        GeometricCrystalClass::Th => {
            vec![
                UnimodularLinear::identity(),
                UnimodularLinear::new(
                    0, 0, 1, //
                    0, -1, 0, //
                    1, 0, 0, //
                ),
            ]
        }
        _ => vec![UnimodularLinear::identity()],
    };

    // primitive -> conventional -> conventional(Hall setting) -> primitive.
    // A Hall setting may be centered differently from the representative (e.g. A or B
    // instead of C), or share its primitive basis (rhombohedral axes).
    let point_group = PointGroupRepresentative::from_arithmetic_crystal_class(arithmetic_number);
    let centering = point_group.centering;
    let mut corrections: Vec<UnimodularLinear> = vec![];
    for to_primitive in [centering, hall_centering].map(|centering| centering.inverse()) {
        for trans_corr in convs.iter() {
            let corr = (centering.linear() * trans_corr).map(|e| e as f64) * to_primitive;
            let rounded = corr.map(|e| e.round() as i32);
            if (corr - rounded.map(|e| e as f64)).abs().max() < 1e-8
                && corr.determinant().round() as i32 == 1
                && !corrections.contains(&rounded)
            {
                corrections.push(rounded);
            }
        }
    }
    corrections
}

/// Whether `match_origin_shift` can find an origin shift for some transformation matrix.
/// It never does with a NaN `epsilon` or with a translation that is not finite, so callers
/// that try many matrices ask this first.
pub fn can_match_origin_shift(prim_operations: &Operations, epsilon: f64) -> bool {
    !epsilon.is_nan()
        && prim_operations
            .iter()
            .all(|operation| operation.translation.iter().all(|e| e.is_finite()))
}

/// Search for origin_shift such that (trans_mat, origin_shift) transforms <prim_operations> into <db_prim_generators>
pub fn match_origin_shift(
    prim_operations: &Operations,
    trans_mat: &UnimodularLinear,
    db_prim_generators: &Operations,
    epsilon: f64,
) -> Option<OriginShift> {
    let new_prim_operations =
        UnimodularTransformation::from_linear(*trans_mat).transform_operations(prim_operations);
    let mut hm_translations = HashMap::new();
    for operation in new_prim_operations.iter() {
        // The equations below read only the translations that belong to the generators, so
        // a translation that is not finite is rejected here
        if !operation.translation.iter().all(|e| e.is_finite()) {
            return None;
        }
        hm_translations.insert(operation.rotation, operation.translation);
    }

    // Find origin_shift `c`: (P, c)^-1 G (P, c) = G_db
    //     (P, c) = (P, 0) (P, 0)^-1 (P, c) = (P, 0) (E, P^-1 c)
    //     s := P^-1 c
    //     G' := (P, 0)^-1 G (P, 0)
    //     (E, s)^-1 G' (E, s) = G_db
    // Solve (E, s)^-1 (R, t_target) (E, s) = (R, t_db) (mod 1) (for all (R, t_db) in db_prim_generators)
    //     (R, R * s - s + t_target) = (R, t_db) (mod 1)
    //     <-> (R - E) * s = t_db - t_target (mod 1)
    let mut a = OMatrix::<i32, Dyn, U3>::zeros(3 * db_prim_generators.len());
    let mut b = OVector::<f64, Dyn>::zeros(3 * db_prim_generators.len());
    for (k, operation) in db_prim_generators.iter().enumerate() {
        // Correction transformation matrix may not be normalizer of the point group. For example, mm2 -> 2mm
        let target_translation = hm_translations.get(&operation.rotation)?;

        let ak = operation.rotation - Matrix3::<i32>::identity();
        let bk = operation.translation - target_translation;
        for i in 0..3 {
            for j in 0..3 {
                a[(3 * k + i, j)] = ak[(i, j)];
            }
            b[3 * k + i] = bk[i];
        }
    }

    match solve_mod1(&a, &b, epsilon) {
        Some(s) => {
            let origin_shift = (trans_mat.map(|e| e as f64) * s).map(|e| e % 1.);
            Some(origin_shift)
        }
        None => None,
    }
}

/// Solve a * x = b (mod 1)
pub fn solve_mod1(
    a: &OMatrix<i32, Dyn, U3>,
    b: &OVector<f64, Dyn>,
    epsilon: f64,
) -> Option<Vector3<f64>> {
    // Solve snf.d * y = snf.l * b (x = snf.r * y)
    let snf = SNF::new(a);
    let mut y = Vector3::<f64>::zeros();
    let lb = snf.l.map(|e| e as f64) * b;
    // Without equations, snf.d has no diagonal entry and every x is a solution
    for i in 0..a.nrows().min(3) {
        if snf.d[(i, i)] == 0 {
            let lbi = lb[i] - lb[i].round();
            if lbi.abs() > epsilon {
                return None;
            }
        } else {
            y[i] = lb[i] / (snf.d[(i, i)] as f64);
        }
    }

    let x = (snf.r.map(|e| e as f64) * y).map(|e| e % 1.);

    // Check solution. NaN compares false, so a NaN tolerance or residual needs its own test.
    let mut residual = a.map(|e| e as f64) * x - b;
    residual -= residual.map(|e| e.round()); // in [-0.5, 0.5]
    if epsilon.is_nan() || residual.iter().any(|e| e.is_nan() || e.abs() > epsilon) {
        return None;
    }

    Some(x)
}

#[cfg(test)]
mod tests {
    use nalgebra::{Dyn, OMatrix, OVector, RowVector3, U3, matrix, vector};
    use rstest::rstest;
    use std::collections::HashMap;

    use crate::base::{EPS, UnimodularTransformation};
    use crate::data::{HallSymbol, Setting, hall_symbol_entry};

    use super::{SpaceGroup, correction_transformation_matrices, solve_mod1};

    #[test]
    fn test_solve_mod1() {
        let a = OMatrix::<i32, Dyn, U3>::from_rows(&[
            RowVector3::new(-2, 0, 0),
            RowVector3::new(0, -2, 0),
            RowVector3::new(0, 0, -2),
            RowVector3::new(-2, 0, 0),
            RowVector3::new(0, 0, 0),
            RowVector3::new(0, 0, -2),
        ]);
        let b = OVector::<f64, Dyn>::from_row_slice(&[0.0, 0.0, 0.0, 0.0, 0.5, 0.0]);
        let x = solve_mod1(&a, &b, EPS);
        assert_eq!(x, None);
    }

    #[test]
    fn test_solve_mod1_without_equations() {
        let a = OMatrix::<i32, Dyn, U3>::zeros(0);
        let b = OVector::<f64, Dyn>::zeros(0);
        let x = solve_mod1(&a, &b, EPS);
        assert_eq!(x, Some(vector![0.0, 0.0, 0.0]));
    }

    #[test]
    fn test_solve_mod1_nan_epsilon() {
        // 0 * x = 0 (mod 1) holds for every x, also when there is no equation at all
        for num_equations in [3, 0] {
            let a = OMatrix::<i32, Dyn, U3>::zeros(num_equations);
            let b = OVector::<f64, Dyn>::zeros(num_equations);
            assert_eq!(solve_mod1(&a, &b, EPS), Some(vector![0.0, 0.0, 0.0]));
            assert_eq!(solve_mod1(&a, &b, f64::NAN), None);
        }
    }

    #[test]
    fn test_solve_mod1_non_finite_rhs() {
        for a in [
            OMatrix::<i32, Dyn, U3>::zeros(3),
            OMatrix::<i32, Dyn, U3>::from_rows(&[
                RowVector3::new(-2, 0, 0),
                RowVector3::new(0, -2, 0),
                RowVector3::new(0, 0, -2),
            ]),
        ] {
            let b = OVector::<f64, Dyn>::zeros(3);
            assert_eq!(solve_mod1(&a, &b, EPS), Some(vector![0.0, 0.0, 0.0]));
            for i in 0..3 {
                for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                    let mut b = b.clone();
                    b[i] = value;
                    assert_eq!(solve_mod1(&a, &b, EPS), None);
                }
            }
        }
    }

    #[test]
    fn test_match_origin_shift_without_generators() {
        let hall_symbol = HallSymbol::from_hall_number(525).unwrap(); // F d -3 m
        let prim_operations = hall_symbol.primitive_traverse();
        let trans_mat = matrix![
            0, 1, 0;
            0, 0, 1;
            1, 0, 0;
        ];
        let origin_shift = super::match_origin_shift(&prim_operations, &trans_mat, &vec![], EPS);
        assert_eq!(origin_shift, Some(vector![0.0, 0.0, 0.0]));
    }

    #[test]
    fn test_space_group_non_crystallographic_rotation() {
        use crate::base::{MoyoError, Operation, Translation};
        use crate::identify::rotation_type::non_crystallographic_rotations;

        for rotation in non_crystallographic_rotations() {
            let prim_operations = vec![
                Operation::identity(),
                Operation::new(rotation, Translation::zeros()),
            ];
            assert_eq!(
                SpaceGroup::new(&prim_operations, Setting::Standard, EPS).unwrap_err(),
                MoyoError::GeometricCrystalClassIdentificationError
            );
        }
    }

    #[test]
    fn test_space_group_nan_epsilon() {
        use crate::base::MoyoError;

        for hall_number in 1..=530 {
            let hall_symbol = HallSymbol::from_hall_number(hall_number).unwrap();
            let prim_operations = hall_symbol.primitive_traverse();
            let setting = Setting::HallNumber(hall_number);
            assert_eq!(
                SpaceGroup::new(&prim_operations, setting, f64::NAN).unwrap_err(),
                MoyoError::SpaceGroupTypeIdentificationError
            );
        }
    }

    #[test]
    fn test_space_group_non_finite_translation() {
        use crate::base::MoyoError;

        let hall_number = 525; // F d -3 m
        let hall_symbol = HallSymbol::from_hall_number(hall_number).unwrap();
        let prim_operations = hall_symbol.primitive_traverse();
        // Every operation counts, not only those that correspond to the generators
        for i in 0..prim_operations.len() {
            for axis in 0..3 {
                for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                    let mut prim_operations = prim_operations.clone();
                    prim_operations[i].translation[axis] = value;
                    let setting = Setting::HallNumber(hall_number);
                    assert_eq!(
                        SpaceGroup::new(&prim_operations, setting, EPS).unwrap_err(),
                        MoyoError::SpaceGroupTypeIdentificationError
                    );
                }
            }
        }
    }

    #[test]
    fn test_correction_transformation_matrices() {
        let hall_number = 21; // P 1 c 1
        let hall_symbol = HallSymbol::from_hall_number(hall_number).unwrap();
        let prim_operations = hall_symbol.primitive_traverse();

        // The correction transformation matrices should change the group into P1c1, P1a1, and P1n1
        let entry = hall_symbol_entry(hall_number).unwrap();
        let corrections =
            correction_transformation_matrices(entry.arithmetic_number, hall_symbol.centering);
        let expects = vec![
            vector![0.0, 0.0, 0.5],
            vector![0.5, 0.0, 0.0],
            vector![-0.5, 0.0, -0.5],
        ];
        for (corr, expect) in corrections.iter().zip(&expects) {
            let corr_prim_operations =
                UnimodularTransformation::from_linear(*corr).transform_operations(&prim_operations);

            let mut hm_translations = HashMap::new();
            for operation in corr_prim_operations.iter() {
                hm_translations.insert(operation.rotation, operation.translation);
            }
            let r = matrix![
                1, 0, 0;
                0, -1, 0;
                0, 0, 1;
            ];
            assert_relative_eq!(*hm_translations.get(&r).unwrap(), *expect);
        }
    }

    #[test]
    fn test_identify_space_group_with_hall_number() {
        for hall_number in 1..=530 {
            let hall_symbol = HallSymbol::from_hall_number(hall_number).unwrap();
            let prim_operations = hall_symbol.primitive_traverse();

            let space_group =
                SpaceGroup::new(&prim_operations, Setting::HallNumber(hall_number), 1e-8)
                    .unwrap_or_else(|_| panic!("Hall number {hall_number} is rejected"));
            assert_eq!(space_group.hall_number, hall_number);

            // The transformation maps the operations onto themselves
            let transformed_prim_operations = space_group
                .transformation
                .transform_operations(&prim_operations);
            assert_eq!(transformed_prim_operations.len(), prim_operations.len());
            for operation in transformed_prim_operations.iter() {
                let expect = prim_operations
                    .iter()
                    .find(|other| other.rotation == operation.rotation)
                    .unwrap();
                let mut diff = expect.translation - operation.translation;
                diff -= diff.map(|e| e.round()); // in [-0.5, 0.5]
                assert_relative_eq!(diff, vector![0.0, 0.0, 0.0])
            }
        }
    }

    #[rstest]
    #[case(Setting::Spglib)]
    #[case(Setting::Standard)]
    fn test_identify_space_group(#[case] setting: Setting) {
        for hall_number in 1..=530 {
            let hall_symbol = HallSymbol::from_hall_number(hall_number).unwrap();
            let prim_operations = hall_symbol.primitive_traverse();

            let space_group = SpaceGroup::new(&prim_operations, setting, 1e-8).unwrap();

            // Check space group type
            let entry = hall_symbol_entry(hall_number).unwrap();
            assert_eq!(space_group.number, entry.number);

            // Check transformation matrix
            assert_eq!(
                space_group
                    .transformation
                    .linear_as_f64()
                    .determinant()
                    .round() as i32,
                1
            );

            let matched_hall_symbol =
                HallSymbol::from_hall_number(space_group.hall_number).unwrap();
            let matched_prim_operations = matched_hall_symbol.primitive_traverse();

            let mut hm_translations = HashMap::new();
            for operation in matched_prim_operations.iter() {
                hm_translations.insert(operation.rotation, operation.translation);
            }

            // Check transformation
            let transformed_prim_operations = space_group
                .transformation
                .transform_operations(&prim_operations);
            assert_eq!(
                matched_prim_operations.len(),
                transformed_prim_operations.len()
            );
            for operation in transformed_prim_operations.iter() {
                assert!(hm_translations.contains_key(&operation.rotation));
                let mut diff =
                    *hm_translations.get(&operation.rotation).unwrap() - operation.translation;
                diff -= diff.map(|e| e.round()); // in [-0.5, 0.5]
                assert_relative_eq!(diff, vector![0.0, 0.0, 0.0])
            }
        }
    }
}
