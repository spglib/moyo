use super::conventional_cell::{
    AXIS_PERMUTATIONS3, lexicographic_less, monoclinic_candidate_corrections, monoclinic_rank_key,
    orthorhombic_rank_key, select_conventional_correction,
};
use itertools::Itertools;

use crate::base::{
    Lattice, Linear, MoyoError, Operations, Transformation, UnimodularLinear,
    UnimodularTransformation,
};
use crate::data::{HallSymbol, LatticeSystem, arithmetic_crystal_class_entry, hall_symbol_entry};
use crate::identify::SpaceGroup;

/// A choice of conventional basis and origin for an identified space-group setting.
///
/// This is the first stage of standardization. It selects coordinate transformations
/// from the input primitive lattice and the identified space group. Position
/// refinement, Cartesian orientation, and construction of the output cells belong
/// to [`super::standardize::StandardizedCell`].
///
/// Both transformations use the column-vector convention `A_new = A_input * P`
/// and `x_new = P^-1 * (x_input - p)`, where `p` is expressed in the input basis.
/// The selected primitive and conventional systems share an origin and are related
/// by the fixed centering matrix `C = conv_trans_linear`: `P_conv = P_prim * C`.
/// The operation lists describe the target symmetry in these coordinate systems.
pub(super) struct ConventionalCoordinateSystem {
    /// From the input primitive system to the selected primitive system.
    pub prim_transformation: UnimodularTransformation,
    /// From the selected primitive basis to the conventional basis, with zero origin shift.
    pub conv_trans_linear: Linear,
    /// From the input primitive system to the selected conventional system.
    pub transformation: Transformation,
    /// Target operations in the selected conventional system, in Hall traversal order.
    pub conv_std_operations: Operations,
    /// Target operations in the selected primitive system, in Hall traversal order.
    pub prim_std_operations: Operations,
}

impl ConventionalCoordinateSystem {
    /// Select a basis and origin while keeping the identified Hall setting.
    ///
    /// Triclinic bases are Niggli-reduced. Monoclinic and orthorhombic bases are
    /// ranked among admissible affine-normalizer corrections; other lattice
    /// systems use the identified transformation. `epsilon` is the tolerance for
    /// checking centering translations and matching origin shifts.
    ///
    /// `keeps_setting` restricts the basis further than the Hall setting does. It
    /// receives the linear part of a change of the identified primitive basis, and
    /// only changes it accepts are applied. It should accept the identity.
    pub fn new(
        prim_lattice: &Lattice,
        space_group: &SpaceGroup,
        keeps_setting: &dyn Fn(&UnimodularLinear) -> bool,
        epsilon: f64,
    ) -> Result<Self, MoyoError> {
        let entry =
            hall_symbol_entry(space_group.hall_number).ok_or(MoyoError::StandardizationError)?;

        // Prepare operations in primitive standard
        let hs = HallSymbol::from_hall_number(space_group.hall_number)
            .ok_or(MoyoError::StandardizationError)?;
        let (conv_std_operations, prim_std_operations) = hs.traverse_and_primitive_traverse();

        // To standardized primitive cell
        let lattice_system = arithmetic_crystal_class_entry(entry.arithmetic_number)
            .unwrap()
            .lattice_system();
        // For monoclinic and orthorhombic systems, the identified setting leaves some
        // freedom in the conventional basis (the affine normalizer). The chosen
        // correction is folded into `prim_transformation` so that the primitive
        // standardized cell is always related to the conventional one by the fixed
        // centering matrix `entry.centering.linear()`.
        let conv_lattice_tmp = Transformation::from_linear(
            space_group.transformation.linear() * entry.centering.linear(),
        )
        .transform_lattice(prim_lattice);
        let (prim_transformation, conv_trans_linear) = match lattice_system {
            LatticeSystem::Triclinic => (
                standardize_triclinic_cell(
                    prim_lattice,
                    &space_group.transformation,
                    keeps_setting,
                )?,
                Linear::identity(),
            ),
            LatticeSystem::Monoclinic => {
                let prim_correction = select_conventional_correction(
                    &conv_lattice_tmp,
                    entry.centering,
                    &prim_std_operations,
                    &hs.primitive_generators(),
                    &monoclinic_candidate_corrections(&conv_lattice_tmp),
                    monoclinic_rank_key,
                    keeps_setting,
                    epsilon,
                );
                (
                    space_group.transformation.clone() * prim_correction,
                    entry.centering.linear(),
                )
            }
            LatticeSystem::Orthorhombic => {
                let prim_correction = select_conventional_correction(
                    &conv_lattice_tmp,
                    entry.centering,
                    &prim_std_operations,
                    &hs.primitive_generators(),
                    &AXIS_PERMUTATIONS3,
                    orthorhombic_rank_key,
                    keeps_setting,
                    epsilon,
                );
                (
                    space_group.transformation.clone() * prim_correction,
                    entry.centering.linear(),
                )
            }
            _ => (space_group.transformation.clone(), entry.centering.linear()),
        };

        // prim_transformation * (conv_trans_linear, 0)
        let transformation = Transformation::new(
            prim_transformation.linear() * conv_trans_linear,
            *prim_transformation.origin_shift(),
        );

        Ok(Self {
            prim_transformation,
            conv_trans_linear,
            transformation,
            conv_std_operations,
            prim_std_operations,
        })
    }
}

/// Niggli reduction for distorted triclinic lattice systems is numerically so challenging.
/// Thus, we skip checking reduction condition.
///
/// The standardized cell is the Buerger cell under the constraint `keeps_setting`: among
/// the accepted bases, the one with the minimum `a + b + c`, and then the
/// lexicographically shortest `(a, b, c)`. The Niggli-reduced cell is an unconstrained
/// Buerger cell with `a <= b <= c`, so it is taken whenever it is accepted, in
/// particular for every non-magnetic space group.
///
/// Otherwise the constraint comes from a type-IV magnetic space group and fixes the
/// class of `c` modulo twice the lattice (`c / 2` is the anti-translation). Then it is
/// sufficient to search the coefficients -1, 0, and 1 with respect to the Niggli-reduced
/// basis `(a0, b0, c0)`. Let `v` be a shortest vector of the class. It is a Voronoi
/// vector, and those have coefficients -1, 0, or 1 in a reduced basis of three
/// dimensions (P. Q. Nguyen and D. Stehle, "Low-dimensional lattice basis reduction
/// revisited", ACM Trans. Algorithms 5, 46 (2009)).
/// - If the `c0` coefficient of `v` is odd, it is +-1, so `(a0, b0, v)` is a basis. It is
///   optimal because `c` is not shorter than `v` and `a`, `b` are bounded by the first
///   two successive minima `|a0|`, `|b0|`.
/// - If it is even, it is zero. When `v` is `+-a0` or `+-b0`, a permutation of
///   `(a0, b0, c0)` attains the unconstrained minimum. When `v` is `a0 +- b0`, either `a`
///   or `b` lies outside the plane of `a0` and `b0` and is not shorter than the third
///   successive minimum `|c0|`, while the other is not shorter than `|a0|`. The basis
///   `(a0, c0, v)` attains this bound.
fn standardize_triclinic_cell(
    lattice: &Lattice,
    transformation_to_prim_std: &UnimodularTransformation,
    keeps_setting: &dyn Fn(&UnimodularLinear) -> bool,
) -> Result<UnimodularTransformation, MoyoError> {
    let lattice_prim_std_tmp = transformation_to_prim_std.transform_lattice(lattice);
    let (_, niggli_linear) = lattice_prim_std_tmp.unchecked_niggli_reduce();
    let linear = if keeps_setting(&niggli_linear) {
        niggli_linear
    } else {
        let mut best: Option<(Vec<f64>, UnimodularLinear)> = None;
        for coefficients in (0..9).map(|_| -1..=1).multi_cartesian_product() {
            let correction = UnimodularLinear::from_iterator(coefficients);
            if correction.map(f64::from).determinant().round() as i32 != 1 {
                continue;
            }
            let linear = niggli_linear * correction;
            if !keeps_setting(&linear) {
                continue;
            }
            let lc = UnimodularTransformation::from_linear(linear)
                .transform_lattice(&lattice_prim_std_tmp)
                .lattice_constant();
            let key = vec![lc[0] + lc[1] + lc[2], lc[0], lc[1], lc[2]];
            let is_better = match &best {
                Some((best_key, _)) => lexicographic_less(&key, best_key),
                None => true,
            };
            if is_better {
                best = Some((key, linear));
            }
        }
        best.ok_or(MoyoError::StandardizationError)?.1
    };
    Ok(transformation_to_prim_std.clone() * UnimodularTransformation::from_linear(linear))
}

#[cfg(test)]
mod tests {
    use nalgebra::{Vector3, matrix, vector};

    use itertools::Itertools;

    use super::super::conventional_cell::lexicographic_less;
    use super::{ConventionalCoordinateSystem, standardize_triclinic_cell};
    use crate::base::{Lattice, UnimodularLinear, UnimodularTransformation};
    use crate::data::{Centering, HallSymbol};
    use crate::identify::SpaceGroup;

    #[rstest::rstest]
    fn test_triclinic_reduction_after_identification(#[values(1, -1)] handedness: i32) {
        // The identified P-1 basis still needs a reduction that does not commute
        // with the input-to-identified shear.
        let identified_lattice = Lattice::new(matrix![
            4.0, 0.0, 0.0;
            3.0, 2.0, 0.0;
            0.2, 0.1, 5.0;
        ]);
        let to_identified = UnimodularTransformation::new(
            matrix![handedness, 1, 0; 0, 1, 1; 0, 0, 1],
            vector![0.17, 0.23, 0.31],
        );
        let lattice = to_identified
            .inverse()
            .transform_lattice(&identified_lattice);
        let space_group =
            SpaceGroup::from_hall_number_and_transformation(2, to_identified.clone()).unwrap();
        let operations = to_identified.inverse().transform_operations(
            &HallSymbol::from_hall_number(2)
                .unwrap()
                .primitive_traverse(),
        );

        let selected =
            ConventionalCoordinateSystem::new(&lattice, &space_group, &|_| true, 1e-8).unwrap();
        let reduced = selected.prim_transformation.transform_lattice(&lattice);
        assert!(reduced.is_niggli_reduced());
        assert!(reduced.basis.determinant() > 0.0);
        assert_relative_eq!(reduced.volume(), lattice.volume(), epsilon = 1e-10);
        assert_relative_eq!(
            selected.prim_transformation.origin_shift(),
            to_identified.origin_shift(),
            epsilon = 1e-12
        );
        for operation in selected
            .prim_transformation
            .transform_operations(&operations)
        {
            let target = selected
                .prim_std_operations
                .iter()
                .find(|target| target.rotation == operation.rotation)
                .unwrap();
            let delta = operation.translation - target.translation;
            assert!((delta - delta.map(f64::round)).norm() < 1e-12);
        }
    }

    #[test]
    fn test_imma_basis_and_origin_selection() {
        // Imma permits swapping a and b only together with an origin shift.
        // Select the shorter a axis using only a lattice and an identified group.
        let conv_lattice = Lattice::new(matrix![
            7.0, 0.0, 0.0;
            0.0, 3.0, 0.0;
            0.0, 0.0, 5.0;
        ]);
        let reference_prim_lattice =
            Lattice::new((conv_lattice.basis * Centering::I.inverse()).transpose());
        let identified_transformation = UnimodularTransformation::new(
            matrix![1, 1, 0; 0, 1, 0; 0, 0, 1],
            vector![0.17, 0.23, 0.31],
        );
        let space_group =
            SpaceGroup::from_hall_number_and_transformation(343, identified_transformation)
                .unwrap();
        let to_input = space_group.transformation.inverse();
        let prim_lattice = to_input.transform_lattice(&reference_prim_lattice);
        let prim_operations = to_input.transform_operations(
            &HallSymbol::from_hall_number(343)
                .unwrap()
                .primitive_traverse(),
        );

        let selected =
            ConventionalCoordinateSystem::new(&prim_lattice, &space_group, &|_| true, 1e-8)
                .unwrap();
        let conv_basis = selected
            .transformation
            .transform_lattice(&prim_lattice)
            .basis;
        assert_relative_eq!(conv_basis.column(0).norm(), 3.0, epsilon = 1e-8);
        assert_relative_eq!(conv_basis.column(1).norm(), 7.0, epsilon = 1e-8);
        assert_relative_eq!(conv_basis.column(2).norm(), 5.0, epsilon = 1e-8);

        let correction = to_input * selected.prim_transformation.clone();
        assert!(correction.origin_shift().norm() > 1e-3);
        assert_eq!(selected.conv_trans_linear, Centering::I.linear());
        assert_eq!(
            selected.transformation.linear,
            selected.prim_transformation.linear() * selected.conv_trans_linear
        );
        assert_relative_eq!(
            selected.transformation.origin_shift,
            *selected.prim_transformation.origin_shift()
        );

        let transformed = selected
            .prim_transformation
            .transform_operations(&prim_operations);
        assert_eq!(transformed.len(), selected.prim_std_operations.len());
        for operation in &transformed {
            let target = selected
                .prim_std_operations
                .iter()
                .find(|target| target.rotation == operation.rotation)
                .unwrap();
            let mut diff = operation.translation - target.translation;
            diff -= diff.map(|x| x.round());
            assert_relative_eq!(diff, Vector3::zeros(), epsilon = 1e-8);
        }
    }

    #[rstest::rstest]
    #[case::kept(matrix![1, 0, 0; 0, 1, 0; 0, 0, 1])]
    #[case::along_a(matrix![0, 0, 1; 1, 0, 0; 0, 1, 0])]
    #[case::along_b(matrix![0, 1, 0; 0, 0, 1; 1, 0, 0])]
    #[case::ab_face(matrix![0, 0, 1; 1, 0, 1; 0, 1, 0])]
    #[case::ac_face(matrix![1, 0, 1; 0, 1, 0; 0, 0, 1])]
    #[case::bc_face(matrix![1, 0, 0; 0, 1, 1; 0, 0, 1])]
    #[case::body(matrix![1, 0, 1; 0, 1, 1; 0, 0, 1])]
    fn test_triclinic_constrained_buerger_cell(#[case] shear: UnimodularLinear) {
        // `c / 2` of `lattice` plays the role of an anti-translation: a basis keeps it
        // iff its third axis is `c` modulo twice the lattice. `shear` places it at each
        // non-zero class of the reduced basis.
        let lattice =
            UnimodularTransformation::from_linear(shear).transform_lattice(&Lattice::new(matrix![
                4.0, 0.0, 0.0;
                0.7, 5.0, 0.0;
                -1.1, 1.3, 6.0;
            ]));
        let keeps_setting = |linear: &UnimodularLinear| {
            linear
                .column(2)
                .iter()
                .map(|e| e.rem_euclid(2))
                .collect_vec()
                == [0, 0, 1]
        };
        let key = |linear: &UnimodularLinear| {
            let lc = UnimodularTransformation::from_linear(*linear)
                .transform_lattice(&lattice)
                .lattice_constant();
            vec![lc[0] + lc[1] + lc[2], lc[0], lc[1], lc[2]]
        };

        let identity = UnimodularTransformation::from_linear(UnimodularLinear::identity());
        let selected = standardize_triclinic_cell(&lattice, &identity, &keeps_setting).unwrap();
        let selected_lattice = selected.transform_lattice(&lattice);
        let selected_linear = (lattice.basis.try_inverse().unwrap() * selected_lattice.basis)
            .map(|e| e.round() as i32);
        assert!(keeps_setting(&selected_linear));

        // No kept basis in a wider range of coefficients is better
        let (_, niggli_linear) = lattice.unchecked_niggli_reduce();
        let selected_key = key(&selected_linear);
        for coefficients in (0..9).map(|_| -2..=2).multi_cartesian_product() {
            let linear = niggli_linear * UnimodularLinear::from_iterator(coefficients);
            if !keeps_setting(&linear) || linear.map(f64::from).determinant().round() != 1.0 {
                continue;
            }
            assert!(!lexicographic_less(&key(&linear), &selected_key));
        }
    }
}
