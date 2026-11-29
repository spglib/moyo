use std::collections::HashMap;

use itertools::izip;
use nalgebra::Matrix3;

use super::standardize::StandardizedCell;
use super::symmetrization::symmetrize_positions;
use crate::base::{
    EPS, MagneticCell, MagneticMoment, MoyoError, Operation, Operations, Permutation,
    RotationMagneticMomentAction, Transformation, UnimodularLinear, UnimodularTransformation,
};
use crate::data::{ConstructType, MagneticHallSymbol, UNINumber, get_magnetic_space_group_type};
use crate::identify::{
    MagneticSpaceGroup, family_space_group_from_magnetic_space_group,
    primitive_maximal_space_subgroup_from_magnetic_space_group,
};
use crate::search::{PrimitiveMagneticCell, PrimitiveMagneticSymmetrySearch};

pub struct StandardizedMagneticCell<M: MagneticMoment> {
    // ------------------------------------------------------------------------
    // Primitive standardized magnetic cell
    // ------------------------------------------------------------------------
    pub prim_mag_cell: MagneticCell<M>,
    /// Transformation from the input primitive magnetic cell to the primitive standardized magnetic cell.
    pub prim_transformation: UnimodularTransformation,
    // ------------------------------------------------------------------------
    // Standardized magnetic cell
    // ------------------------------------------------------------------------
    pub mag_cell: MagneticCell<M>,
    pub transformation: Transformation,
    // ------------------------------------------------------------------------
    // Miscellaneous
    // ------------------------------------------------------------------------
    pub rotation_matrix: Matrix3<f64>,
    /// Mapping from the site in the `mag_cell` to that in the `prim_mag_cell`
    #[allow(dead_code)]
    pub site_mapping: Vec<usize>,
}

impl<M: MagneticMoment> StandardizedMagneticCell<M> {
    /// Standardize the input **primitive** magnetic cell.
    /// The outputs are in the UNI setting of `magnetic_space_group.uni_number`.
    /// For triclinic magnetic space groups, Niggli reduction is performed as far as
    /// that setting allows.
    /// Type-IV positions are first refined under the anti-translation.
    /// Lattice and positions follow [`StandardizedCell`], whose choice of basis is
    /// restricted to those keeping the magnetic space group; magnetic moments are
    /// rotated with its proper Cartesian rotation and averaged under the magnetic group.
    pub fn new(
        prim_mag_cell: &PrimitiveMagneticCell<M>,
        magnetic_symmetry_search: &PrimitiveMagneticSymmetrySearch,
        magnetic_space_group: &MagneticSpaceGroup,
        symprec: f64,
        mag_symprec: f64,
        epsilon: f64,
        action: RotationMagneticMomentAction,
        rotate_basis: bool,
    ) -> Result<Self, MoyoError> {
        // Symmetrize positions and lattice by reference space group
        let ref_space_group = magnetic_space_group.reference_space_group();
        let msg_type = get_magnetic_space_group_type(magnetic_space_group.uni_number)
            .ok_or(MoyoError::MagneticStandardizationError)?;
        let mut ref_cell = prim_mag_cell.magnetic_cell.cell.clone();
        if msg_type.construct_type == ConstructType::Type4 {
            let (anti_translation, permutation) = magnetic_symmetry_search
                .magnetic_operations
                .iter()
                .zip(&magnetic_symmetry_search.permutations)
                .find(|(op, _)| op.time_reversal && op.operation.rotation == Matrix3::identity())
                .unwrap();
            // Its square is a magnetic lattice translation, so 2t is integral
            // in this primitive basis. The unitary reference group preserves
            // this constraint, but does not impose it by itself.
            let translation = anti_translation
                .operation
                .translation
                .map(|x| (2.0 * x).round() / 2.0);
            ref_cell.positions = symmetrize_positions(
                &ref_cell.positions,
                &vec![
                    Operation::identity(),
                    Operation::new(Matrix3::identity(), translation),
                ],
                &[
                    Permutation::identity(ref_cell.num_atoms()),
                    permutation.clone(),
                ],
                epsilon,
            );
        }
        let (ref_prim_operations, ref_prim_permutations) =
            Self::reference_symmetry_operations_and_permutations(
                magnetic_symmetry_search,
                msg_type.construct_type,
                mag_symprec,
            );
        let ref_std_cell = StandardizedCell::new(
            &ref_cell,
            &ref_prim_operations,
            &ref_prim_permutations,
            &ref_space_group,
            &Self::keeps_magnetic_setting(magnetic_space_group.uni_number)?,
            symprec,
            epsilon,
            rotate_basis,
        )?;

        // Need to rotate magnetic moments because the standardization rotates the ref cell.
        // ref_std_cell.prim_cell and prim_mag_cell.magnetic_cell have the same order of sites.
        let prim_std_magnetic_moments_tmp = prim_mag_cell
            .magnetic_cell
            .magnetic_moments
            .iter()
            .map(|m| m.act_rotation(&ref_std_cell.rotation_matrix, action))
            .collect::<Vec<_>>();
        // Operations still use the input primitive coordinates. Express the
        // refined lattice in that basis, retaining its output Cartesian frame.
        let refined_lattice = ref_std_cell
            .prim_transformation
            .inverse()
            .transform_lattice(&ref_std_cell.prim_cell.lattice);
        let cart_rotations = magnetic_symmetry_search
            .magnetic_operations
            .iter()
            .map(|mops| mops.operation.cartesian_rotation(&refined_lattice))
            .collect::<Vec<_>>();
        let time_reversals = magnetic_symmetry_search
            .magnetic_operations
            .iter()
            .map(|mops| mops.time_reversal)
            .collect::<Vec<_>>();

        Self::new_from_ref_cell(
            &ref_std_cell,
            &prim_std_magnetic_moments_tmp,
            &cart_rotations,
            &time_reversals,
            &magnetic_symmetry_search.permutations,
            action,
        )
    }

    fn new_from_ref_cell(
        ref_std_cell: &StandardizedCell,
        prim_std_magnetic_moments_tmp: &[M],
        cart_rotations: &[Matrix3<f64>],
        time_reversals: &[bool],
        permutations: &[Permutation],
        action: RotationMagneticMomentAction,
    ) -> Result<Self, MoyoError> {
        // Symmetrize magnetic moments by magnetic space group
        let prim_std_magnetic_moments = Self::symmetrize_magnetic_moments(
            prim_std_magnetic_moments_tmp,
            cart_rotations,
            time_reversals,
            permutations,
            action,
        );
        let prim_std_mag_cell =
            MagneticCell::from_cell(ref_std_cell.prim_cell.clone(), prim_std_magnetic_moments);

        // To (conventional) standardized magnetic cell
        let refined_prim_mag_cell = ref_std_cell
            .prim_transformation
            .inverse()
            .transform_magnetic_cell(&prim_std_mag_cell);
        let (conv_std_mag_cell, _) = ref_std_cell
            .transformation
            .transform_magnetic_cell(&refined_prim_mag_cell);

        Ok(Self {
            // Primitive standardized magnetic cell
            prim_mag_cell: prim_std_mag_cell,
            prim_transformation: ref_std_cell.prim_transformation.clone(),
            // Standardized magnetic cell
            mag_cell: conv_std_mag_cell,
            transformation: ref_std_cell.transformation.clone(),
            // Miscellaneous
            rotation_matrix: ref_std_cell.rotation_matrix,
            site_mapping: ref_std_cell.site_mapping.clone(),
        })
    }

    /// Return a predicate on the linear part of a change of the primitive basis of the
    /// UNI setting that keeps the reference space group. It tells whether the change
    /// keeps the magnetic space group as well.
    ///
    /// The origin shift does not matter: a type-III group is kept if and only if every
    /// rotation part keeps its time reversal, and a type-IV group if and only if the
    /// anti-translation is kept modulo the lattice.
    fn keeps_magnetic_setting(
        uni_number: UNINumber,
    ) -> Result<impl Fn(&UnimodularLinear) -> bool, MoyoError> {
        let prim_mag_operations = MagneticHallSymbol::from_uni_number(uni_number)
            .ok_or(MoyoError::MagneticStandardizationError)?
            .primitive_traverse();
        let construct_type = get_magnetic_space_group_type(uni_number)
            .ok_or(MoyoError::MagneticStandardizationError)?
            .construct_type;
        let time_reversals = prim_mag_operations
            .iter()
            .map(|mops| (mops.operation.rotation, mops.time_reversal))
            .collect::<HashMap<_, _>>();
        let anti_translation = prim_mag_operations
            .iter()
            .find(|mops| mops.time_reversal && mops.operation.rotation == Matrix3::identity())
            .map(|mops| mops.operation.translation);

        Ok(move |linear: &UnimodularLinear| match construct_type {
            ConstructType::Type1 | ConstructType::Type2 => true,
            ConstructType::Type3 => {
                let linear = linear.map(f64::from);
                let linear_inv = linear.try_inverse().unwrap();
                time_reversals.iter().all(|(rotation, time_reversal)| {
                    let conjugated =
                        (linear_inv * rotation.map(f64::from) * linear).map(|e| e.round() as i32);
                    time_reversals.get(&conjugated) == Some(time_reversal)
                })
            }
            ConstructType::Type4 => {
                let anti_translation = anti_translation.unwrap();
                let diff = linear.map(f64::from) * anti_translation - anti_translation;
                (diff - diff.map(f64::round)).norm() < EPS
            }
        })
    }

    fn reference_symmetry_operations_and_permutations(
        magnetic_symmetry_search: &PrimitiveMagneticSymmetrySearch,
        construct_type: ConstructType,
        epsilon: f64,
    ) -> (Operations, Vec<Permutation>) {
        let (ref_operations, contained) = match construct_type {
            ConstructType::Type1 | ConstructType::Type2 | ConstructType::Type3 => {
                let (fsg, _, contained) = family_space_group_from_magnetic_space_group(
                    &magnetic_symmetry_search.magnetic_operations,
                    epsilon,
                );
                (fsg, contained)
            }
            ConstructType::Type4 => {
                let (xsg, contained) = primitive_maximal_space_subgroup_from_magnetic_space_group(
                    &magnetic_symmetry_search.magnetic_operations,
                );
                (xsg, contained)
            }
        };
        let ref_permutations = magnetic_symmetry_search
            .permutations
            .iter()
            .enumerate()
            .filter_map(|(i, perm)| {
                if contained[i] {
                    Some(perm.clone())
                } else {
                    None
                }
            })
            .collect();
        (ref_operations, ref_permutations)
    }

    fn symmetrize_magnetic_moments(
        magnetic_moments: &[M],
        cart_rotations: &[Matrix3<f64>],
        time_reversals: &[bool],
        permutations: &[Permutation],
        action: RotationMagneticMomentAction,
    ) -> Vec<M> {
        let inverse_permutations = permutations
            .iter()
            .map(|permutation| permutation.inverse())
            .collect::<Vec<_>>();
        (0..magnetic_moments.len())
            .map(|i| {
                let mut equiv_magmoms = vec![];
                for (inv_perm, cart_rotation, time_reversal) in izip!(
                    inverse_permutations.iter(),
                    cart_rotations.iter(),
                    time_reversals.iter()
                ) {
                    let magmom = magnetic_moments[inv_perm.apply(i)].act_magnetic_operation(
                        cart_rotation,
                        *time_reversal,
                        action,
                    );
                    equiv_magmoms.push(magmom)
                }
                MagneticMoment::average(&equiv_magmoms)
            })
            .collect()
    }
}
