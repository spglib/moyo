use itertools::Itertools;

use super::super::primitive_symmetry_search::PrimitiveSymmetrySearch;
use super::layer_bravais_group::is_layer_block_form;
use crate::base::{
    AngleTolerance, Cell, Lattice, LayerCell, MoyoError, Operation, Operations, Permutation,
};

/// Coset representatives of the layer group of a primitive layer cell.
///
/// Wraps `PrimitiveSymmetrySearch::new` and post-filters its operations to
/// the layer-group ones: rotations must satisfy paper Fu et al. 2024 eq. 4
/// (block form, in/out separated; see `is_layer_block_form`) and the
/// intrinsic c-translation must vanish. The intrinsic c-translation is the
/// component of `t` along the c invariant subspace of `W`: for `W[2,2] = +1`
/// it is `t_3` itself (so a non-zero `t_3` is a c-axis screw, forbidden in
/// a layer group), while for `W[2,2] = -1` it averages to zero by
/// construction (`(t_3 + (-t_3))/2 = 0`), leaving `t_3` as a free origin
/// shift along the aperiodic axis. The resulting subset is a subgroup of
/// the bulk space group, hence still closed; no separate closure check is
/// needed here.
#[derive(Debug)]
pub struct LayerPrimitiveSymmetrySearch {
    /// Layer-group operations in the given primitive layer cell.
    pub operations: Operations,
    pub permutations: Vec<Permutation>,
}

impl LayerPrimitiveSymmetrySearch {
    /// Search layer-group coset representatives for a primitive layer cell.
    ///
    /// Assumes `primitive_layer_cell` is the output of
    /// `super::LayerPrimitiveCell` (its third basis vector equals the input
    /// `c` and its in-plane block is unreduced -- 2D Minkowski reduction is
    /// deferred to standardization).
    pub fn new(
        primitive_layer_cell: &LayerCell,
        symprec: f64,
        angle_tolerance: AngleTolerance,
    ) -> Result<Self, MoyoError> {
        // Reconstruct a bulk `Cell` once: explicit at the call site so the
        // layer-to-bulk crossing is visible.
        let cell = Cell::new(
            Lattice {
                basis: *primitive_layer_cell.lattice().basis(),
            },
            primitive_layer_cell.positions().to_vec(),
            primitive_layer_cell.numbers().to_vec(),
        );

        // Reuse the bulk space-group search. For a layer-shaped input the
        // candidate bulk Bravais group is a superset of the layer one; the
        // post-filter below prunes the non-layer elements.
        let bulk = PrimitiveSymmetrySearch::new(&cell, symprec, angle_tolerance)?;

        let nc = primitive_layer_cell.lattice().basis().column(2).norm();
        let z_tol = symprec / nc;

        let heights: Vec<_> = cell.positions.iter().map(|p| p.z).collect();
        let wrapped = boundary_crossing_heights(&heights);

        let mut operations = vec![];
        let mut permutations = vec![];
        for (op, perm) in bulk.operations.iter().zip(bulk.permutations.iter()) {
            if !is_layer_block_form(&op.rotation) {
                continue;
            }
            let sign = op.rotation[(2, 2)];
            let Some(tz) = layer_translation_z(&heights, sign, perm, z_tol)
                .or_else(|| layer_translation_z(wrapped.as_deref()?, sign, perm, z_tol))
            else {
                continue;
            };
            let mut translation = op.translation;
            translation.z = tz;
            operations.push(Operation::new(op.rotation, translation));
            permutations.push(perm.clone());
        }

        if operations.is_empty() {
            return Err(MoyoError::TooSmallToleranceError);
        }
        Ok(Self {
            operations,
            permutations,
        })
    }
}

/// A symmetry preserves the mean height, so a z reversal reflects about that
/// height and a z-preserving operation has zero z translation. Every site
/// must reach its image with this same translation along the aperiodic axis.
fn layer_translation_z(
    heights: &[f64],
    sign: i32,
    permutation: &Permutation,
    z_tol: f64,
) -> Option<f64> {
    let tz = if sign == 1 {
        0.0
    } else {
        2.0 * (heights.iter().sum::<f64>() / heights.len() as f64)
    };
    heights
        .iter()
        .enumerate()
        .all(|(i, &z)| (heights[permutation.apply(i)] - f64::from(sign) * z - tz).abs() <= z_tol)
        .then_some(tz)
}

/// Some inputs wrap a thin slab across a cell boundary (e.g. JARVIS RhO2).
/// Try a common lift only if all pairwise height differences have a unique
/// nearest image in a slab strictly thinner than half a repeat.
fn boundary_crossing_heights(heights: &[f64]) -> Option<Vec<f64>> {
    let (min, max) = heights.iter().copied().minmax().into_option()?;
    if max - min <= 0.5 || max - min >= 1.0 {
        return None;
    }
    // Keep the more populated side in its input image. This also keeps a
    // site on the reflection plane in its input image for a symmetric slab.
    let upper = heights.iter().filter(|&&z| z - min > 0.5).count();
    let offset = if upper > heights.len() / 2 { 1.0 } else { 0.0 };
    let lifted: Vec<_> = heights
        .iter()
        .map(|&z| {
            if z - min > 0.5 {
                z - 1.0 + offset
            } else {
                z + offset
            }
        })
        .collect();
    let (lo, hi) = lifted.iter().copied().minmax().into_option()?;
    (hi - lo < 0.5).then_some(lifted)
}
