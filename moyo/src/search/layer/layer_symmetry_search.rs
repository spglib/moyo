use itertools::Itertools;

use super::super::primitive_symmetry_search::PrimitiveSymmetrySearch;
use super::layer_bravais_group::is_layer_block_form;
use crate::base::{AngleTolerance, LayerCell, MoyoError, Operation, Operations, Permutation};

/// Coset representatives of the layer group of a primitive layer cell.
///
/// A bulk candidate is a layer symmetry if its rotation preserves the layer
/// plane and one translation along c maps every site to its assigned height.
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
        let cell = primitive_layer_cell.as_cell();
        let bulk = PrimitiveSymmetrySearch::new(&cell, symprec, angle_tolerance)?;

        let nc = primitive_layer_cell.lattice().basis().column(2).norm();
        let z_tol = symprec / nc;

        let heights: Vec<_> = cell.positions.iter().map(|p| p.z).collect();
        let unwrapped = unwrap_across_vacuum(&heights);

        let mut operations = vec![];
        let mut permutations = vec![];
        for (op, perm) in bulk.operations.iter().zip(bulk.permutations.iter()) {
            if !is_layer_block_form(&op.rotation) {
                continue;
            }
            let sign = op.rotation[(2, 2)];
            let Some(tz) = layer_translation_z(&heights, sign, perm, z_tol)
                .or_else(|| layer_translation_z(unwrapped.as_deref()?, sign, perm, z_tol))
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
    let mean = heights.iter().sum::<f64>() / heights.len() as f64;
    let tz = f64::from(1 - sign) * mean;
    heights
        .iter()
        .enumerate()
        .all(|(i, &z)| (heights[permutation.apply(i)] - f64::from(sign) * z - tz).abs() <= z_tol)
        .then_some(tz)
}

/// Unwrap a slab split by a vacuum gap wider than half a repeat. Move the
/// smaller group of sites so the mirror plane stays in its input image.
fn unwrap_across_vacuum(heights: &[f64]) -> Option<Vec<f64>> {
    let (min, max) = heights.iter().copied().minmax().into_option()?;
    if max - min <= 0.5 || max - min >= 1.0 {
        return None;
    }
    let mut sites: Vec<_> = (0..heights.len()).collect();
    sites.sort_unstable_by(|&i, &j| heights[i].total_cmp(&heights[j]));
    let gap = sites
        .windows(2)
        .position(|w| heights[w[1]] - heights[w[0]] > 0.5)?;
    let (lower, upper) = sites.split_at(gap + 1);
    let (sites, shift) = if lower.len() < upper.len() {
        (lower, 1.)
    } else {
        (upper, -1.)
    };
    let mut unwrapped = heights.to_vec();
    for &i in sites {
        unwrapped[i] += shift;
    }
    Some(unwrapped)
}
