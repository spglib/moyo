# Change Log

All notable changes to this project will be documented in this file.
Entries are grouped by workspace crate (`moyo`, `moyopy`, `moyoc`, `moyo-wasm`).
This project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Unlisted patch versions (e.g. v0.7.1, v0.7.3, v0.7.6, v0.7.7) contain only dependency or build updates with no user-visible changes.

## v0.23.0 - 2026-12-27

### moyo

- Correct the time-reversal assignments in the standard BNS setting for UNI 101, 178, 235, 256, 265, 280, 319, 324, and 329 ([spglib#658](https://github.com/spglib/spglib/issues/658)).
- Fix layer symmetry search admitting a false reflection when distinct species are half a cell height apart, causing Wyckoff assignment to fail. Report the full out-of-plane translation for genuine layer symmetries.
- Speed up periodic neighbor searches by avoiding a heap allocation for spatial bins containing a single entry.
- Fix `integral_normalizer` panicking when the generator list is empty, as it is for P1 (#566).
- Fix space- and layer-group identification accepting a NaN `epsilon` or a NaN or infinite translation. Such input now gives the identification error instead of a group type (#566).
- Return `UnknownHallNumberError` instead of panicking when `Setting::HallNumber` or `LayerSetting::HallNumber` holds a Hall number that does not exist (#561).
- Return an error when deserializing a `Cell` or `MagneticCell` whose positions, atomic numbers, or magnetic moments differ in length (#562).
- Return an error instead of panicking when a group is identified from a matrix whose trace and determinant match no crystallographic rotation. `integral_normalizer` returns an empty list for such input (#564).
- Return an error instead of panicking when a magnetic space group is identified from no operations or only from time-reversed ones (#565).
- Return an error instead of panicking when a dataset is constructed from a cell without atoms or with a volume that underflows to zero (#567).
- Speed up `enumerate_klassengleiche_subgroups` and `enumerate_klassengleiche_subgroups_by_index` by building the subgroups directly instead of filtering all subgroups of the affine quotient. For example, enumerating those of Fm-3m by index 8 went from 60 s to 0.03 s in a release build (#573).

### moyopy

- Use ty to check the Python package and type stubs in CI and through `just py-check`.
- Make the documentation sidebar's API Reference section link to the API overview page while keeping the layer-group and magnetic-space-group pages nested beneath it.
- Raise a `ValueError` that points to `from_disordered_structure` when `from_structure` of `MoyoAdapter` or `MoyoNonCollinearMagneticAdapter` is given a pymatgen `DummySpecies`, and warn when it treats species of the same element, such as Fe2+ and Fe3+, as identical (#572).
- Publish provenance attestations for the distributions on PyPI (#556).

## v0.22.3 - 2026-11-29

### moyo

- Fix `Setting::HallNumber` rejecting 136 of the 530 Hall numbers with `SpaceGroupTypeIdentificationError`, even for a structure given in that setting. Monoclinic settings with unique axis a or c or a non-default cell choice, and A- or B-centered orthorhombic settings, are now identified (#530, #534).
- Fix `Lattice::niggli_reduce` returning `NiggliReductionError` for a lattice given in a heavily sheared basis, where rounding errors in the transformed basis kept the reduction from converging. The basis is now computed with a compensated product (#532, #536).
- Fix `SNF` returning a diagonal that is not a divisor chain, such as (2, 5, 0) instead of the Smith normal form (1, 10, 0) (#533, #538).
- Fix `i32` overflow during the elimination in `SNF`, which panicked in debug builds and silently returned a wrong result in release builds for some 4x4 matrices with single-digit entries. `SNF::new` now panics with an explicit message when an entry of the transformation matrices does not fit in `i32` (#533, #539).
- Fix `std_mag_cell` and `prim_std_mag_cell` of `MoyoMagneticDataset` not being in the UNI setting for some triclinic, monoclinic, and orthorhombic magnetic space groups, depending on the axis lengths. Both cells now always have the symmetry of `magnetic_operations_from_uni_number(uni_number, primitive)`. For the triclinic type-IV groups (UNI 3 and 7), whose anti-translation is `c/2`, the cell is the one with the minimum `a + b + c` under this constraint instead of the Niggli-reduced cell when the two differ (#531, #541).

## v0.22.2 - 2026-11-25

### moyopy

- Release the Python GIL during bulk, layer, collinear magnetic, and non-collinear magnetic dataset searches so Python threads can run independent searches concurrently (#525).

## v0.22.1 - 2026-11-24

### moyo

- Speed up symmetry searches for cells with many point-group operations by avoiding redundant site-permutation compositions during group closure.
- Speed up primitive symmetry searches with many candidate translations by computing translated positions only until a candidate fails and reducing correspondence allocations.
- Speed up symmetry searches for high-symmetry cells by reducing rotation hashing and traversal overhead.
- Speed up primitive symmetry searches with many rejected candidates by reusing correspondence buffers.
- Speed up symmetry searches that encounter the same primitive rotations by caching point-group identifications per thread (#522).
- Prevent Bravais-group searches from hanging when the tolerance admits lattice rotations that are not closed under multiplication. Symmetry searches can retry with tighter tolerances (#519, #523).

## v0.22.0 - 2026-10-30

### moyo

- Fix periodic neighbor searches near cell boundaries by using per-axis padding based on reciprocal-plane spacing. This prevents missed translations and symmetry operations in elongated and skewed cells (#499, #500).
- Reject incomplete translation sets whose orbit sizes disagree with the number of retained translations. Ordinary, layer, and magnetic primitive-cell searches now retry with adjusted tolerances instead of returning inconsistent cell volumes and site mappings (#499, #501).
- Reject site correspondences that map multiple source sites to the same destination, preventing invalid permutations during symmetry searches (#499, #502).

### moyopy

- Drop Python 3.10 support. Require Python 3.11 or later and build wheels with the Python 3.11 stable ABI. Use `typing.Self` and remove the direct `typing-extensions` dependency (#487).

## v0.21.0 - 2026-09-28

### moyo

- Distinguish proper (determinant +1) affine basis changes with `ProperUnimodularTransformation` from general (determinant +/-1) `UnimodularTransformation`. Bulk integral normalizers and orientation-preserving setting corrections now return the proper type. Read the general type's immutable linear part and origin shift through `linear()` and `origin_shift()`; constructors validate and invert the linear part using exact integer arithmetic.
- Return right-handed bases from 3D Niggli, Delaunay, and Minkowski reductions, including already-reduced left-handed input. The unimodular transformation now has determinant -1 for left-handed input, preserving the lattice and absolute volume (#473).
- Support orientation-reversing affine coordinate transformations with multiplicity given by the absolute determinant. Bulk primitive search consequently uses right-handed bases, and left-handed inputs produce right-handed standardized cells with signed input-to-standardized transformations.
- Fix the returned transformations in lattice-aware point-, space-, magnetic-space-, and layer-group identification by composing reduction and database matching in input-to-database order, including the origin shift (#473).
- Compose triclinic and oblique-layer standardization reductions after the identified coordinate transformation. Preserve the input-basis origin shift during layer reduction (#473).
- Verify Euclidean normalizer covariance under passive rebasing, including discrete and continuous translations and `preserve_chirality` for either input handedness (#473).
- State the right-handed bulk standardized-cell and signed-transformation contracts in the public dataset fields (#473).

### moyopy

- Make `niggli_reduce`, `delaunay_reduce`, and `minkowski_reduce` return right-handed bases for either input handedness. Reduction predicates continue to test geometric conditions independently of handedness (#473).
- Document the handedness and input-to-database transformation contracts of lattice-aware identification, including the right-handed reference convention when `basis` is omitted. Add end-to-end regression coverage of all 11 enantiomorphic pairs, centered cells, and supercells without an external symmetry-library dependency (#473).
- Cover passive rebasing of magnetic datasets for construct types I–IV, collinear/noncollinear and polar/axial moments, centered cells, and supercells. Regressions check priming, standardized cells, signed transformations, moments, and site mappings without an external symmetry-library dependency (#473).
- Validate exact and perturbed rutile/rocksalt cells under passive rebasing, including Wyckoff coordinates, refinement, centering, and site mappings. Align runtime docstrings, type stubs, and migration guidance with the bulk handedness contract (#473).

### moyoc

- Document right-handed ordinary/magnetic standardized cells and signed coordinate transformations. Check enantiomorphic identification and transformation geometry across the C interface for both input handednesses and Cartesian orientation options (#473).

### moyo-wasm

- Document standardized-cell handedness and column-major matrix storage. Verify passive rebasing and physical mirrors through `analyze_cell`, including returned coordinate transformations (#473).

## v0.20.0 - 2026-09-26

### moyo

- Preserve lattice volume in Delaunay reduction when the three shortest candidate vectors are coplanar, as can occur for elongated cells (#470).
- Return symmetry-refined lattices in the conventional and primitive standardized cells for space-group and magnetic datasets. Previously, the returned lattices retained the input distortion. Lattice refinement now applies for either value of `rotate_basis`; setting it to `false` omits the rigid Cartesian rotation while retaining the symmetric stretch (#461).
- Use the refined lattice when symmetrizing magnetic moments, and apply only the rigid rotation to the moments before averaging (#461).
- Refine atomic positions under anti-translations in type-IV magnetic datasets. Previously, averaging over only the unitary subgroup could leave anti-translation partners displaced in both standardized magnetic cells.
- Apply origin shifts when transforming cells, keeping conventional standardized magnetic cells consistent with their primitive counterparts and returned transformation fields.
- Extend the `MoyoDataset` warning about omitted operations to explain that `orbits` uses primitive-cell symmetry and may differ from spglib's `equivalent_atoms`.

### moyopy

- Expose `niggli_reduce`, `delaunay_reduce`, and `minkowski_reduce`, returning the reduced row-wise basis and integer transformation matrix (#469, fixes #452).
- Add `is_niggli_reduced` and `is_minkowski_reduced` predicates (#469).

## v0.19.0 - 2026-09-19

### moyo

- Fix singular or lattice-incompatible rotations in dataset operations for anisotropic and skew supercells. Transformed rotations are checked for integrality in the input-cell basis before acceptance (#446, fixes #445, thanks to @jevandezande).
- Omit symmetry operations incompatible with the input-cell lattice and log one warning per dataset when any are omitted. This also applies to magnetic and layer datasets (#446, #448).
- Suppress intermediate magnetic candidate warnings, avoiding duplicate warnings and warnings when the final magnetic dataset has no omitted operations (#448).

### moyopy

- Forward the warning about omitted incompatible operations to Python's `logging` system at `WARNING` level. Dataset construction succeeds and returns only compatible operations (#446).

## v0.18.0 - 2026-09-01

### moyo

- Fix `O(N^4)` scaling of `HNF::new` in the number of columns `N`. The transformation matrix was accumulated by multiplying in a dense `N x N` elementary matrix per column operation; the operations are now applied to it in place, as `SNF::new` already did. `N` is the number of pure lattice translations in `PrimitiveCell::new`, so perfect supercells were pathological: a 4x4x4 rocksalt supercell (512 atoms, 256 translations) took 1.05 s and now takes 3.9 ms, faster than spglib across the tested range (#436, thanks to @t-reents)

## v0.17.0 - 2026-08-30

### moyo

- Derive the primitive standardized cell from the conventional one so that `A_std = A_prim Q` holds with the fixed primitive-to-conventional matrix `Q` of the centering, as documented. Previously the conventional-cell correction for monoclinic and orthorhombic systems was applied on the conventional side only, so `prim_std_cell` was not `std_cell` transformed by `Q^-1` (#431)
- Fix orthorhombic standardized cells not being sorted `a <= b <= c` for `F`-centered lattices and for settings whose axis permutation needs an origin shift (e.g. the `a <-> b` swap of `Imma`). The centering check now compares the centering translations as a set, and a candidate change of basis is admitted when it maps the space group onto itself up to an origin shift solved by `match_origin_shift`, i.e. when it is an element of the affine normalizer (#428)
- Wyckoff letters can change where the chosen standardized cell needs an origin shift (e.g. `4a` -> `4d` in `C2/c`), matching spglib (#428)
- Fix monoclinic standardized cells (mC in particular) coming out with `beta` close to 180 deg, e.g. `a' = 2c - a` with `beta` = 172 deg where the reduced setting has `beta` = 91.6 deg (#370). The candidate changes of basis are now built from the Delaunay-reduced triple of the plane perpendicular to the unique axis instead of a bounded `[-1, 1]` brute force, so `90 <= beta <= 120` deg, and ties are broken by the lexicographically shortest `(a, b, c)`, giving `a <= c` where the setting allows the `a <-> c` swap. The 60 seekpath band-path structures now give the same standardized and primitive cells as spglib with `Setting::Spglib` (#427)

## v0.16.0 - 2026-08-23

### moyo

- Add `enumerate_translationengleiche_subgroups` and embedded subgroup/conjugacy result types for Translationengleiche subgroup enumeration from primitive space-group operations.
- Add `enumerate_klassengleiche_subgroups` and `enumerate_klassengleiche_subgroups_by_index` for enumerating embedded Klassengleiche subgroups through finite affine quotients.

### moyopy

- Add the `enumerate_translationengleiche_subgroups` Python binding and expose embedded operations, parent-operation mappings, conjugacy witnesses, normalizer actions, Translationengleiche index, and subgroup depth.
- Add Python bindings for Klassengleiche subgroup enumeration by translation sublattice or index, including subgroup- and parent-basis operations, conjugacy witnesses, and normalizer actions.

## v0.15.0 - 2026-07-13

### moyo

- Fix swapped arithmetic crystal class numbers 56 and 57 for space groups 187-190: `-6m2P` is No. 56 and `-62mP` is No. 57 per International Tables for Crystallography, Volume C (2004), Table 1.4.2.1. The symbols reported for these space groups were already correct; only the numbers exposed via `MoyoDataset` and `moyopy.SpaceGroupType.arithmetic_number` change. Same fix as spglib/spglib#632 (#398)

## v0.14.0 - 2026-07-04

### moyo

- Replace the kiddo `ImmutableKdTree` behind the periodic nearest-neighbor search (`PeriodicKdTree`, now `PeriodicNeighborSearch`) with a safe uniform bin-grid implementation. This removes the only unsafe-heavy code in the symmetry-search call path, suspected of heap corruption crashes in long magnetic symmetry search runs, and avoids kiddo v5's known incorrect-results bug in best-n queries (sdd/kiddo#258). The grid breaks even with the kd-tree around 27 atoms and is 2.5-6x faster from 64 atoms up (#390)

## v0.13.0 - 2026-06-28

### moyo

- Order the basis vectors of orthorhombic standardized cells as `a <= b <= c` as much as possible. The axis permutation is chosen among the six candidates that preserve the symmetry operation matrices (as a set) and the centering, deriving seekpath's "number of distinct projections" directly from the operations instead of a hardcoded per-space-group table. This automatically respects the side-face-centered exception (only `a <= b` for `C`/`A`-centered cells) (#378)
- Fix `standardize_monoclinic_conv_cell` returning an acute angle between the `a` and `c` axes of the standardized monoclinic conventional cell. The acute angle and its non-acute supplement scored equally under the skewness metric, so the tie-break could pick the acute one; ties are now broken in favor of the non-acute angle required by the ITA convention (#377)

## v0.12.0 - 2026-06-13

### moyoc

- Redesign the C API: rename the entry points to `moyo_dataset_new`/`moyo_dataset_free`, add `moyo_version()`, and use `int32_t` counts/index arrays and `const double (*)[3]` array parameters (#354)
- Build and package moyoc with CMake and [corrosion](https://github.com/corrosion-rs/corrosion): consume the `moyo::moyoc` target via `FetchContent`, generate `moyoc.h` at build time, and `cmake --install` an include/lib layout for non-CMake users (#354)
- Add magnetic dataset API: `moyo_collinear_magnetic_dataset_new` and `moyo_noncollinear_magnetic_dataset_new` (#355)
- Add layer dataset API: `moyo_layer_dataset_new` (#356)
- Add database operation generators: `moyo_operations_from_number`, `moyo_operations_from_layer_number`, and `moyo_magnetic_operations_from_uni_number` (#357)
- Add group-type metadata lookups: `moyo_hall_symbol_entry_new`, `moyo_layer_hall_symbol_entry_new`, `moyo_space_group_type_new`, `moyo_layer_group_type_new`, and `moyo_magnetic_space_group_type_new` (#358)
- Add a Fortran interface wrapping the complete C API, exposed as the optional `moyo::moyof` CMake target (`-DMOYOC_BUILD_FORTRAN=ON`) (#359)
- Add group identification from primitive symmetry operations: `moyo_point_group_new`, `moyo_space_group_new`, `moyo_layer_group_new`, and `moyo_magnetic_space_group_new`, mirrored in the Fortran interface (#360)
- Publish the Doxygen-generated C API reference at <https://spglib.github.io/moyo/c/> (#363)

## v0.11.0 - 2026-06-09

### moyo

- Add `iter_wyckoff_positions_from_hall_number` and make `WyckoffPosition` public in `moyo::data` to allow looking up all Wyckoff positions of a space group by Hall number without analyzing a structure
- Add `iter_layer_wyckoff_positions_from_hall_number` and make `LayerWyckoffPosition` public in `moyo::data` to allow looking up all Wyckoff positions of a layer group by Hall number without analyzing a structure
- Add `MoyoDataset::normalizer_wyckoff_positions` (returning `NormalizerWyckoffPositions`) and `Normalizer::operations` to analyze the Euclidean normalizer's action on the Wyckoff sequence of the standardized cell, returning the stabilizer of the sequence and coset representatives of the distinct sequences for building a canonical Wyckoff sequence (#351)

### moyopy

- Add `MoyoDataset.normalizer_wyckoff_positions` binding (returning `NormalizerWyckoffPositions`) and expose the `WyckoffPosition` type, wrapping the Euclidean normalizer's action on the Wyckoff sequence of the standardized cell (#352)

### moyo-wasm

- Add `wyckoff_positions` data-access wrapper (and `MoyoWyckoffPosition` type) returning the Wyckoff positions of a space group for the given Hall number
- Add `hall_symbol_entries_from_number` data-access wrapper returning every Hall-symbol entry (setting) of an ITA space-group number
- Add `layer_wyckoff_positions` data-access wrapper (and `MoyoLayerWyckoffPosition` type) returning the Wyckoff positions of a layer group for the given Hall number
- Add `layer_hall_symbol_entries_from_number` data-access wrapper returning every Hall-symbol entry (setting) of a layer-group number

## v0.10.0 - 2026-05-24

### moyo

- Add Euclidean normalizer of space groups: `Normalizer` type and `MoyoDataset::euclidean_normalizer` (#326)
- Expose `operations_from_number`, `operations_from_layer_number`, and `magnetic_operations_from_uni_number` from `moyo::data` so all bindings can reuse them
- Wrap layer-group symmetry search in an iterative tolerance-retry loop (`iterative_layer_symmetry_search`), recovering from `TooLargeToleranceError` raised inside `LayerPrimitiveCell::new` / `LayerPrimitiveSymmetrySearch::new` instead of propagating immediately (#337)
- Fix `WyckoffPositionAssignmentError` for oblique layer groups (LG 5, 7) in near-square cells: the in-plane Minkowski reduction during standardization could rotate a glide off the canonical direction. The reduction is now applied only when it normalizes the canonical operation set, and its origin shift is composed correctly

### moyo-wasm

- Add data-access wrappers for space groups: `operations_from_number`, `hall_symbol_entry`, `space_group_type`, `arithmetic_crystal_class`
- Add data-access wrappers for layer groups: `operations_from_layer_number`, `layer_hall_symbol_entry`, `layer_group_type`, `layer_arithmetic_crystal_class`
- Add data-access wrappers for magnetic space groups: `magnetic_operations_from_uni_number`, `magnetic_hall_symbol_entry`, `magnetic_space_group_type`

## v0.9.0 - 2026-05-09

### moyo

- Add layer-group identification pipeline: `LayerGroup`, `LayerHallSymbol`, `LayerSetting`, and `MoyoLayerDataset` public API (#303, #304, #305, #306, #308)
- Add `LayerGroup::from_lattice` for in-plane lattice reduction (#318)

### moyopy

- Mark Development Status as Beta (#302)
- Add `MoyoLayerDataset` and `LayerSetting` bindings (#310)
- Add `LayerGroupType` bindings and `operations_from_layer_number` (#317)
- Add `LayerGroup` binding for layer-group identification (#318)

## v0.8.0 - 2026-05-01

### moyo

- Add `hall_symbol()` and `arithmetic_crystal_class()` to `MoyoDataset` (#272)
- Fix panic in `MoyoMagneticDataset::new` when the magnetic operation set is not closed; return `MoyoError::TooLargeToleranceError` instead (#295)

### moyopy

- Add Python binding for `integral_normalizer` (#256)

## v0.7.8 - 2026-03-03

### moyopy

- Add Python 3.14 support (#247)

## v0.7.5 - 2026-02-07

### moyo

- Make `std_cell` idempotent (#235)

## v0.7.4 - 2025-12-26

### moyo

- Fix symmetrization for P-1 (#206)

## v0.7.2 - 2025-11-17

### moyo

- Fix handedness in `std_rotation_matrix` (#194)

## v0.7.0 - 2025-10-25

### moyo

- Change default setting into ITA's standard (#178)
- Add flag to rotate basis in standardization (#180)

### moyopy

- Drop Python 3.9 and support Python 3.13 (#177)
