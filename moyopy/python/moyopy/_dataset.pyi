from typing import Any, Self

from moyopy._base import (
    Cell,
    CollinearMagneticCell,
    MagneticOperations,
    NonCollinearMagneticCell,
    Operations,
    UnimodularTransformation,
)
from moyopy._data import (
    LayerSetting,
    Setting,
    WyckoffPosition,
)

class MoyoDataset:
    """A dataset containing symmetry information of the input crystal structure.

    See the [returned-cell specification](https://spglib.github.io/moyo/standardization/#returned-cell-specification)
    for the geometry and symmetry of the standardized cells.
    Both the lattice and atomic positions are refined for either value of ``rotate_basis``.
    """
    def __init__(
        self,
        cell: Cell,
        *,
        symprec: float = 1e-4,
        angle_tolerance: float | None = None,
        setting: Setting | None = None,
        rotate_basis: bool = True,
    ):
        """
        Parameters
        ----------
        cell: Cell
            Input crystal structure.
        symprec: float
            Symmetry search tolerance in the unit of cell.basis.
        angle_tolerance: float | None
            Symmetry search tolerance in the unit of radians.
        setting: Setting | None
            Preference for the setting of the space group.
        rotate_basis: bool
            Whether to apply the canonical Cartesian orientation to the refined lattice.
            Lattice and positions are refined for either value.
        """
    # Space-group type
    @property
    def number(self) -> int:
        """Space group number."""
    @property
    def hall_number(self) -> int:
        """Hall symbol number."""
    # Symmetry operations in the input cell
    @property
    def operations(self) -> Operations:
        """Symmetry operations in the input cell."""
    # Site symmetry
    @property
    def orbits(self) -> list[int]:
        """Spglib's ``crystallographic_orbits`` not ``equivalent_atoms``.

        The ``i``-th atom in the input cell is equivalent to the ``orbits[i]``-th atom in the
        **input** cell. For example, ``orbits=[0, 0, 2, 2, 2, 2]`` means the first two atoms
        are equivalent and the last four atoms are equivalent to each other.
        """
    @property
    def wyckoffs(self) -> list[str]:
        """Wyckoff letters for each site in the input cell."""
    @property
    def site_symmetry_symbols(self) -> list[str]:
        """Site symmetry symbols for each site in the input cell.

        The orientation of the site symmetry is w.r.t. the standardized cell.
        """
    # Standardized cell
    @property
    def std_cell(self) -> Cell:
        """Standardized cell.

        Its basis is right-handed for either input handedness and either ``rotate_basis`` value.

        The selected coordinate system, before lattice and position refinement, is::

            basis_selected = cell.basis.T @ std_linear
            x_selected = np.linalg.inv(std_linear) @ (x_input - std_origin_shift)

        Both the lattice and positions are then refined to the detected symmetry.
        See the [returned-cell specification](https://spglib.github.io/moyo/standardization/#returned-cell-specification)
        for refinement and Cartesian orientation.
        """
    @property
    def std_linear(self) -> list[list[float]]:
        """Linear part of the transformation from the input cell to ``std_cell``.

        Its determinant has the same sign as the input basis determinant.
        """
    @property
    def std_origin_shift(self) -> list[float]:
        """Origin shift of the transformation from the input cell to ``std_cell``."""
    @property
    def std_rotation_matrix(self) -> list[list[float]]:
        """Proper Cartesian rotation applied after lattice refinement.

        Identity when ``rotate_basis`` is false; it does not encode the lattice stretch.
        """
    @property
    def pearson_symbol(self) -> str:
        """Pearson symbol for standardized cell."""
    # Primitive standardized cell
    @property
    def prim_std_cell(self) -> Cell:
        """Primitive standardized cell.

        Its basis is right-handed for either input handedness and either ``rotate_basis`` value.

        Uses ``prim_std_linear`` and ``prim_std_origin_shift`` with the same
        pre-refinement coordinate convention as ``std_cell``.
        """
    @property
    def prim_std_linear(self) -> list[list[float]]:
        """Linear part of the transformation from the input cell to ``prim_std_cell``.

        Its determinant has the same sign as the input basis determinant.
        """
    @property
    def prim_std_origin_shift(self) -> list[float]:
        """Origin shift of the transformation from the input cell to ``prim_std_cell``."""
    @property
    def mapping_std_prim(self) -> list[int]:
        """Mapping sites in the input cell to those in the primitive standardized cell.

        The ``i``-th atom in the input cell is mapped to the ``mapping_to_std_prim[i]``-th atom
        in the primitive standardized cell.
        """
    # Final parameters
    @property
    def symprec(self) -> float:
        """Actually used ``symprec`` in iterative symmetry search."""
    @property
    def angle_tolerance(self) -> float | None:
        """Actually used ``angle_tolerance`` in iterative symmetry search."""
    # Euclidean normalizer
    def normalizer_wyckoff_positions(
        self,
        *,
        preserve_chirality: bool = False,
        primitive: bool = False,
    ) -> NormalizerWyckoffPositions:
        """Wyckoff positions of the standardized cell under the action of the
        Euclidean normalizer, decomposed into the stabilizer of the Wyckoff
        sequence and coset representatives of the distinct sequences.

        Parameters
        ----------
        preserve_chirality: bool
            If ``True``, restrict to the chirality-preserving subgroup of the
            Euclidean normalizer.
        primitive: bool
            If ``True``, the returned operations are expressed in the primitive
            standardized basis; otherwise they are expressed in the conventional
            standardized basis, in which they act directly on ``std_cell``.
        """
    # Serialization and deserialization
    def serialize_json(self) -> str:
        """Serialize an object to a JSON string."""
    @classmethod
    def deserialize_json(cls, json_str: str) -> Self:
        """Deserialize an object from a JSON string."""
    def as_dict(self) -> dict[str, Any]:
        """Convert an object to a dictionary."""
    @classmethod
    def from_dict(cls, obj: dict[str, Any]) -> Self:
        """Create an object from a dictionary."""

class NormalizerWyckoffPositions:
    """Wyckoff positions of a standardized cell under the Euclidean normalizer's
    action, returned by :meth:`MoyoDataset.normalizer_wyckoff_positions`.

    The (finite, modulo lattice translations) normalizer group acts on the
    Wyckoff sequence -- the per-atom list of Wyckoff positions of the
    standardized cell. This object decomposes that action relative to the
    identity sequence ``wyckoffs``: ``stabilizer`` is the subgroup of normalizer
    operations that leave the sequence unchanged, and ``coset_representatives``
    contains one operation per distinct sequence, so
    ``len(stabilizer) * len(coset_representatives)`` equals the number of
    normalizer operations.
    """
    @property
    def wyckoffs(self) -> list[WyckoffPosition]:
        """Wyckoff positions of the standardized cell in the identity setting
        (this dataset's own setting), one per atom in ``std_cell`` order. Equal
        to ``coset_representatives[0][1]``."""
    @property
    def stabilizer(self) -> list[UnimodularTransformation]:
        """Normalizer operations that fix ``wyckoffs``, expressed in the basis
        selected by the ``primitive`` flag."""
    @property
    def coset_representatives(
        self,
    ) -> list[tuple[UnimodularTransformation, list[WyckoffPosition]]]:
        """Coset representatives of the normalizer modulo the stabilizer (same
        basis as ``stabilizer``), each paired with the distinct Wyckoff sequence
        it produces. The first entry is the identity paired with ``wyckoffs``."""

class MoyoCollinearMagneticDataset:
    """A dataset containing magnetic symmetry information of the input collinear magnetic
    structure."""
    def __init__(
        self,
        magnetic_cell: CollinearMagneticCell,
        *,
        symprec: float = 1e-4,
        angle_tolerance: float | None = None,
        mag_symprec: float | None = None,
        is_axial: bool = False,
        rotate_basis: bool = True,
    ):
        """
        Parameters
        ----------
        magnetic_cell: CollinearMagneticCell
            Input collinear magnetic structure.
        symprec: float
            Symmetry search tolerance in the unit of magnetic_cell.basis.
        angle_tolerance: float | None
            Symmetry search tolerance in the unit of radians.
        mag_symprec: float | None
            Symmetry search tolerance in the unit of magnetic moments.
        is_axial: bool
            Whether the magnetic moments are axial on improper operations.
        rotate_basis: bool
            Whether to apply the canonical Cartesian orientation to the refined lattice.
            Lattice, positions, and magnetic moments are refined for either value.
        """
    # Magnetic space-group type
    @property
    def uni_number(self) -> int:
        """UNI number for magnetic space-group type."""
    # Magnetic symmetry operations in the input cell
    @property
    def magnetic_operations(self) -> MagneticOperations:
        """Magnetic symmetry operations in the input cell."""
    # Site symmetry
    @property
    def orbits(self) -> list[int]:
        """The ``i``-th atom in the input magnetic cell is equivalent to the ``orbits[i]``-th
        atom in the **input** magnetic cell. For example, ``orbits=[0, 0, 2, 2, 2, 2]`` means
        the first two atoms are equivalent and the last four atoms are equivalent to each other.
        """
    # Standardized magnetic cell
    @property
    def std_mag_cell(self) -> CollinearMagneticCell:
        """Standardized magnetic cell.

        Its basis is right-handed for either input handedness and either ``rotate_basis`` value.

        It is in the UNI setting of ``uni_number``: it has the symmetry of
        ``magnetic_operations_from_uni_number(uni_number, primitive=False)``.

        Uses the same pre-refinement coordinate convention as ``MoyoDataset.std_cell``.
        Magnetic moments are rotated by ``std_rotation_matrix``, then averaged under
        the magnetic group using the refined lattice. Lattice stretch is not applied
        to magnetic moments. Passive basis changes leave Cartesian magnetic moments unchanged.
        """
    @property
    def std_linear(self) -> list[list[float]]:
        """Linear part of the transformation from the input magnetic cell to ``std_mag_cell``.

        Its determinant has the same sign as the input basis determinant.
        """
    @property
    def std_origin_shift(self) -> list[float]:
        """Origin shift of the transformation from the input magnetic cell to ``std_mag_cell``."""
    @property
    def std_rotation_matrix(self) -> list[list[float]]:
        """Proper Cartesian rotation applied to the refined lattice and magnetic moments.

        Identity when ``rotate_basis`` is false; it does not encode the lattice stretch.
        """
    # Primitive standardized magnetic cell
    @property
    def prim_std_mag_cell(self) -> CollinearMagneticCell:
        """Primitive standardized magnetic cell.

        Its basis is right-handed for either input handedness and either ``rotate_basis`` value.

        It is in the primitive UNI setting of ``uni_number``: it has the symmetry of
        ``magnetic_operations_from_uni_number(uni_number, primitive=True)``.

        Uses ``prim_std_linear`` and ``prim_std_origin_shift`` with the same
        pre-refinement coordinate convention as ``std_mag_cell``.
        """
    @property
    def prim_std_linear(self) -> list[list[float]]:
        """Linear part of the transformation from the input magnetic cell to
        ``prim_std_mag_cell``.

        Its determinant has the same sign as the input basis determinant.
        """
    @property
    def prim_std_origin_shift(self) -> list[float]:
        """Origin shift of the transformation from the input magnetic cell to
        ``prim_std_mag_cell``.
        """
    @property
    def mapping_std_prim(self) -> list[int]:
        """Mapping sites in the input magnetic cell to those in the primitive standardized
        magnetic cell.

        The ``i``-th atom in the input magnetic cell is mapped to the
        ``mapping_to_std_prim[i]``-th atom in the primitive standardized magnetic cell.
        """
    # Final parameters
    @property
    def symprec(self) -> float:
        """Actually used ``symprec`` in iterative symmetry search."""
    @property
    def angle_tolerance(self) -> float | None:
        """Actually used ``angle_tolerance`` in iterative symmetry search."""
    @property
    def mag_symprec(self) -> float | None:
        """Actually used ``mag_symprec`` in iterative symmetry search."""
    # Serialization and deserialization
    def serialize_json(self) -> str:
        """Serialize an object to a JSON string."""
    @classmethod
    def deserialize_json(cls, json_str: str) -> Self:
        """Deserialize an object from a JSON string."""
    def as_dict(self) -> dict[str, Any]:
        """Convert an object to a dictionary."""
    @classmethod
    def from_dict(cls, obj: dict[str, Any]) -> Self:
        """Create an object from a dictionary."""

class MoyoLayerDataset:
    """A dataset containing layer-group symmetry information of the input crystal structure
    (a 2D-periodic system whose third basis vector is the aperiodic stacking direction)."""
    def __init__(
        self,
        cell: Cell,
        *,
        symprec: float = 1e-4,
        angle_tolerance: float | None = None,
        setting: LayerSetting | None = None,
        rotate_basis: bool = True,
    ):
        """
        Parameters
        ----------
        cell: Cell
            Input crystal structure. The third basis vector ``c`` must be the
            aperiodic stacking direction and perpendicular to ``a, b``;
            ``a, b`` must lie in the xy-plane.
        symprec: float
            Symmetry search tolerance in the unit of cell.basis.
        angle_tolerance: float | None
            Symmetry search tolerance in the unit of radians.
        setting: LayerSetting | None
            Preference for the Hall setting of the layer group.
        rotate_basis: bool
            Whether to rotate the basis vectors of the input cell to those of the
            standardized cell.
        """
    # Layer-group type
    @property
    def number(self) -> int:
        """Layer group number (1 - 80)."""
    @property
    def hall_number(self) -> int:
        """Layer Hall symbol number (1 - 116)."""
    # Symmetry operations in the input cell
    @property
    def operations(self) -> Operations:
        """Layer-group operations in the input cell."""
    # Site symmetry
    @property
    def orbits(self) -> list[int]:
        """The ``i``-th atom in the input cell is equivalent to the ``orbits[i]``-th atom in the
        **input** cell."""
    @property
    def wyckoffs(self) -> list[str]:
        """Wyckoff letters for each site in the input cell."""
    @property
    def site_symmetry_symbols(self) -> list[str]:
        """Site symmetry symbols for each site in the input cell.

        The orientation of the site symmetry is w.r.t. the standardized cell.
        """
    # Standardized layer cell
    @property
    def std_cell(self) -> Cell:
        """Conventional standardized layer cell.

        The input cell is related to the standardized cell by
        ``(std_linear, std_origin_shift)`` and ``std_rotation_matrix``::

            std_cell.basis.T = std_rotation_matrix @ cell.basis.T @ std_linear
            x_std = np.linalg.inv(std_linear) @ (x_input - std_origin_shift)
        """
    @property
    def std_linear(self) -> list[list[float]]:
        """Linear part of transformation from the input cell to the standardized layer cell."""
    @property
    def std_origin_shift(self) -> list[float]:
        """Origin shift of transformation from the input cell to the standardized layer cell."""
    @property
    def std_rotation_matrix(self) -> list[list[float]]:
        """Rigid rotation (orthogonal matrix) applied to the lattice basis."""
    @property
    def pearson_symbol(self) -> str:
        """Pearson symbol for the standardized layer cell."""
    # Primitive standardized layer cell
    @property
    def prim_std_cell(self) -> Cell:
        """Primitive standardized layer cell."""
    @property
    def prim_std_linear(self) -> list[list[float]]:
        """Linear part of transformation from the input cell to the primitive standardized layer
        cell."""
    @property
    def prim_std_origin_shift(self) -> list[float]:
        """Origin shift of transformation from the input cell to the primitive standardized layer
        cell."""
    @property
    def mapping_std_prim(self) -> list[int]:
        """Mapping sites in the input cell to those in the primitive standardized layer cell."""
    # Final parameters
    @property
    def symprec(self) -> float:
        """Actually used ``symprec`` in the symmetry search."""
    @property
    def angle_tolerance(self) -> float | None:
        """Actually used ``angle_tolerance`` in the symmetry search."""
    # Serialization and deserialization
    def serialize_json(self) -> str:
        """Serialize an object to a JSON string."""
    @classmethod
    def deserialize_json(cls, json_str: str) -> Self:
        """Deserialize an object from a JSON string."""
    def as_dict(self) -> dict[str, Any]:
        """Convert an object to a dictionary."""
    @classmethod
    def from_dict(cls, obj: dict[str, Any]) -> Self:
        """Create an object from a dictionary."""

class MoyoNonCollinearMagneticDataset:
    """A dataset containing magnetic symmetry information of the input non-collinear magnetic
    structure."""
    def __init__(
        self,
        magnetic_cell: NonCollinearMagneticCell,
        *,
        symprec: float = 1e-4,
        angle_tolerance: float | None = None,
        mag_symprec: float | None = None,
        is_axial: bool = True,
        rotate_basis: bool = True,
    ):
        """
        Parameters
        ----------
        magnetic_cell: NonCollinearMagneticCell
            Input non-collinear magnetic structure.
        symprec: float
            Symmetry search tolerance in the unit of magnetic_cell.basis.
        angle_tolerance: float | None
            Symmetry search tolerance in the unit of radians.
        mag_symprec: float | None
            Symmetry search tolerance in the unit of magnetic moments.
        is_axial: bool
            Whether the magnetic moments are axial on improper operations.
        rotate_basis: bool
            Whether to apply the canonical Cartesian orientation to the refined lattice.
            Lattice, positions, and magnetic moments are refined for either value.
        """
    # Magnetic space-group type
    @property
    def uni_number(self) -> int:
        """UNI number for magnetic space-group type."""
    # Magnetic symmetry operations in the input cell
    @property
    def magnetic_operations(self) -> MagneticOperations:
        """Magnetic symmetry operations in the input cell."""
    # Site symmetry
    @property
    def orbits(self) -> list[int]:
        """The ``i``-th atom in the input magnetic cell is equivalent to the ``orbits[i]``-th
        atom in the **input** magnetic cell. For example, ``orbits=[0, 0, 2, 2, 2, 2]`` means
        the first two atoms are equivalent and the last four atoms are equivalent to each other.
        """
    # Standardized magnetic cell
    @property
    def std_mag_cell(self) -> NonCollinearMagneticCell:
        """Standardized magnetic cell.

        Its basis is right-handed for either input handedness and either ``rotate_basis`` value.

        It is in the UNI setting of ``uni_number``: it has the symmetry of
        ``magnetic_operations_from_uni_number(uni_number, primitive=False)``.

        Uses the same pre-refinement coordinate convention as ``MoyoDataset.std_cell``.
        Magnetic moments are rotated by ``std_rotation_matrix``, then averaged under
        the magnetic group using the refined lattice. Lattice stretch is not applied
        to magnetic moments. Passive basis changes leave Cartesian magnetic moments unchanged.
        """
    @property
    def std_linear(self) -> list[list[float]]:
        """Linear part of the transformation from the input magnetic cell to ``std_mag_cell``.

        Its determinant has the same sign as the input basis determinant.
        """
    @property
    def std_origin_shift(self) -> list[float]:
        """Origin shift of the transformation from the input magnetic cell to ``std_mag_cell``."""
    @property
    def std_rotation_matrix(self) -> list[list[float]]:
        """Proper Cartesian rotation applied to the refined lattice and magnetic moments.

        Identity when ``rotate_basis`` is false; it does not encode the lattice stretch.
        """
    # Primitive standardized magnetic cell
    @property
    def prim_std_mag_cell(self) -> NonCollinearMagneticCell:
        """Primitive standardized magnetic cell.

        Its basis is right-handed for either input handedness and either ``rotate_basis`` value.

        It is in the primitive UNI setting of ``uni_number``: it has the symmetry of
        ``magnetic_operations_from_uni_number(uni_number, primitive=True)``.

        Uses ``prim_std_linear`` and ``prim_std_origin_shift`` with the same
        pre-refinement coordinate convention as ``std_mag_cell``.
        """
    @property
    def prim_std_linear(self) -> list[list[float]]:
        """Linear part of the transformation from the input magnetic cell to
        ``prim_std_mag_cell``.

        Its determinant has the same sign as the input basis determinant.
        """
    @property
    def prim_std_origin_shift(self) -> list[float]:
        """Origin shift of the transformation from the input magnetic cell to
        ``prim_std_mag_cell``.
        """
    @property
    def mapping_std_prim(self) -> list[int]:
        """Mapping sites in the input magnetic cell to those in the primitive standardized
        magnetic cell.

        The ``i``-th atom in the input magnetic cell is mapped to the
        ``mapping_to_std_prim[i]``-th atom in the primitive standardized magnetic cell.
        """
    # Final parameters
    @property
    def symprec(self) -> float:
        """Actually used ``symprec`` in iterative symmetry search."""
    @property
    def angle_tolerance(self) -> float | None:
        """Actually used ``angle_tolerance`` in iterative symmetry search."""
    @property
    def mag_symprec(self) -> float | None:
        """Actually used ``mag_symprec`` in iterative symmetry search."""
    # Serialization and deserialization
    def serialize_json(self) -> str:
        """Serialize an object to a JSON string."""
    @classmethod
    def deserialize_json(cls, json_str: str) -> Self:
        """Deserialize an object from a JSON string."""
    def as_dict(self) -> dict[str, Any]:
        """Convert an object to a dictionary."""
    @classmethod
    def from_dict(cls, obj: dict[str, Any]) -> Self:
        """Create an object from a dictionary."""
