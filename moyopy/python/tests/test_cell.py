import json

import pytest

from moyopy import Cell, CollinearMagneticCell, NonCollinearMagneticCell

# Magnetic cell classes, each with a magnetic moment of one site in its serialized form
MAGNETIC_CELLS = [
    pytest.param(CollinearMagneticCell, 1.0, id="collinear"),
    pytest.param(NonCollinearMagneticCell, [0.0, 0.0, 1.0], id="noncollinear"),
]


def _cell_dict(num_positions: int, num_numbers: int) -> dict:
    """Serialized form of a cell with the given numbers of positions and atomic numbers."""
    return {
        "lattice": {"basis": [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]},
        "positions": [[0.0, 0.0, 0.0]] * num_positions,
        "numbers": [1] * num_numbers,
    }


def test_cell_serialization(wurtzite: Cell):
    serialized = wurtzite.serialize_json()
    deserialized = Cell.deserialize_json(serialized)
    assert len(wurtzite.positions) == len(deserialized.positions)


def test_cell_py_obj_serialization(wurtzite: Cell):
    deserialized = wurtzite.as_dict()
    serialized = Cell.from_dict(deserialized)
    assert len(wurtzite.positions) == len(serialized.positions)


def test_empty_cell_deserialization():
    obj = _cell_dict(0, 0)
    assert Cell.deserialize_json(json.dumps(obj)).num_atoms == 0
    assert Cell.from_dict(obj).num_atoms == 0


@pytest.mark.parametrize(
    "num_positions, num_numbers", [(2, 1), (1, 2)], ids=["more_positions", "more_numbers"]
)
def test_cell_deserialization_rejects_mismatched_lengths(num_positions: int, num_numbers: int):
    obj = _cell_dict(num_positions, num_numbers)
    with pytest.raises(ValueError, match="positions and numbers should be the same length"):
        Cell.deserialize_json(json.dumps(obj))
    with pytest.raises(ValueError, match="positions and numbers should be the same length"):
        Cell.from_dict(obj)


def test_collinear_magnetic_cell_serialization(rutile_type3: CollinearMagneticCell):
    serialized = rutile_type3.serialize_json()
    deserialized = CollinearMagneticCell.deserialize_json(serialized)
    assert deserialized.as_dict() == rutile_type3.as_dict()


def test_collinear_magnetic_cell_py_obj_serialization(rutile_type3: CollinearMagneticCell):
    deserialized = rutile_type3.as_dict()
    serialized = CollinearMagneticCell.from_dict(deserialized)
    assert serialized.as_dict() == deserialized


def test_noncollinear_magnetic_cell_serialization(
    rutile_type3_noncollinear: NonCollinearMagneticCell,
):
    serialized = rutile_type3_noncollinear.serialize_json()
    deserialized = NonCollinearMagneticCell.deserialize_json(serialized)
    assert deserialized.as_dict() == rutile_type3_noncollinear.as_dict()


def test_noncollinear_magnetic_cell_py_obj_serialization(
    rutile_type3_noncollinear: NonCollinearMagneticCell,
):
    deserialized = rutile_type3_noncollinear.as_dict()
    serialized = NonCollinearMagneticCell.from_dict(deserialized)
    assert serialized.as_dict() == deserialized


@pytest.mark.parametrize("magnetic_cell_class, moment", MAGNETIC_CELLS)
@pytest.mark.parametrize(
    "num_sites, num_moments", [(2, 1), (1, 2)], ids=["fewer_moments", "more_moments"]
)
def test_magnetic_cell_deserialization_rejects_mismatched_lengths(
    magnetic_cell_class: type[CollinearMagneticCell] | type[NonCollinearMagneticCell],
    moment: float | list[float],
    num_sites: int,
    num_moments: int,
):
    obj = {"cell": _cell_dict(num_sites, num_sites), "magnetic_moments": [moment] * num_moments}
    message = "positions and magnetic_moments should be the same length"
    with pytest.raises(ValueError, match=message):
        magnetic_cell_class.deserialize_json(json.dumps(obj))
    with pytest.raises(ValueError, match=message):
        magnetic_cell_class.from_dict(obj)


@pytest.mark.parametrize("magnetic_cell_class, moment", MAGNETIC_CELLS)
def test_magnetic_cell_deserialization_rejects_mismatched_numbers(
    magnetic_cell_class: type[CollinearMagneticCell] | type[NonCollinearMagneticCell],
    moment: float | list[float],
):
    # The lengths of the embedded cell are checked as well
    obj = {"cell": _cell_dict(1, 2), "magnetic_moments": [moment]}
    with pytest.raises(ValueError, match="positions and numbers should be the same length"):
        magnetic_cell_class.deserialize_json(json.dumps(obj))
    with pytest.raises(ValueError, match="positions and numbers should be the same length"):
        magnetic_cell_class.from_dict(obj)
