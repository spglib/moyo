import json

from moyopy import Cell, CollinearMagneticCell, NonCollinearMagneticCell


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
