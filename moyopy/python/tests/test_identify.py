from __future__ import annotations

import pytest

from moyopy import (
    LayerGroup,
    MagneticSpaceGroup,
    PointGroup,
    SpaceGroup,
    UnimodularTransformation,
    integral_normalizer,
    magnetic_operations_from_uni_number,
    operations_from_layer_number,
    operations_from_number,
)


@pytest.mark.parametrize(
    "number,arithmetic_number",
    [
        (158, 45),  # P3c1, 3m1P
        (159, 46),  # P31c, 31mP
    ],
)
def test_identify_point_group(number: int, arithmetic_number: int):
    operations = operations_from_number(number, primitive=True)
    point_group = PointGroup(operations.rotations)
    assert point_group.arithmetic_number == arithmetic_number


@pytest.mark.parametrize(
    "number",
    [
        158,  # P3c1
        159,  # P31c
    ],
)
def test_identify_space_group(number: int):
    operations = operations_from_number(number, primitive=True)
    space_group = SpaceGroup(
        prim_rotations=operations.rotations, prim_translations=operations.translations
    )
    assert space_group.number == number


@pytest.mark.parametrize(
    "number",
    [
        1,  # p1
        8,  # p 2 1 1
        65,  # p 6
    ],
)
def test_identify_layer_group(number: int):
    operations = operations_from_layer_number(number, primitive=True)
    layer_group = LayerGroup(
        prim_rotations=operations.rotations, prim_translations=operations.translations
    )
    assert layer_group.number == number
    assert 1 <= layer_group.hall_number <= 116
    assert len(layer_group.linear) == 3
    assert all(len(row) == 3 for row in layer_group.linear)
    assert len(layer_group.origin_shift) == 3


@pytest.mark.parametrize(
    "number",
    [
        1,  # p1
        8,  # p 2 1 1
    ],
)
def test_identify_layer_group_with_basis(number: int):
    # Pass an explicit identity basis to exercise the from_lattice path.
    # The in-plane Minkowski reduction is the identity for this basis, so
    # the result must agree with the no-basis call.
    operations = operations_from_layer_number(number, primitive=True)
    identity_basis = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    layer_group = LayerGroup(
        prim_rotations=operations.rotations,
        prim_translations=operations.translations,
        basis=identity_basis,
    )
    assert layer_group.number == number


@pytest.mark.parametrize(
    "uni_number",
    [
        1242,  # R31'_c
    ],
)
def test_identify_magnetic_space_group(uni_number: int):
    magnetic_operations = magnetic_operations_from_uni_number(uni_number, primitive=True)
    magnetic_space_group = MagneticSpaceGroup(
        prim_rotations=magnetic_operations.rotations,
        prim_translations=magnetic_operations.translations,
        prim_time_reversals=magnetic_operations.time_reversals,
    )
    assert magnetic_space_group.uni_number == uni_number


IDENTITY = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
# Not reduced, so identification changes the basis of the operations first
SKEWED_BASIS = [[1.0, 0.0, 0.0], [4.0, 1.0, 0.0], [0.0, 0.0, 1.5]]
INT32_MAX = 2**31 - 1
INT32_MIN = -(2**31)
# Integer matrices without a finite order
NON_CRYSTALLOGRAPHIC_ROTATIONS = [
    pytest.param([[0, 0, 0], [0, 0, 0], [0, 0, 0]], id="singular"),
    pytest.param([[2, 0, 0], [0, 1, 0], [0, 0, 1]], id="determinant-2"),
    pytest.param([[3, 1, 0], [2, 1, 0], [0, 0, 1]], id="trace-5"),
    pytest.param(
        [[INT32_MAX, 0, 0], [0, INT32_MAX, 0], [0, 0, INT32_MAX]], id="diagonal-int32-max"
    ),
    pytest.param([[INT32_MAX] * 3] * 3, id="int32-max"),
    pytest.param([[INT32_MIN] * 3] * 3, id="int32-min"),
    # Trace and determinant of the identity, the inversion, and a fourfold rotation
    pytest.param([[1, 1, 0], [0, 1, 0], [0, 0, 1]], id="sheared-identity"),
    pytest.param([[-1, 1, 0], [0, -1, 0], [0, 0, -1]], id="sheared-inversion"),
    pytest.param([[0, 0, 1], [1, 0, -5], [0, 1, 1]], id="fourfold-trace-and-determinant"),
]


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize("rotation", NON_CRYSTALLOGRAPHIC_ROTATIONS)
def test_identify_point_group_non_crystallographic_rotation(
    rotation: list[list[int]], basis: list[list[float]] | None
):
    with pytest.raises(ValueError, match="Geometric crystal class identification failed"):
        PointGroup([IDENTITY, rotation], basis=basis)


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize("rotation", NON_CRYSTALLOGRAPHIC_ROTATIONS)
def test_identify_space_group_non_crystallographic_rotation(
    rotation: list[list[int]], basis: list[list[float]] | None
):
    with pytest.raises(ValueError, match="Geometric crystal class identification failed"):
        SpaceGroup([IDENTITY, rotation], [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], basis=basis)


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize("rotation", NON_CRYSTALLOGRAPHIC_ROTATIONS)
def test_identify_layer_group_non_crystallographic_rotation(
    rotation: list[list[int]], basis: list[list[float]] | None
):
    with pytest.raises(ValueError, match="Geometric crystal class identification failed"):
        LayerGroup([IDENTITY, rotation], [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], basis=basis)


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize("time_reversal", [False, True])
@pytest.mark.parametrize("rotation", NON_CRYSTALLOGRAPHIC_ROTATIONS)
def test_identify_magnetic_space_group_non_crystallographic_rotation(
    rotation: list[list[int]], time_reversal: bool, basis: list[list[float]] | None
):
    with pytest.raises(ValueError, match="Geometric crystal class identification failed"):
        MagneticSpaceGroup(
            [IDENTITY, rotation],
            [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            [False, time_reversal],
            basis=basis,
        )


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
def test_identify_magnetic_space_group_without_operations(basis: list[list[float]] | None):
    with pytest.raises(ValueError, match="Construct type identification failed"):
        MagneticSpaceGroup([], [], [], basis=basis)


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize(
    "uni_number",
    [
        668,  # BNS 76.8, type II
        669,  # BNS 76.9, type III
        670,  # BNS 76.10, type IV
    ],
)
def test_identify_magnetic_space_group_without_ordinary_operation(
    uni_number: int, basis: list[list[float]] | None
):
    magnetic_operations = magnetic_operations_from_uni_number(uni_number, primitive=True)
    time_reversed = [
        i for i, time_reversal in enumerate(magnetic_operations.time_reversals) if time_reversal
    ]
    assert time_reversed
    with pytest.raises(ValueError, match="Construct type identification failed"):
        MagneticSpaceGroup(
            prim_rotations=[magnetic_operations.rotations[i] for i in time_reversed],
            prim_translations=[magnetic_operations.translations[i] for i in time_reversed],
            prim_time_reversals=[True] * len(time_reversed),
            basis=basis,
        )


# A twofold axis along c: space group No. 3, layer group No. 3, and magnetic space group
# UNI No. 8 without time reversal. The rotations are the same in SKEWED_BASIS.
TWOFOLD_ROTATIONS = [IDENTITY, [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]]
NON_FINITE = [
    pytest.param(float("nan"), id="nan"),
    pytest.param(float("inf"), id="inf"),
    pytest.param(float("-inf"), id="-inf"),
]


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
def test_identify_space_group_nan_epsilon(basis: list[list[float]] | None):
    translations = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    assert SpaceGroup(TWOFOLD_ROTATIONS, translations, basis=basis).number == 3
    with pytest.raises(ValueError, match="Space group type identification failed"):
        SpaceGroup(TWOFOLD_ROTATIONS, translations, basis=basis, epsilon=float("nan"))


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize("value", NON_FINITE)
@pytest.mark.parametrize("operation", [0, 1], ids=["identity", "twofold"])
def test_identify_space_group_non_finite_translation(
    operation: int, value: float, basis: list[list[float]] | None
):
    translations = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    translations[operation][0] = value
    with pytest.raises(ValueError, match="Space group type identification failed"):
        SpaceGroup(TWOFOLD_ROTATIONS, translations, basis=basis)


def test_identify_layer_group_nan_epsilon():
    # With a basis, epsilon is also the tolerance of the layer lattice, which fails first
    translations = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    assert LayerGroup(TWOFOLD_ROTATIONS, translations).number == 3
    with pytest.raises(ValueError, match="Layer group type identification failed"):
        LayerGroup(TWOFOLD_ROTATIONS, translations, epsilon=float("nan"))


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize("value", NON_FINITE)
@pytest.mark.parametrize("operation", [0, 1], ids=["identity", "twofold"])
def test_identify_layer_group_non_finite_translation(
    operation: int, value: float, basis: list[list[float]] | None
):
    translations = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    translations[operation][0] = value
    with pytest.raises(ValueError, match="Layer group type identification failed"):
        LayerGroup(TWOFOLD_ROTATIONS, translations, basis=basis)


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
def test_identify_magnetic_space_group_nan_epsilon(basis: list[list[float]] | None):
    translations = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    time_reversals = [False, False]
    magnetic_space_group = MagneticSpaceGroup(
        TWOFOLD_ROTATIONS, translations, time_reversals, basis=basis
    )
    assert magnetic_space_group.uni_number == 8
    with pytest.raises(ValueError, match="Magnetic space group type identification failed"):
        MagneticSpaceGroup(
            TWOFOLD_ROTATIONS, translations, time_reversals, basis=basis, epsilon=float("nan")
        )


@pytest.mark.parametrize("basis", [None, SKEWED_BASIS], ids=["no_basis", "skewed_basis"])
@pytest.mark.parametrize("value", NON_FINITE)
@pytest.mark.parametrize("operation", [0, 1], ids=["identity", "twofold"])
def test_identify_magnetic_space_group_non_finite_translation(
    operation: int, value: float, basis: list[list[float]] | None
):
    translations = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    translations[operation][0] = value
    with pytest.raises(ValueError, match="Magnetic space group type identification failed"):
        MagneticSpaceGroup(TWOFOLD_ROTATIONS, translations, [False, False], basis=basis)


@pytest.mark.parametrize(
    "number,expected",
    [
        pytest.param(16, 6, id="P 2 2 2"),  # Permutations for the three rotation axes
        pytest.param(17, 2, id="P 2 2 2_1"),  # Permutations for the two rotation axes
        pytest.param(18, 2, id="P 2_1 2_1 2"),  # Permutations for the two skew rotation axes
        pytest.param(19, 6, id="P 2_1 2_1 2_1"),  # Permutations for the three skew rotation axes
    ],
)
def test_integral_normalizer_orthorhombic(number: int, expected: int):
    operations = operations_from_number(number, primitive=True)
    normalizer = integral_normalizer(operations.rotations, operations.translations)
    assert len(normalizer) == expected


def test_integral_normalizer_defaults_to_small_generators():
    operations = operations_from_number(158, primitive=True)

    actual = integral_normalizer(
        operations.rotations,
        operations.translations,
    )
    expected = integral_normalizer(
        operations.rotations,
        operations.translations,
        prim_generators=list(range(len(operations))),
    )

    assert actual
    assert {transformation.serialize_json() for transformation in actual} == {
        transformation.serialize_json() for transformation in expected
    }
    assert all(isinstance(transformation, UnimodularTransformation) for transformation in actual)
    assert all(len(transformation.linear) == 3 for transformation in actual)
    assert all(len(row) == 3 for transformation in actual for row in transformation.linear)
    assert all(len(transformation.origin_shift) == 3 for transformation in actual)


def test_integral_normalizer_p1():
    # The identity alone needs no generator
    operations = operations_from_number(1, primitive=True)

    normalizer = integral_normalizer(operations.rotations, operations.translations)

    assert len(normalizer) == 1
    assert all(_determinant(transformation.linear) == 1 for transformation in normalizer)


@pytest.mark.parametrize(
    "number",
    [
        1,  # P1
        227,  # Fd-3m
    ],
)
def test_integral_normalizer_without_generators(number: int):
    operations = operations_from_number(number, primitive=True)

    actual = integral_normalizer(operations.rotations, operations.translations, prim_generators=[])
    # The identity operation constrains a conjugator as little as no generator does
    expected = integral_normalizer(
        operations.rotations,
        operations.translations,
        prim_generators=[operations.rotations.index(IDENTITY)],
    )

    assert len(actual) == 1
    assert [transformation.serialize_json() for transformation in actual] == [
        transformation.serialize_json() for transformation in expected
    ]


@pytest.mark.parametrize("rotation", NON_CRYSTALLOGRAPHIC_ROTATIONS)
def test_integral_normalizer_non_crystallographic_rotation(rotation: list[list[int]]):
    rotations = [IDENTITY, rotation]
    translations = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    normalizer = integral_normalizer(
        rotations, translations, prim_generators=[rotations.index(IDENTITY)]
    )
    assert normalizer == []


def test_integral_normalizer_invalid_generator_index():
    operations = operations_from_number(158, primitive=True)

    with pytest.raises(ValueError, match="out of range"):
        integral_normalizer(
            operations.rotations,
            operations.translations,
            prim_generators=[len(operations)],
        )


def _determinant(matrix: list[list[int]]) -> int:
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
