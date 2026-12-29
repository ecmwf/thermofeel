"""
Tests that support the static type checks in ``tests/type_checks``.

``ty`` checks the types themselves (``make type-check``). These tests make sure
the typing helper never changes a value and that no public function is left out
of the type assertions.
"""

import inspect
from pathlib import Path

import numpy as np
import pytest

import thermofeel
from thermofeel import approximations, excess_heat, helpers
from thermofeel._types import as_operand

TYPE_ASSERTIONS = Path(__file__).parent / "type_checks" / "public_api.py"

PUBLIC_FUNCTIONS = sorted(
    {
        name
        for module in (thermofeel, helpers, excess_heat, approximations)
        for name, value in vars(module).items()
        if not name.startswith("_")
        and inspect.isfunction(value)
        and value.__module__.startswith("thermofeel")
    }
)


@pytest.mark.parametrize(
    "value",
    [300.0, [300.0], np.array([300.0]), np.ma.masked_array([300.0], mask=[True])],
)
def test_as_operand_returns_the_same_object(value):
    assert as_operand(value) is value


def test_masked_arrays_stay_masked():
    dmt = np.ma.masked_array([300.0, 310.0], mask=[False, True])

    result = excess_heat.significance_index(dmt, 290.0)

    assert np.ma.isMaskedArray(result)
    assert result.mask.tolist() == [False, True]


@pytest.mark.parametrize("name", PUBLIC_FUNCTIONS)
def test_public_function_has_a_type_assertion(name):
    assert f".{name}(" in TYPE_ASSERTIONS.read_text()
