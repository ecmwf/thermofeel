"""Helpers for static type checking. Nothing here changes a value."""

from typing import cast

import numpy as np
from numpy.typing import ArrayLike


def as_operand(value: ArrayLike) -> np.ndarray:
    """
    Tell the type checker that an input supports array math
        :param value: any accepted input: scalar, sequence or array
        returns the very same object, unconverted

    ``ArrayLike`` also covers strings and nested sequences, which do not support
    arithmetic. The input is deliberately not converted, so that masked arrays
    and labelled arrays such as xarray objects pass through unchanged.
    """
    return cast("np.ndarray", value)
