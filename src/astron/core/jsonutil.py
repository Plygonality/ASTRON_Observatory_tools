"""Convert NumPy, Astropy, and pandas values to JSON-safe Python objects.

Non-finite floats become ``None`` (JSON ``null``). A missing value therefore
stays visibly missing; it is never written as 0.
"""

from __future__ import annotations

import math
from dataclasses import asdict, is_dataclass
from enum import Enum
from pathlib import Path
from typing import Any

import numpy as np


def json_safe(value: Any) -> Any:
    if value is None or isinstance(value, (bool, str)):
        return value
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return number if math.isfinite(number) else None
    if isinstance(value, Path):
        return str(value)
    if is_dataclass(value) and not isinstance(value, type):
        return json_safe(asdict(value))
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    try:
        import pandas as pd

        if value is pd.NA or (isinstance(value, type(pd.NaT)) and pd.isna(value)):
            return None
    except ImportError:  # pragma: no cover - pandas is a core dependency
        pass
    quantity_value = getattr(value, "value", None)
    unit = getattr(value, "unit", None)
    if quantity_value is not None and unit is not None:
        return {"value": json_safe(quantity_value), "unit": str(unit)}
    isot = getattr(value, "isot", None)
    if isot is not None:
        return str(isot)
    return str(value)
