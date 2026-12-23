"""Separate impervious and pervious event curve numbers."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# The conventional NRCS/SCS Curve Number benchmark uses Ia = lambda S with
# lambda = 0.20.  Keep the value named and centralized so benchmark workflows
# cannot silently fall back to the previously used 0.05 sensitivity value.
CONVENTIONAL_CN_INITIAL_ABSTRACTION_RATIO = 0.20


@dataclass(frozen=True)
class CurveNumberSeries:
    cn: float
    initial_abstraction_ratio: float
    rainfall_increment_mm: np.ndarray
    rainfall_cumulative_mm: np.ndarray
    runoff_cumulative_mm: np.ndarray
    runoff_increment_mm: np.ndarray
    storage_parameter_mm: float
    initial_abstraction_mm: float


def storage_parameter_mm(curve_number: float) -> float:
    """Return NRCS potential maximum retention S in millimetres."""
    cn = float(curve_number)
    if not 0.0 < cn <= 100.0:
        raise ValueError("curve_number must be in (0, 100]")
    return 25400.0 / cn - 254.0


def cumulative_runoff_mm(
    cumulative_rainfall_mm: np.ndarray | list[float],
    curve_number: float,
    initial_abstraction_ratio: float,
) -> np.ndarray:
    """Evaluate the standard cumulative CN equation in millimetres."""
    rainfall = np.asarray(cumulative_rainfall_mm, dtype=float)
    if np.any(~np.isfinite(rainfall)) or np.any(rainfall < 0):
        raise ValueError("cumulative rainfall must be finite and nonnegative")
    if np.any(np.diff(rainfall) < -1e-12):
        raise ValueError("cumulative rainfall must be monotonic")
    ratio = float(initial_abstraction_ratio)
    if not 0.0 <= ratio <= 1.0:
        raise ValueError("initial_abstraction_ratio must be in [0, 1]")
    retention = storage_parameter_mm(curve_number)
    abstraction = ratio * retention
    excess = rainfall - abstraction
    runoff = np.zeros_like(rainfall)
    wet = excess > 0.0
    runoff[wet] = excess[wet] ** 2 / (excess[wet] + retention)
    return runoff


def incremental_runoff_series(
    rainfall_increment_mm: np.ndarray | list[float],
    curve_number: float,
    initial_abstraction_ratio: float,
) -> CurveNumberSeries:
    """Return cumulative and nonnegative incremental CN runoff."""
    rainfall_increment = np.asarray(rainfall_increment_mm, dtype=float)
    if (
        rainfall_increment.ndim != 1
        or np.any(~np.isfinite(rainfall_increment))
        or np.any(rainfall_increment < 0)
    ):
        raise ValueError("incremental rainfall must be a finite nonnegative vector")
    cumulative_rainfall = np.cumsum(rainfall_increment)
    cumulative_runoff = cumulative_runoff_mm(
        cumulative_rainfall, curve_number, initial_abstraction_ratio
    )
    incremental = np.diff(np.r_[0.0, cumulative_runoff])
    incremental[np.abs(incremental) < 1e-14] = 0.0
    if np.any(incremental < -1e-12):
        raise ArithmeticError("CN incremental runoff is negative")
    incremental = np.maximum(incremental, 0.0)
    retention = storage_parameter_mm(curve_number)
    return CurveNumberSeries(
        float(curve_number),
        float(initial_abstraction_ratio),
        rainfall_increment,
        cumulative_rainfall,
        cumulative_runoff,
        incremental,
        retention,
        float(initial_abstraction_ratio) * retention,
    )


def separated_surface_runoff(
    rainfall_increment_mm: np.ndarray | list[float],
    impervious_area_m2: np.ndarray | list[float],
    pervious_area_m2: np.ndarray | list[float],
    *,
    impervious_cn: float = 98.0,
    pervious_cn: float = 79.0,
    initial_abstraction_ratio: float = CONVENTIONAL_CN_INITIAL_ABSTRACTION_RATIO,
) -> dict[str, np.ndarray | CurveNumberSeries]:
    """Return exact impervious/pervious component volumes in m3 per interval.

    Areas can represent individual cells, frozen components, or static
    catchments.  Since each surface class has one CN in a configuration,
    aggregation before multiplication is algebraically identical to cell-wise
    calculation and retains the two surface contributions exactly.
    """
    impervious_area = np.asarray(impervious_area_m2, dtype=float)
    pervious_area = np.asarray(pervious_area_m2, dtype=float)
    if impervious_area.shape != pervious_area.shape:
        raise ValueError("impervious and pervious area arrays must align")
    if np.any(~np.isfinite(impervious_area)) or np.any(~np.isfinite(pervious_area)):
        raise ValueError("areas must be finite")
    if np.any(impervious_area < -1e-10) or np.any(pervious_area < -1e-10):
        raise ValueError("areas must be nonnegative")
    impervious = incremental_runoff_series(
        rainfall_increment_mm, impervious_cn, initial_abstraction_ratio
    )
    pervious = incremental_runoff_series(
        rainfall_increment_mm, pervious_cn, initial_abstraction_ratio
    )
    imp_volume = (
        impervious.runoff_increment_mm[:, None] / 1000.0 * impervious_area[None, :]
    )
    perv_volume = (
        pervious.runoff_increment_mm[:, None] / 1000.0 * pervious_area[None, :]
    )
    return {
        "impervious_series": impervious,
        "pervious_series": pervious,
        "impervious_runoff_m3": imp_volume,
        "pervious_runoff_m3": perv_volume,
        "total_runoff_m3": imp_volume + perv_volume,
    }
