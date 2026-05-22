from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import csv

import numpy as np


@dataclass(frozen=True)
class ExperimentalData:
    t: np.ndarray
    X: np.ndarray
    S: np.ndarray
    P: np.ndarray

    @property
    def y0_observed(self) -> tuple[float, float, float]:
        return float(self.X[0]), float(self.S[0]), float(self.P[0])


def _parse_decimal(value: str) -> float:
    return float(value.strip().replace(",", "."))


def load_experimental_data(path: str | Path) -> ExperimentalData:
    path = Path(path)
    with path.open("r", newline="", encoding="utf-8") as file:
        reader = csv.DictReader(file, delimiter=";")
        rows = list(reader)

    if not rows:
        raise ValueError(f"No data rows found in {path}")

    required = ["t (h)", "Biomass (g/L)", "Substrate (g/L)", "Product (mg/L)"]
    missing = [column for column in required if column not in rows[0]]
    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}")

    data = ExperimentalData(
        t=np.array([_parse_decimal(row["t (h)"]) for row in rows], dtype=float),
        X=np.array([_parse_decimal(row["Biomass (g/L)"]) for row in rows], dtype=float),
        S=np.array([_parse_decimal(row["Substrate (g/L)"]) for row in rows], dtype=float),
        P=np.array([_parse_decimal(row["Product (mg/L)"]) for row in rows], dtype=float),
    )
    _validate_data(data, path)
    return data


def _validate_data(data: ExperimentalData, path: Path) -> None:
    if len(data.t) < 2:
        raise ValueError(f"At least two time points are required in {path}")
    if not np.all(np.diff(data.t) > 0):
        raise ValueError("Experimental times must be strictly increasing")
    for name, values in [("X", data.X), ("S", data.S), ("P", data.P)]:
        if np.any(~np.isfinite(values)):
            raise ValueError(f"Non-finite values found in {name}")
        if np.any(values < 0):
            raise ValueError(f"Negative values found in {name}")