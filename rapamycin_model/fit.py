from __future__ import annotations

from dataclasses import dataclass, asdict
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
import time

import numpy as np
from scipy.optimize import least_squares

from .data import ExperimentalData, load_experimental_data
from .model import FixedParameters, feed_rate, simulate
from .structures import ModelStructure, candidate_structures, random_initial_vector


VARIABLE_WEIGHTS = {"X": 1.5, "S": 1.3, "P": 1.7}


@dataclass(frozen=True)
class FitResult:
    structure: str
    seed: int
    start_index: int
    success: bool
    score: float
    rmse_X: float
    rmse_S: float
    rmse_P: float
    mae_X: float
    mae_S: float
    mae_P: float
    nfev: int
    message: str
    params: dict[str, float]
    elapsed_s: float


def _scale(values: np.ndarray) -> float:
    return float(max(np.nanmax(np.abs(values)), np.nanmax(values) - np.nanmin(values), 1.0))


def residual_vector(vector: np.ndarray, structure: ModelStructure, data: ExperimentalData) -> np.ndarray:
    params = structure.vector_to_params(vector)
    result = simulate(data, params, structure)
    if not result.success or np.any(~np.isfinite(result.y)):
        return np.full(data.t.size * 3 + 5, 1e6, dtype=float)

    states = result.states
    residuals = []
    for name, observed in [("X", data.X), ("S", data.S), ("P", data.P)]:
        predicted = states[name]
        residuals.extend(VARIABLE_WEIGHTS[name] * (predicted - observed) / _scale(observed))

    penalties = physical_penalties(states, params, structure, data)
    residuals.extend(penalties)
    return np.asarray(residuals, dtype=float)


def physical_penalties(
    states: dict[str, np.ndarray],
    params: dict[str, float],
    structure: ModelStructure,
    data: ExperimentalData,
) -> list[float]:
    negative_penalty = 0.0
    for name in ["X", "S", "G", "P", "O", "V"]:
        values = states[name]
        min_value = float(np.nanmin(values))
        if min_value < -1e-6:
            negative_penalty += abs(min_value) * 100.0

    max_volume = float(np.nanmax(states["V"]))
    final_volume = float(states["V"][-1])
    volume_penalty = 0.0
    if max_volume > FixedParameters().Vmax + 1e-3:
        volume_penalty = (max_volume - FixedParameters().Vmax) / 10.0

    final_volume_penalty = 0.0
    if final_volume < FixedParameters().Vmax - 1e-3:
        final_volume_penalty = (FixedParameters().Vmax - final_volume) / 10.0

    feed_penalty = 0.0
    if structure.feed_kind != "none":
        feed_total = total_feed_volume(params, structure, data)
        if feed_total > 1.2 * (FixedParameters().Vmax - FixedParameters().V0):
            feed_penalty = (feed_total - (FixedParameters().Vmax - FixedParameters().V0)) / 100.0

    substrate_penalty = 0.0
    if states["S"][-1] > 2.0 and data.S[-1] < 0.2:
        substrate_penalty = (states["S"][-1] - data.S[-1]) / 2.0

    return [negative_penalty, volume_penalty, final_volume_penalty, feed_penalty, substrate_penalty]


def total_feed_volume(params: dict[str, float], structure: ModelStructure, data: ExperimentalData) -> float:
    fixed = FixedParameters()
    times = np.linspace(float(data.t[0]), float(data.t[-1]), 400)
    V = fixed.V0
    total = 0.0
    for left, right in zip(times[:-1], times[1:]):
        dt = right - left
        F = feed_rate(float(left), V, params, fixed, structure.feed_kind)
        added = F * dt
        total += added
        V = min(fixed.Vmax, V + added)
    return float(total)


def metrics_for_params(structure: ModelStructure, data: ExperimentalData, params: dict[str, float]) -> tuple[float, dict[str, float], str]:
    result = simulate(data, params, structure)
    if not result.success:
        return math.inf, {"rmse_X": math.inf, "rmse_S": math.inf, "rmse_P": math.inf, "mae_X": math.inf, "mae_S": math.inf, "mae_P": math.inf}, result.message

    states = result.states
    metrics: dict[str, float] = {}
    weighted_sse = 0.0
    n = 0
    for name, observed in [("X", data.X), ("S", data.S), ("P", data.P)]:
        predicted = states[name]
        error = predicted - observed
        metrics[f"rmse_{name}"] = float(np.sqrt(np.mean(error**2)))
        metrics[f"mae_{name}"] = float(np.mean(np.abs(error)))
        normalized = VARIABLE_WEIGHTS[name] * error / _scale(observed)
        weighted_sse += float(np.sum(normalized**2))
        n += normalized.size
    score = float(np.sqrt(weighted_sse / max(n, 1)))
    return score, metrics, result.message


def fit_one_start(
    data_path: str,
    structure: ModelStructure,
    seed: int,
    start_index: int,
    max_nfev: int,
) -> FitResult:
    start_time = time.perf_counter()
    data = load_experimental_data(data_path)
    rng = np.random.default_rng(seed + 1009 * start_index)
    if start_index == 0:
        x0 = structure.initial_vector
    else:
        x0 = random_initial_vector(structure, rng)

    try:
        if max_nfev <= 0:
            params = structure.vector_to_params(x0)
            score, metrics, sim_message = metrics_for_params(structure, data, params)
            success = bool(np.isfinite(score))
            message = f"evaluated initial vector only; simulation: {sim_message}"
            nfev = 0
        else:
            opt = least_squares(
                residual_vector,
                x0=x0,
                bounds=(structure.lower_bounds, structure.upper_bounds),
                args=(structure, data),
                loss="soft_l1",
                f_scale=0.5,
                max_nfev=max_nfev,
                x_scale="jac",
            )
            params = structure.vector_to_params(opt.x)
            score, metrics, sim_message = metrics_for_params(structure, data, params)
            success = bool(np.isfinite(score))
            message = opt.message if sim_message in {"", "The solver successfully reached the end of the integration interval."} else f"{opt.message}; simulation: {sim_message}"
            nfev = int(opt.nfev)
    except Exception as exc:
        params = structure.vector_to_params(x0)
        score = math.inf
        metrics = {"rmse_X": math.inf, "rmse_S": math.inf, "rmse_P": math.inf, "mae_X": math.inf, "mae_S": math.inf, "mae_P": math.inf}
        success = False
        message = repr(exc)
        nfev = 0

    elapsed = time.perf_counter() - start_time
    return FitResult(
        structure=structure.name,
        seed=seed,
        start_index=start_index,
        success=success,
        score=score,
        rmse_X=metrics["rmse_X"],
        rmse_S=metrics["rmse_S"],
        rmse_P=metrics["rmse_P"],
        mae_X=metrics["mae_X"],
        mae_S=metrics["mae_S"],
        mae_P=metrics["mae_P"],
        nfev=nfev,
        message=str(message),
        params=params,
        elapsed_s=elapsed,
    )


def resolve_workers(workers: str | int | None) -> int:
    if workers is None or workers == "auto":
        return max(1, os.cpu_count() or 1)
    return max(1, int(workers))


def run_multistart(
    data_path: str | Path,
    starts_per_structure: int,
    workers: str | int | None = "auto",
    max_nfev: int = 400,
    seed: int = 20260522,
    selected_structures: list[str] | None = None,
) -> list[FitResult]:
    data_path = str(data_path)
    structures = candidate_structures()
    if selected_structures:
        selected = set(selected_structures)
        structures = [structure for structure in structures if structure.name in selected]
        if not structures:
            raise ValueError(f"No structures selected from: {sorted(selected)}")

    tasks = [
        (data_path, structure, seed + 7919 * structure_index, start_index, max_nfev)
        for structure_index, structure in enumerate(structures)
        for start_index in range(starts_per_structure)
    ]

    worker_count = resolve_workers(workers)
    if worker_count == 1:
        return [fit_one_start(*task) for task in tasks]

    results: list[FitResult] = []
    with ProcessPoolExecutor(max_workers=worker_count) as executor:
        futures = [executor.submit(fit_one_start, *task) for task in tasks]
        for future in as_completed(futures):
            results.append(future.result())
    return sorted(results, key=lambda item: item.score)


def best_result(results: list[FitResult]) -> FitResult:
    finite = [result for result in results if result.success and np.isfinite(result.score)]
    if not finite:
        raise RuntimeError("No successful fit results were produced")
    return min(finite, key=lambda item: item.score)


def result_to_dict(result: FitResult) -> dict[str, object]:
    return asdict(result)


def save_best_json(result: FitResult, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as file:
        json.dump(result_to_dict(result), file, indent=2, sort_keys=True)