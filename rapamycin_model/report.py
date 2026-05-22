from __future__ import annotations

from pathlib import Path
import csv

import numpy as np

from .data import load_experimental_data
from .fit import FitResult
from .model import dense_simulation, feed_rate, FixedParameters, simulate_original_student_model
from .structures import candidate_structures


def write_results_csv(results: list[FitResult], path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    param_names = sorted({name for result in results for name in result.params})
    fields = [
        "rank",
        "structure",
        "seed",
        "start_index",
        "success",
        "score",
        "rmse_X",
        "rmse_S",
        "rmse_P",
        "mae_X",
        "mae_S",
        "mae_P",
        "nfev",
        "elapsed_s",
        "message",
        *param_names,
    ]
    ordered = sorted(results, key=lambda item: item.score)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        for rank, result in enumerate(ordered, start=1):
            row = {
                "rank": rank,
                "structure": result.structure,
                "seed": result.seed,
                "start_index": result.start_index,
                "success": result.success,
                "score": result.score,
                "rmse_X": result.rmse_X,
                "rmse_S": result.rmse_S,
                "rmse_P": result.rmse_P,
                "mae_X": result.mae_X,
                "mae_S": result.mae_S,
                "mae_P": result.mae_P,
                "nfev": result.nfev,
                "elapsed_s": result.elapsed_s,
                "message": result.message,
            }
            row.update(result.params)
            writer.writerow(row)


def find_structure(name: str):
    for structure in candidate_structures():
        if structure.name == name:
            return structure
    raise ValueError(f"Unknown structure: {name}")


def plot_best_fit(data_path: str | Path, result: FitResult, path: str | Path) -> None:
    import matplotlib.pyplot as plt

    data = load_experimental_data(data_path)
    structure = find_structure(result.structure)
    sim = dense_simulation(data, result.params, structure, points=500)
    original = simulate_original_student_model(data, points=500)
    if not sim.success:
        raise RuntimeError(f"Could not simulate best result: {sim.message}")
    if not original.success:
        raise RuntimeError(f"Could not simulate original student model: {original.message}")

    states = sim.states
    original_states = original.states
    fixed = FixedParameters()
    feed = np.array([feed_rate(float(t), float(v), result.params, fixed, structure.feed_kind) for t, v in zip(sim.t, states["V"])])

    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    axes = axes.flatten()
    plot_items = [
        ("X", data.X, "Biomass X (g/L)"),
        ("S", data.S, "Substrate S (g/L)"),
        ("P", data.P, "Product P (mg/L)"),
        ("G", None, "Latent glycerol G (g/L)"),
        ("O", None, "Assumed controlled DO O (mg/L)"),
        ("V", None, "Volume V (mL)"),
    ]
    for axis, (name, observed, title) in zip(axes, plot_items):
        axis.plot(original.t, original_states[name], color="#7f7f7f", lw=1.7, ls="--", label="student original")
        axis.plot(sim.t, states[name], color="#1f77b4", lw=2.0, label="fit candidate")
        if observed is not None:
            axis.scatter(data.t, observed, color="#d62728", s=35, label="data", zorder=3)
        axis.set_title(title)
        axis.set_xlabel("Time (h)")
        axis.grid(True, alpha=0.25)
        axis.legend(fontsize=8)

    flow_axis = axes[-1].twinx()
    flow_axis.plot(sim.t, feed, color="black", lw=1.0, ls="--", alpha=0.55, label="feed")
    flow_axis.set_ylabel("F (mL/h)")

    fig.suptitle(f"Best fit: {result.structure} | score={result.score:.4g}", fontsize=12)
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def print_summary(results: list[FitResult], limit: int = 8) -> None:
    ordered = sorted(results, key=lambda item: item.score)
    print("\nTop model fits")
    print("-" * 100)
    print(f"{'rank':>4}  {'score':>10}  {'rmse_X':>10}  {'rmse_S':>10}  {'rmse_P':>10}  structure")
    for rank, result in enumerate(ordered[:limit], start=1):
        print(
            f"{rank:>4}  {result.score:>10.4g}  {result.rmse_X:>10.4g}  "
            f"{result.rmse_S:>10.4g}  {result.rmse_P:>10.4g}  {result.structure}"
        )