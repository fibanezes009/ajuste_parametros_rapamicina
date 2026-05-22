from __future__ import annotations

from pathlib import Path
import argparse

from rapamycin_model.fit import best_result, resolve_workers, run_multistart, save_best_json
from rapamycin_model.report import plot_best_fit, print_summary, write_results_csv


ROOT = Path(__file__).resolve().parent
DATA_PATH = ROOT / "dev_notebooks" / "rapamycin_data.csv"
OUTPUT_DIR = ROOT / "outputs"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Fit fed-batch rapamycin model structures.")
    parser.add_argument("--quick", action="store_true", help="Run a short smoke optimization.")
    parser.add_argument("--workers", default="auto", help="Worker count or 'auto'. Use 1 for debugging.")
    parser.add_argument("--starts", type=int, default=None, help="Starts per structure.")
    parser.add_argument("--max-nfev", type=int, default=None, help="Max function evaluations per start.")
    parser.add_argument("--seed", type=int, default=20260522, help="Base random seed.")
    parser.add_argument(
        "--structure",
        action="append",
        default=None,
        help="Limit to one structure name. Can be provided more than once.",
    )
    parser.add_argument("--no-plots", action="store_true", help="Skip PNG generation.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    starts = args.starts if args.starts is not None else (1 if args.quick else 12)
    max_nfev = args.max_nfev if args.max_nfev is not None else (0 if args.quick else 800)
    workers = resolve_workers(args.workers)

    print(f"Data: {DATA_PATH}")
    print(f"Workers: {workers}")
    print(f"Starts per structure: {starts}")
    print(f"Max nfev/start: {max_nfev}")

    results = run_multistart(
        data_path=DATA_PATH,
        starts_per_structure=starts,
        workers=workers,
        max_nfev=max_nfev,
        seed=args.seed,
        selected_structures=args.structure,
    )
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    write_results_csv(results, OUTPUT_DIR / "fit_results.csv")
    best = best_result(results)
    save_best_json(best, OUTPUT_DIR / "best_parameters.json")
    if not args.no_plots:
        plot_best_fit(DATA_PATH, best, OUTPUT_DIR / "best_fit.png")

    print_summary(results)
    print(f"\nBest structure: {best.structure}")
    print(f"Best score: {best.score:.6g}")
    print(f"Results written to: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()