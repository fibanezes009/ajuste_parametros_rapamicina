from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import json

import numpy as np

from .data import load_experimental_data
from .fit import FitResult
from .model import FixedParameters, dense_simulation, feed_rate
from .report import find_structure


@dataclass(frozen=True)
class AuditRow:
    parameter: str
    value: float
    status: str
    note: str


def _near(value: float, bound: float, relative: float = 0.02) -> bool:
    scale = max(abs(bound), 1.0)
    return abs(value - bound) <= relative * scale


def load_best_result(path: str | Path) -> FitResult:
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    return FitResult(**payload)


def compute_diagnostics(data_path: str | Path, result: FitResult) -> dict[str, float | str]:
    data = load_experimental_data(data_path)
    structure = find_structure(result.structure)
    fixed = FixedParameters()
    sim = dense_simulation(data, result.params, structure, points=2000)
    if not sim.success:
        raise RuntimeError(sim.message)
    states = sim.states
    feed = np.array([feed_rate(float(t), float(v), result.params, fixed, structure.feed_kind) for t, v in zip(sim.t, states["V"])])
    feed_total_ml = float(np.trapezoid(feed, sim.t))
    glycerol_added_g = feed_total_ml * fixed.Gin / 1000.0
    glycerol_mass_g = states["G"] * states["V"] / 1000.0
    product_mass_mg = states["P"] * states["V"] / 1000.0
    biomass_mass_g = states["X"] * states["V"] / 1000.0
    return {
        "structure": result.structure,
        "score": result.score,
        "rmse_X": result.rmse_X,
        "rmse_S": result.rmse_S,
        "rmse_P": result.rmse_P,
        "feed_total_ml": feed_total_ml,
        "glycerol_added_g": glycerol_added_g,
        "glycerol_max_g_l": float(np.max(states["G"])),
        "glycerol_final_g_l": float(states["G"][-1]),
        "glycerol_mass_max_g": float(np.max(glycerol_mass_g)),
        "product_max_mg_l": float(np.max(states["P"])),
        "product_final_mg_l": float(states["P"][-1]),
        "product_mass_max_mg": float(np.max(product_mass_mg)),
        "biomass_max_g_l": float(np.max(states["X"])),
        "biomass_final_g_l": float(states["X"][-1]),
        "biomass_mass_final_g": float(biomass_mass_g[-1]),
        "do_min_mg_l": float(np.min(states["O"])),
        "do_max_mg_l": float(np.max(states["O"])),
        "volume_final_ml": float(states["V"][-1]),
    }


def audit_parameters(result: FitResult) -> list[AuditRow]:
    p = result.params
    rows = [
        AuditRow("qS_max", p.get("qS_max", np.nan), "plausible", "Specific glucose uptake around 0.07 g/g/h is slow but reasonable for a secondary-metabolite phase."),
        AuditRow("Yxs", p.get("Yxs", np.nan), "plausible-low", "0.20 gX/gS is lower than purely growth-oriented cultures but plausible when substrate supports maintenance/product formation."),
        AuditRow("Ks", p.get("Ks", np.nan), "plausible", "7 g/L is high-affinity-poor Monod behavior; acceptable as an empirical glucose depletion shape."),
        AuditRow("Xmax", p.get("Xmax", np.nan), "weakly identifiable", "Fitted carrying capacity is much higher than observed X, so it acts mostly as a nonbinding cap."),
        AuditRow("F_low", p.get("F_low", np.nan), "check operation", "mL/h feed rate; plausible only if feed was truly near 20 mL/h from 50 h."),
        AuditRow("F_high", p.get("F_high", np.nan), "check operation", "mL/h feed rate; pushes final volume to Vmax, so it is operation-identifiability sensitive."),
        AuditRow("mumaxG", p.get("mumaxG", np.nan), "plausible", "0.017 h^-1 is slow glycerol-supported growth, consistent with production phase rather than rapid growth."),
        AuditRow("qG_max", p.get("qG_max", np.nan), "plausible", "0.047 g glycerol/gX/h is moderate."),
        AuditRow("KG", p.get("KG", np.nan), "suspicious-low", "Very low KG makes glycerol uptake almost saturated whenever glycerol is present; likely compensating for no glycerol measurements."),
        AuditRow("Yps_G", p.get("Yps_G", np.nan), "suspicious-low", "Near lower bound; model says glycerol mostly supports growth/energy, not direct product yield."),
        AuditRow("alpha", p.get("alpha", np.nan), "empirical", "Large growth-associated product coefficient; units depend on model form and should not be interpreted as a pure yield."),
        AuditRow("beta", p.get("beta", np.nan), "plausible-empirical", "Non-growth-associated production term is moderate in this empirical scaling."),
        AuditRow("kdP", p.get("kdP", np.nan), "suspicious-high", "Near upper bound; half-life about 17 h, likely compensates for product decline after 144 h."),
        AuditRow("K_low", p.get("K_low", np.nan), "at-bound", "Near upper bound; low-substrate activation is broad and may be structurally too flexible."),
        AuditRow("kd_X", p.get("kd_X", np.nan), "plausible", "0.0066 h^-1 is a reasonable slow decay/maintenance loss."),
        AuditRow("ms", p.get("ms", np.nan), "plausible-low", "Low maintenance term after separating qS from growth."),
    ]
    for row in rows:
        value = row.value
        if not np.isfinite(value):
            continue
        if row.parameter == "K_low" and _near(value, 10.0):
            rows.append(AuditRow("K_low_bound_flag", value, "at upper bound", "Refit with wider/product alternative or fix activation from process knowledge."))
        if row.parameter == "Yps_G" and _near(value, 0.1):
            rows.append(AuditRow("Yps_G_bound_flag", value, "at lower bound", "Direct product-from-glycerol yield is not supported by available X/S/P data."))
        if row.parameter == "kdP" and _near(value, 0.04):
            rows.append(AuditRow("kdP_bound_flag", value, "near upper bound", "Product degradation is probably absorbing the late product drop."))
    return rows


def write_audit_report(data_path: str | Path, best_path: str | Path, output_path: str | Path) -> None:
    result = load_best_result(best_path)
    diagnostics = compute_diagnostics(data_path, result)
    rows = audit_parameters(result)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Parameter Plausibility Audit",
        "",
        "## Model Diagnostics",
    ]
    for key, value in diagnostics.items():
        if isinstance(value, float):
            lines.append(f"- {key}: {value:.6g}")
        else:
            lines.append(f"- {key}: {value}")
    lines.extend([
        "",
        "## DO Interpretation",
        "- The fitted model uses `oxygen_kind='controlled'`, so DO is an imposed setpoint, not a prediction.",
        "- The imposed controlled DO setpoint is 30% of saturation: 2.4 mg/L when `O_sat = 8 mg/L`.",
        "- Because no DO measurements are available, KLa/OUR parameters are not identifiable from X/S/P alone.",
        "- This is defensible only if the experiment maintained about 30% DO; otherwise use the measured setpoint or remove DO from the plotted predictive variables.",
        "",
        "## Glycerol Interpretation",
        "- The model does not generate glycerol; it accumulates because the inferred feed adds concentrated glycerol faster than cells consume it.",
        "- Current feed adds about 100 g glycerol total and predicts a maximum residual glycerol around 23 g/L.",
        "- Without measured glycerol or true feed records, this is weakly identifiable. Treat residual glycerol as a hypothesis, not a validated state.",
        "",
        "## Literature Anchors Checked",
        "- Yen and Hsiao, 2013, Journal of Bioscience and Bioengineering: Effects of dissolved oxygen level on rapamycin production by pellet-form of Streptomyces hygroscopicus. Confirms DO level matters for rapamycin, so an arbitrary DO trajectory should not be over-interpreted.",
        "- Kojima, Cheng, Mohan and Demain, 1995, Journal of Industrial Microbiology: Carbon source nutrition of rapamycin biosynthesis in Streptomyces hygroscopicus. Confirms carbon source choice is a known determinant of rapamycin biosynthesis.",
        "- Chen et al., 1999/2008, Process Biochemistry: rapamycin process-control and fed-batch/DCO2 work. Confirms fed-batch/process-control context exists for rapamycin fermentation, but our feed profile still needs operation data or glycerol measurements.",
        "",
        "## Parameter Flags",
        "| Parameter | Value | Status | Note |",
        "|---|---:|---|---|",
    ])
    for row in rows:
        value = "nan" if not np.isfinite(row.value) else f"{row.value:.6g}"
        lines.append(f"| {row.parameter} | {value} | {row.status} | {row.note} |")
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    write_audit_report(
        root / "dev_notebooks" / "rapamycin_data.csv",
        root / "outputs" / "best_parameters.json",
        root / "outputs" / "parameter_audit.md",
    )


if __name__ == "__main__":
    main()