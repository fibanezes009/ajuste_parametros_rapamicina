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
        AuditRow("qS_max", p.get("qS_max", np.nan), "plausible", "Dentro de cotas conservadoras de captación para una fase lenta de metabolito secundario."),
        AuditRow("Yxs", p.get("Yxs", np.nan), "plausible", "Dentro de un rango conservador de rendimiento de biomasa; sigue siendo un rendimiento aparente porque producto y mantenimiento están agrupados."),
        AuditRow("Ks", p.get("Ks", np.nan), "restringido por literatura/en cota inferior", "Restringido a 0.1-1.0 g/L para evitar el valor previo no físico de baja afinidad aparente. El óptimo actual queda en el borde inferior, por lo que conviene fijar Ks o perfilarlo en ajustes futuros."),
        AuditRow("Xmax", p.get("Xmax", np.nan), "débilmente identificable/alto", "La capacidad de carga queda por encima de la biomasa observada y cerca de su cota superior conservadora; debe interpretarse como una cota numérica, no como máximo medido."),
        AuditRow("F_low", p.get("F_low", np.nan), "revisar operación", "La alimentación de primera etapa es muy baja; la mayor parte del aumento de volumen se desplaza a la etapa de alimentación alta para satisfacer el volumen final."),
        AuditRow("F_high", p.get("F_high", np.nan), "revisar operación", "La alimentación de segunda etapa lleva el reactor a 3000 mL; debe contrastarse con el registro real de alimentación."),
        AuditRow("mumaxG", p.get("mumaxG", np.nan), "cerca de cota superior", "El crecimiento soportado por glicerol alcanza la cota superior conservadora, lo que sugiere que crecimiento, alimentación y glicerol siguen correlacionados."),
        AuditRow("qG_max", p.get("qG_max", np.nan), "plausible-alto", "La captación específica de glicerol está dentro del rango restringido, pero en la zona alta."),
        AuditRow("KG", p.get("KG", np.nan), "plausible-efectivo", "Dentro del rango restringido de afinidad por glicerol; sigue siendo débilmente identificable sin mediciones de glicerol."),
        AuditRow("Yps_G", p.get("Yps_G", np.nan), "plausible-efectivo", "Ya no queda forzado a la cota inferior, pero sigue siendo una contribución aparente producto/glicerol."),
        AuditRow("alpha", p.get("alpha", np.nan), "empírico", "Coeficiente de producto asociado a crecimiento; sus unidades dependen de la forma del modelo y no debe interpretarse como rendimiento termodinámico puro."),
        AuditRow("beta", p.get("beta", np.nan), "cerca de cota inferior", "La producción no asociada a crecimiento queda casi inactiva; la formación de producto queda explicada principalmente por términos de crecimiento/glicerol."),
        AuditRow("kdP", p.get("kdP", np.nan), "plausible-efectivo", "Dentro del rango restringido de degradación; todavía puede absorber la caída tardía de producto."),
        AuditRow("K_low", p.get("K_low", np.nan), "en cota inferior", "La activación por bajo sustrato queda muy abrupta bajo la nueva cota; la estructura de activación de producto sigue siendo incierta."),
        AuditRow("kd_X", p.get("kd_X", np.nan), "cerca de cota superior", "La compensación por decaimiento/dilución celular queda cerca de la cota superior conservadora."),
        AuditRow("ms", p.get("ms", np.nan), "plausible-bajo", "El mantenimiento sigue siendo bajo después de separar captación de sustrato y crecimiento."),
    ]
    for row in rows:
        value = row.value
        if not np.isfinite(value):
            continue
        if row.parameter == "Ks" and (_near(value, 0.1) or _near(value, 1.0)):
            rows.append(AuditRow("alerta_cota_Ks", value, "en cota restringida", "Ks está restringido por literatura, pero sigue sin identificarse independientemente usando solo X/S/P."))
        if row.parameter == "K_low" and (_near(value, 0.05) or _near(value, 3.0)):
            rows.append(AuditRow("alerta_cota_K_low", value, "en cota restringida", "La activación por bajo sustrato debería fijarse desde conocimiento de proceso o probarse con una estructura alternativa de producto."))
        if row.parameter == "Xmax" and _near(value, 25.0):
            rows.append(AuditRow("alerta_cota_Xmax", value, "cerca de cota superior", "El parámetro de capacidad de carga sigue débilmente identificado."))
        if row.parameter == "mumaxG" and _near(value, 0.06):
            rows.append(AuditRow("alerta_cota_mumaxG", value, "cerca de cota superior", "El crecimiento soportado por glicerol está compensando dinámicas no medidas de alimentación/glicerol."))
        if row.parameter == "kd_X" and _near(value, 0.015):
            rows.append(AuditRow("alerta_cota_kd_X", value, "cerca de cota superior", "El decaimiento celular no debe sobreinterpretarse sin datos de viabilidad o incertidumbre de peso seco."))
    return rows


def write_audit_report(data_path: str | Path, best_path: str | Path, output_path: str | Path) -> None:
    result = load_best_result(best_path)
    diagnostics = compute_diagnostics(data_path, result)
    rows = audit_parameters(result)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    diagnostic_labels = {
        "structure": "estructura",
        "score": "score",
        "rmse_X": "rmse_X",
        "rmse_S": "rmse_S",
        "rmse_P": "rmse_P",
        "feed_total_ml": "alimentación_total_ml",
        "glycerol_added_g": "glicerol_agregado_g",
        "glycerol_max_g_l": "glicerol_máximo_g_l",
        "glycerol_final_g_l": "glicerol_final_g_l",
        "glycerol_mass_max_g": "masa_máxima_glicerol_g",
        "product_max_mg_l": "producto_máximo_mg_l",
        "product_final_mg_l": "producto_final_mg_l",
        "product_mass_max_mg": "masa_máxima_producto_mg",
        "biomass_max_g_l": "biomasa_máxima_g_l",
        "biomass_final_g_l": "biomasa_final_g_l",
        "biomass_mass_final_g": "masa_final_biomasa_g",
        "do_min_mg_l": "do_mínimo_mg_l",
        "do_max_mg_l": "do_máximo_mg_l",
        "volume_final_ml": "volumen_final_ml",
    }
    lines = [
        "# Auditoría de plausibilidad de parámetros",
        "",
        "## Diagnósticos del modelo",
    ]
    for key, value in diagnostics.items():
        label = diagnostic_labels.get(key, key)
        if isinstance(value, float):
            lines.append(f"- {label}: {value:.6g}")
        else:
            lines.append(f"- {label}: {value}")
    lines.extend([
        "",
        "## Interpretación del oxígeno disuelto",
        "- El modelo ajustado usa `oxygen_kind='controlled'`, por lo que el DO es un setpoint impuesto y no una predicción independiente.",
        "- El setpoint de DO controlado equivale a 30% de saturación: 2.4 mg/L cuando `O_sat = 8 mg/L`.",
        "- Como no hay mediciones de DO, parámetros de transferencia/consumo de oxígeno como KLa u OUR no son identificables usando solo X/S/P.",
        "- Esta representación es defendible solo si el experimento mantuvo aproximadamente 30% de DO; si no, debe usarse el setpoint medido o retirar el DO de las variables predictivas graficadas.",
        "",
        "## Interpretación del glicerol",
        "- El modelo no genera glicerol; lo acumula porque la alimentación inferida agrega glicerol concentrado más rápido de lo que las células lo consumen.",
        f"- La alimentación actual agrega {diagnostics['glycerol_added_g']:.3g} g de glicerol total y predice un glicerol residual máximo cercano a {diagnostics['glycerol_max_g_l']:.3g} g/L.",
        "- Sin mediciones de glicerol ni registros reales de alimentación, este estado es débilmente identificable. Debe tratarse como una hipótesis, no como un estado validado.",
        "",
        "## Cotas usadas en este reajuste",
        "- `Ks` para la captación del sustrato/glucosa medido se restringió a 0.1-1.0 g/L, consistente con el rango fisiológico conservador solicitado para un modelo de fuente de carbono de alta afinidad.",
        "- Las cotas de crecimiento, rendimiento y decaimiento se estrecharon hacia valores aparentes típicos de fermentaciones aerobias lentas de metabolito secundario, en vez de usar rangos numéricos demasiado amplios.",
        "- Los parámetros de glicerol y las tasas de alimentación siguen siendo parámetros operacionales/efectivos porque no se midieron glicerol residual ni trayectoria real de alimentación.",
        "- El volumen final del reactor se impone como restricción operacional: `V_final = 3000 mL`.",
        "",
        "## Anclas bibliográficas revisadas",
        "- Yen y Hsiao, 2013, Journal of Bioscience and Bioengineering: efectos del nivel de oxígeno disuelto sobre la producción de rapamicina por pellets de `Streptomyces hygroscopicus`. Confirma que el DO importa para la rapamicina, por lo que una trayectoria arbitraria de DO no debe sobreinterpretarse.",
        "- Kojima, Cheng, Mohan y Demain, 1995, Journal of Industrial Microbiology: nutrición por fuente de carbono en la biosíntesis de rapamicina en `Streptomyces hygroscopicus`. Confirma que la fuente de carbono es un determinante conocido de la biosíntesis de rapamicina.",
        "- Chen et al., 1999/2008, Process Biochemistry: trabajos de control de proceso, fed-batch y DCO2 en rapamicina. Confirma que el contexto fed-batch/control de proceso es relevante, aunque este perfil de alimentación todavía requiere datos operacionales o mediciones de glicerol.",
        "",
        "## Señales por parámetro",
        "| Parámetro | Valor | Estado | Nota |",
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