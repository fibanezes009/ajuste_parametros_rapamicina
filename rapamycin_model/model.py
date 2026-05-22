from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from .data import ExperimentalData


STATE_NAMES = ("X", "S", "G", "P", "O", "V")


@dataclass(frozen=True)
class FixedParameters:
    Sin: float = 0.0
    Gin: float = 100.0
    Oin: float = 0.0
    O_sat: float = 8.0
    O_control_fraction: float = 0.30
    KLa: float = 50.0
    Kop: float = 0.35
    qO2_max: float = 128.0
    mo: float = 0.05
    O0: float = 2.4
    G0: float = 0.0
    V0: float = 2000.0
    Vmax: float = 3000.0
    t_feed_start: float = 50.0
    t_feed_end: float = 140.0


@dataclass(frozen=True)
class SimulationResult:
    success: bool
    t: np.ndarray
    y: np.ndarray
    message: str = ""

    @property
    def states(self) -> dict[str, np.ndarray]:
        return {name: self.y[index] for index, name in enumerate(STATE_NAMES)}


def smooth_step(x: float, x0: float, k: float = 0.5) -> float:
    z = np.clip(k * (x - x0), -80.0, 80.0)
    return float(1.0 / (1.0 + np.exp(-z)))


def low_substrate_activation(S: float, K_low: float) -> float:
    K_low = max(K_low, 1e-9)
    return float(K_low / (K_low + max(S, 0.0)))


def feed_rate(t: float, V: float, params: dict[str, float], fixed: FixedParameters, feed_kind: str) -> float:
    remaining_volume = max(fixed.Vmax - V, 0.0)
    if remaining_volume <= 1e-9:
        return 0.0

    if feed_kind == "none":
        return 0.0


    t_start = params.get("t_feed_start", fixed.t_feed_start)
    t_end = params.get("t_feed_end", fixed.t_feed_end)
    if t < t_start or t > t_end:
        return 0.0

    if feed_kind == "constant":
        raw_feed = max(params.get("F_const", 0.0), 0.0)
        return min(raw_feed, remaining_volume * 2.0)
    if feed_kind == "exponential":
        F0 = max(params.get("F0", 0.0), 0.0)
        k_feed = max(params.get("k_feed", 0.0), 0.0)
        raw_feed = float(F0 * np.exp(k_feed * (t - t_start)))
        return min(raw_feed, remaining_volume * 2.0)
    if feed_kind == "two_stage":
        switch_time = params.get("t_feed_switch", 96.0)
        raw_feed = max(params.get("F_low", 0.0), 0.0) if t <= switch_time else max(params.get("F_high", 0.0), 0.0)
        return min(raw_feed, remaining_volume * 2.0)

    raise ValueError(f"Unknown feed kind: {feed_kind}")


def fedbatch_rhs(
    t: float,
    y: np.ndarray,
    params: dict[str, float],
    fixed: FixedParameters,
    structure: Any,
) -> list[float]:
    X, S, G, P, O, V = y
    X = max(float(X), 1e-9)
    S = max(float(S), 0.0)
    G = max(float(G), 0.0)
    P = max(float(P), 0.0)
    O = max(float(O), 0.0)
    V = max(float(V), 1e-6)

    F = feed_rate(t, V, params, fixed, structure.feed_kind)
    D = F / V

    mumax = params.get("mumax", params.get("qS_max", 0.05) * params.get("Yxs", 0.2))
    Ks = params["Ks"]
    Xmax = params["Xmax"]
    mu_s = mumax * S / (Ks + S + 1e-12)
    qS = mu_s / max(params.get("Yxs", 1.0), 1e-9)

    if structure.growth_kind in {"yield_uptake", "uptake_plus_glycerol"}:
        qS = params["qS_max"] * S / (Ks + S + 1e-12)
        mu_s = params["Yxs"] * qS

    KG = params.get("KG", 3.0)
    mumaxG = params.get("mumaxG", 0.0)
    mu_g = mumaxG * G / (KG + G + 1e-12)

    if structure.growth_kind in {"glucose_only", "yield_uptake"}:
        mu_g = 0.0
    elif structure.growth_kind == "uptake_plus_glycerol":
        pass
    elif structure.growth_kind == "diauxic":
        KiS = params.get("KiS", 1.0)
        mu_g *= KiS / (KiS + S + 1e-12)
    elif structure.growth_kind != "additive":
        raise ValueError(f"Unknown growth kind: {structure.growth_kind}")

    mu = (mu_s + mu_g) * max(0.0, 1.0 - X / Xmax)
    qG_max = params.get("qG_max", 0.0)
    qG = qG_max * G / (KG + G + 1e-12)
    if structure.growth_kind == "diauxic":
        KiS = params.get("KiS", 1.0)
        qG *= KiS / (KiS + S + 1e-12)

    Yxs = params["Yxs"]
    ms = params["ms"]
    kd_X = params["kd_X"]

    dXdt = mu * X - kd_X * X - D * X
    raw_dSdt = -qS * X - ms * X + D * (fixed.Sin - S)
    dSdt = 0.0 if S <= 1e-9 and raw_dSdt < 0.0 else raw_dSdt
    dGdt = -qG * X + D * (fixed.Gin - G)

    fO2 = O / (fixed.Kop + O + 1e-12)
    alpha = params.get("alpha", 0.0)
    beta = params.get("beta", 0.0)
    Yps_G = params.get("Yps_G", 0.0)

    if structure.product_kind == "lp":
        activation = 1.0
        prod = alpha * mu * X + beta * X
    elif structure.product_kind == "low_substrate":
        activation = low_substrate_activation(S, params.get("K_low", 1.0))
        prod = alpha * mu * X + beta * X * activation + Yps_G * qG * X * activation
    elif structure.product_kind == "biomass_threshold":
        activation = smooth_step(X, params.get("X_lag", 6.0), k=params.get("k_lag", 1.0))
        prod = alpha * mu * X + beta * X * activation + Yps_G * qG * X * activation
    elif structure.product_kind == "glycerol":
        activation = 1.0
        prod = alpha * mu * X + beta * X + Yps_G * qG * X
    else:
        raise ValueError(f"Unknown product kind: {structure.product_kind}")

    if structure.oxygen_limited_product:
        prod *= fO2

    kdP = params.get("kdP", 0.0)
    if structure.degradation_kind == "none":
        degradation = 0.0
    elif structure.degradation_kind == "continuous":
        degradation = kdP * P
    elif structure.degradation_kind == "late_smooth":
        degradation = kdP * smooth_step(t, params.get("t_deg", 150.0), k=0.15) * P
    else:
        raise ValueError(f"Unknown degradation kind: {structure.degradation_kind}")

    dPdt = prod - degradation - D * P

    if structure.oxygen_kind == "controlled":
        dOdt = 10.0 * (fixed.O_sat * fixed.O_control_fraction - O)
    elif structure.oxygen_kind == "transfer":
        OUR = fixed.qO2_max * (mu / max(mumax, 1e-9)) * X + fixed.mo * X
        dOdt = fixed.KLa * (fixed.O_sat - O) - OUR + D * (fixed.Oin - O)
        if O <= 1e-6 and dOdt < 0.0:
            dOdt = 0.0
    else:
        raise ValueError(f"Unknown oxygen kind: {structure.oxygen_kind}")

    return [dXdt, dSdt, dGdt, dPdt, dOdt, F]


def initial_state(data: ExperimentalData, fixed: FixedParameters) -> np.ndarray:
    X0, S0, P0 = data.y0_observed
    return np.array([X0, S0, fixed.G0, P0, fixed.O0, fixed.V0], dtype=float)


def simulate(
    data: ExperimentalData,
    params: dict[str, float],
    structure: Any,
    fixed: FixedParameters | None = None,
    t_eval: np.ndarray | None = None,
) -> SimulationResult:
    fixed = fixed or FixedParameters()
    t_eval = np.asarray(data.t if t_eval is None else t_eval, dtype=float)
    y0 = initial_state(data, fixed)
    try:
        sol = solve_ivp(
            fun=lambda t, y: fedbatch_rhs(t, y, params, fixed, structure),
            t_span=(float(t_eval[0]), float(t_eval[-1])),
            y0=y0,
            method="RK45",
            t_eval=t_eval,
            rtol=1e-5,
            atol=1e-7,
            max_step=1.0,
        )
    except Exception as exc:
        return SimulationResult(False, t_eval, np.full((len(STATE_NAMES), len(t_eval)), np.nan), str(exc))

    if not sol.success or sol.y.shape[1] != len(t_eval):
        message = sol.message if hasattr(sol, "message") else "integration failed"
        return SimulationResult(False, t_eval, np.full((len(STATE_NAMES), len(t_eval)), np.nan), message)

    return SimulationResult(True, sol.t, sol.y, sol.message)


def dense_simulation(data: ExperimentalData, params: dict[str, float], structure: Any, points: int = 400) -> SimulationResult:
    t_eval = np.linspace(float(data.t[0]), float(data.t[-1]), points)
    return simulate(data, params, structure, t_eval=t_eval)


def original_student_params() -> dict[str, float]:
    return {
        "mumax": 0.097,
        "Xmax": 15.0,
        "Yxs": 1.009078,
        "ms": 0.015955,
        "kd_X": 0.007558,
        "X_lag": 6.0,
        "kdP": 0.014,
        "Ks": 8.0,
        "t_deg": 150.0,
        "alpha": 0.0058,
        "beta": 1.1583,
        "qG_max": 0.05,
        "KG": 3.2,
        "Yps_G": 24.8,
        "mumaxG": 0.07,
        "F0": 4.0,
        "k_feed": 0.020,
    }


def simulate_original_student_model(data: ExperimentalData, points: int = 400) -> SimulationResult:
    t_eval = np.linspace(float(data.t[0]), float(data.t[-1]), points)
    params = original_student_params()
    fixed = FixedParameters()
    y0 = np.array([0.5, 27.0, 0.0, 0.0, 8.0, 2000.0], dtype=float)

    def rhs(t: float, y: np.ndarray) -> list[float]:
        X, S, G, P, O, V = y
        X = max(float(X), 1e-9)
        S = max(float(S), 0.0)
        G = max(float(G), 0.0)
        P = max(float(P), 0.0)
        O = max(float(O), 0.0)
        V = max(float(V), 1e-6)

        F = 0.0
        if fixed.t_feed_start <= t <= fixed.t_feed_end:
            F = params["F0"] * np.exp(params["k_feed"] * (t - fixed.t_feed_start))
        D = F / V

        mu_S = params["mumax"] * S / (params["Ks"] + S + 1e-12)
        mu_G = params["mumaxG"] * G / (params["KG"] + G + 1e-12)
        mu = max((mu_S + mu_G) * (1.0 - X / params["Xmax"]), 0.0)
        qG = params["qG_max"] * G / (params["KG"] + G + 1e-12)
        h_lag = smooth_step(X, params["X_lag"])
        h_deg = smooth_step(t, params["t_deg"], k=0.15)
        fO2 = O / (fixed.Kop + O + 1e-12)

        dXdt = mu * X - 0.01 * params["kd_X"] * X - D * X
        if S > 0.0:
            dSdt = -(mu / params["Yxs"]) * X - params["ms"] * X + D * (fixed.Sin - S)
        else:
            dSdt = D * (fixed.Sin - S)
        dGdt = -qG * X + D * (fixed.Gin - G)
        dPdt = (
            (params["alpha"] * mu + params["beta"] * X * h_lag) * fO2
            + params["Yps_G"] * qG * X * fO2
            - params["kdP"] * h_deg * P
            - D * P
        )
        OUR = fixed.qO2_max * (mu / max(params["mumax"], 1e-9)) * X + fixed.mo * X
        dOdt = fixed.KLa * (fixed.O_sat - O) - OUR + D * (fixed.Oin - O)
        if O <= 1e-6 and dOdt < 0.0:
            dOdt = 0.0
        return [dXdt, dSdt, dGdt, dPdt, dOdt, F]

    try:
        sol = solve_ivp(
            fun=rhs,
            t_span=(float(t_eval[0]), float(t_eval[-1])),
            y0=y0,
            method="RK45",
            t_eval=t_eval,
            rtol=1e-5,
            atol=1e-7,
            max_step=1.0,
        )
    except Exception as exc:
        return SimulationResult(False, t_eval, np.full((len(STATE_NAMES), len(t_eval)), np.nan), str(exc))

    if not sol.success or sol.y.shape[1] != len(t_eval):
        return SimulationResult(False, t_eval, np.full((len(STATE_NAMES), len(t_eval)), np.nan), sol.message)
    return SimulationResult(True, sol.t, sol.y, sol.message)