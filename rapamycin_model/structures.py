from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np


@dataclass(frozen=True)
class ParamSpec:
    name: str
    lower: float
    initial: float
    upper: float
    scale: str = "log"


@dataclass(frozen=True)
class ModelStructure:
    name: str
    feed_kind: str
    growth_kind: str
    product_kind: str
    degradation_kind: str
    oxygen_kind: str
    oxygen_limited_product: bool
    specs: tuple[ParamSpec, ...]

    @property
    def names(self) -> tuple[str, ...]:
        return tuple(spec.name for spec in self.specs)

    @property
    def lower_bounds(self) -> np.ndarray:
        return np.array([spec.lower for spec in self.specs], dtype=float)

    @property
    def upper_bounds(self) -> np.ndarray:
        return np.array([spec.upper for spec in self.specs], dtype=float)

    @property
    def initial_vector(self) -> np.ndarray:
        return np.array([spec.initial for spec in self.specs], dtype=float)

    def vector_to_params(self, vector: Iterable[float]) -> dict[str, float]:
        return {name: float(value) for name, value in zip(self.names, vector)}


COMMON_GROWTH = (
    ParamSpec("mumax", 0.005, 0.05, 0.12),
    ParamSpec("Ks", 0.1, 0.5, 1.0),
    ParamSpec("Yxs", 0.10, 0.25, 0.55),
    ParamSpec("ms", 1e-5, 0.005, 0.03),
    ParamSpec("kd_X", 1e-5, 0.001, 0.015),
    ParamSpec("Xmax", 9.35, 13.0, 25.0),
)

UPTAKE_GROWTH = (
    ParamSpec("qS_max", 0.005, 0.04, 0.08),
    ParamSpec("Ks", 0.1, 0.5, 1.0),
    ParamSpec("Yxs", 0.10, 0.25, 0.55),
    ParamSpec("ms", 1e-5, 0.001, 0.02),
    ParamSpec("kd_X", 1e-5, 0.001, 0.015),
    ParamSpec("Xmax", 9.35, 15.0, 25.0),
)

GLYCEROL = (
    ParamSpec("mumaxG", 0.001, 0.02, 0.06),
    ParamSpec("qG_max", 0.005, 0.03, 0.15),
    ParamSpec("KG", 0.1, 1.0, 10.0),
)

PRODUCT_LP = (
    ParamSpec("alpha", 1.0, 50.0, 250.0),
    ParamSpec("beta", 0.01, 1.0, 10.0),
    ParamSpec("kdP", 1e-6, 0.002, 0.02),
)

PRODUCT_GLYCEROL = (
    ParamSpec("alpha", 1.0, 50.0, 250.0),
    ParamSpec("beta", 0.01, 1.0, 10.0),
    ParamSpec("Yps_G", 0.01, 10.0, 150.0),
    ParamSpec("kdP", 1e-6, 0.002, 0.02),
)

PRODUCT_LOW_SUBSTRATE_SIMPLE = (
    ParamSpec("alpha", 1.0, 50.0, 250.0),
    ParamSpec("beta", 0.01, 1.0, 10.0),
    ParamSpec("K_low", 0.05, 0.5, 3.0),
    ParamSpec("kdP", 1e-6, 0.002, 0.02),
)


def with_specs(*groups: tuple[ParamSpec, ...]) -> tuple[ParamSpec, ...]:
    specs: list[ParamSpec] = []
    seen: set[str] = set()
    for group in groups:
        for spec in group:
            if spec.name not in seen:
                specs.append(spec)
                seen.add(spec.name)
    return tuple(specs)


def candidate_structures() -> list[ModelStructure]:
    fixed_window_exponential = (
        ParamSpec("F0", 0.0, 4.0, 15.0, scale="linear"),
        ParamSpec("k_feed", 0.0, 0.015, 0.04, scale="linear"),
    )
    fixed_window_constant = (
        ParamSpec("F_const", 0.0, 5.0, 20.0, scale="linear"),
    )
    two_stage_feed = (
        ParamSpec("F_low", 0.0, 5.0, 15.0, scale="linear"),
        ParamSpec("F_high", 0.0, 10.0, 20.0, scale="linear"),
        ParamSpec("t_feed_switch", 55.0, 90.0, 125.0, scale="linear"),
    )
    low_s_activation = (ParamSpec("K_low", 0.05, 0.5, 3.0),)
    biomass_activation = (
        ParamSpec("X_lag", 5.0, 6.0, 9.5, scale="linear"),
        ParamSpec("k_lag", 0.1, 1.0, 3.0),
        ParamSpec("t_deg", 120.0, 150.0, 180.0, scale="linear"),
    )
    diauxic = (ParamSpec("KiS", 0.1, 1.0, 10.0),)

    return [
        ModelStructure(
            name="baseline_exponential_additive_threshold",
            feed_kind="exponential",
            growth_kind="additive",
            product_kind="biomass_threshold",
            degradation_kind="late_smooth",
            oxygen_kind="transfer",
            oxygen_limited_product=True,
            specs=with_specs(COMMON_GROWTH, GLYCEROL, PRODUCT_GLYCEROL, fixed_window_exponential, biomass_activation),
        ),
        ModelStructure(
            name="constant_additive_low_substrate",
            feed_kind="constant",
            growth_kind="additive",
            product_kind="low_substrate",
            degradation_kind="continuous",
            oxygen_kind="transfer",
            oxygen_limited_product=True,
            specs=with_specs(COMMON_GROWTH, GLYCEROL, PRODUCT_GLYCEROL, fixed_window_constant, low_s_activation),
        ),
        ModelStructure(
            name="constant_diauxic_low_substrate",
            feed_kind="constant",
            growth_kind="diauxic",
            product_kind="low_substrate",
            degradation_kind="continuous",
            oxygen_kind="transfer",
            oxygen_limited_product=True,
            specs=with_specs(COMMON_GROWTH, GLYCEROL, PRODUCT_GLYCEROL, fixed_window_constant, low_s_activation, diauxic),
        ),
        ModelStructure(
            name="two_stage_diauxic_glycerol_product",
            feed_kind="two_stage",
            growth_kind="diauxic",
            product_kind="glycerol",
            degradation_kind="continuous",
            oxygen_kind="transfer",
            oxygen_limited_product=True,
            specs=with_specs(COMMON_GROWTH, GLYCEROL, PRODUCT_GLYCEROL, two_stage_feed, diauxic),
        ),
        ModelStructure(
            name="no_feed_glucose_only_lp",
            feed_kind="none",
            growth_kind="glucose_only",
            product_kind="lp",
            degradation_kind="continuous",
            oxygen_kind="controlled",
            oxygen_limited_product=False,
            specs=with_specs(COMMON_GROWTH, PRODUCT_LP),
        ),
        ModelStructure(
            name="no_feed_uptake_low_substrate_controlled_do",
            feed_kind="none",
            growth_kind="yield_uptake",
            product_kind="low_substrate",
            degradation_kind="continuous",
            oxygen_kind="controlled",
            oxygen_limited_product=False,
            specs=with_specs(UPTAKE_GROWTH, PRODUCT_LOW_SUBSTRATE_SIMPLE),
        ),
        ModelStructure(
            name="constant_feed_uptake_low_substrate_controlled_do",
            feed_kind="constant",
            growth_kind="yield_uptake",
            product_kind="low_substrate",
            degradation_kind="continuous",
            oxygen_kind="controlled",
            oxygen_limited_product=False,
            specs=with_specs(UPTAKE_GROWTH, PRODUCT_LOW_SUBSTRATE_SIMPLE, fixed_window_constant),
        ),
        ModelStructure(
            name="constant_glycerol_feed_uptake_growth_product",
            feed_kind="constant",
            growth_kind="uptake_plus_glycerol",
            product_kind="low_substrate",
            degradation_kind="continuous",
            oxygen_kind="controlled",
            oxygen_limited_product=False,
            specs=with_specs(UPTAKE_GROWTH, GLYCEROL, PRODUCT_GLYCEROL, fixed_window_constant, low_s_activation),
        ),
        ModelStructure(
            name="two_stage_glycerol_feed_uptake_growth_product",
            feed_kind="two_stage",
            growth_kind="uptake_plus_glycerol",
            product_kind="low_substrate",
            degradation_kind="continuous",
            oxygen_kind="controlled",
            oxygen_limited_product=False,
            specs=with_specs(UPTAKE_GROWTH, GLYCEROL, PRODUCT_GLYCEROL, two_stage_feed, low_s_activation),
        ),
    ]


def random_initial_vector(structure: ModelStructure, rng: np.random.Generator) -> np.ndarray:
    values: list[float] = []
    for spec in structure.specs:
        if spec.scale == "log" and spec.lower > 0.0 and spec.upper > 0.0:
            value = float(np.exp(rng.uniform(np.log(spec.lower), np.log(spec.upper))))
        else:
            value = float(rng.uniform(spec.lower, spec.upper))
        values.append(value)
    return np.array(values, dtype=float)