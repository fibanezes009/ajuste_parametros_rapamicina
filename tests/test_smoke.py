from __future__ import annotations

from pathlib import Path
import unittest

import numpy as np

from rapamycin_model.data import load_experimental_data
from rapamycin_model.fit import fit_one_start, residual_vector
from rapamycin_model.model import FixedParameters, simulate
from rapamycin_model.structures import candidate_structures


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "dev_notebooks" / "rapamycin_data.csv"


class SmokeTests(unittest.TestCase):
    def test_loads_decimal_comma_data(self) -> None:
        data = load_experimental_data(DATA_PATH)
        self.assertEqual(len(data.t), 8)
        self.assertAlmostEqual(data.X[0], 5.0)
        self.assertAlmostEqual(data.S[0], 27.0)
        self.assertAlmostEqual(data.P[0], 0.0)

    def test_initial_simulation_is_finite(self) -> None:
        data = load_experimental_data(DATA_PATH)
        structure = candidate_structures()[0]
        params = structure.vector_to_params(structure.initial_vector)
        result = simulate(data, params, structure)
        self.assertTrue(result.success, result.message)
        self.assertTrue(np.all(np.isfinite(result.y)))
        self.assertAlmostEqual(result.y[0, 0], data.X[0])
        self.assertAlmostEqual(result.y[1, 0], data.S[0])
        self.assertAlmostEqual(result.y[3, 0], data.P[0])
        self.assertLessEqual(np.max(result.y[5]), 3000.0 + 1e-3)

    def test_residual_is_finite(self) -> None:
        data = load_experimental_data(DATA_PATH)
        structure = candidate_structures()[0]
        residuals = residual_vector(structure.initial_vector, structure, data)
        self.assertTrue(np.all(np.isfinite(residuals)))

    def test_controlled_do_setpoint_is_30_percent(self) -> None:
        data = load_experimental_data(DATA_PATH)
        structure = next(item for item in candidate_structures() if item.oxygen_kind == "controlled")
        params = structure.vector_to_params(structure.initial_vector)
        result = simulate(data, params, structure)
        self.assertTrue(result.success, result.message)
        expected = FixedParameters().O_sat * FixedParameters().O_control_fraction
        self.assertAlmostEqual(result.y[4, -1], expected, places=3)

    def test_evaluate_only_fit_result(self) -> None:
        for structure in candidate_structures():
            with self.subTest(structure=structure.name):
                result = fit_one_start(str(DATA_PATH), structure, seed=20260522, start_index=0, max_nfev=0)
                self.assertTrue(result.success, result.message)
                self.assertTrue(np.isfinite(result.score))


if __name__ == "__main__":
    unittest.main()