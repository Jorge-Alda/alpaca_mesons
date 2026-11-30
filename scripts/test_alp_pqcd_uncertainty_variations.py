"""Tests for independent partial-width uncertainty variations."""

import unittest

from derive_alp_pqcd_uncertainty_variations import (
    UNCERTAINTY_SOURCES, Variation, evaluate_variations,
)


class WidthVariationTests(unittest.TestCase):
    def test_each_source_starts_from_central_inputs(self):
        central = {source: 1.0 for source in UNCERTAINTY_SOURCES}
        central["cut"] = 1.0
        points = []

        def width(parameters):
            points.append(dict(parameters))
            return sum((index + 1) * parameters[source]
                       for index, source in enumerate(UNCERTAINTY_SOURCES)) + parameters["cut"]

        scenarios = {source: [Variation("up", {source: 2.0})] for source in UNCERTAINTY_SOURCES}
        value, results = evaluate_variations(width, central, scenarios,
                                             [Variation("cut_scan", {"cut": 3.0})])
        self.assertEqual(value, 22.0)
        for index, source in enumerate(UNCERTAINTY_SOURCES):
            self.assertEqual(results[source].upward, float(index + 1))
            self.assertEqual(results[source].downward, 0.0)
        for point in points[1:]:
            self.assertEqual(sum(point[key] != central[key] for key in central), 1)
        self.assertEqual(results["matching_region"].evaluated_widths["cut_scan"], 24.0)

    def test_absent_inputs_are_unavailable(self):
        central, results = evaluate_variations(lambda parameters: parameters["mass"],
                                                {"mass": 1.0}, {}, [])
        self.assertEqual(central, 1.0)
        self.assertTrue(all(value is None for value in results.values()))
        _, results = evaluate_variations(
            lambda parameters: parameters["mass"], {"mass": 1.0},
            {"matching_region": [Variation("match", {"mass": 2.0})]}, [],
        )
        self.assertIsNone(results["matching_region"])

    def test_asymmetric_envelope_and_cut_scan(self):
        central = {"mass": 1.0, "cut": 1.0}
        _, results = evaluate_variations(
            lambda parameters: parameters["mass"] * parameters["cut"], central,
            {"matching_region": [Variation("match", {"mass": 0.8})]},
            [Variation("scan", {"cut": 1.3})],
        )
        self.assertAlmostEqual(results["matching_region"].downward, 0.2)
        self.assertAlmostEqual(results["matching_region"].upward, 0.3)

    def test_unknown_parameters_rejected(self):
        with self.assertRaises(ValueError):
            evaluate_variations(lambda parameters: parameters["mass"], {"mass": 1.0},
                                {"isospin_breaking": [Variation("bad", {"other": 1.0})]}, [])


if __name__ == "__main__":
    unittest.main()
