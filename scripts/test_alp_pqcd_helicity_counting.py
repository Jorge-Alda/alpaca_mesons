"""Unit tests for the helicity and chirality counting of exclusive ALP decays.

Run: .venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_helicity_counting.py
"""
import contextlib
import io
import itertools
import unittest

import sympy as sp

from derive_alp_pqcd_helicity_counting import (
    HALF,
    HADRONS,
    derive,
    is_zero_matrix,
    minimal_additional_flips,
)


def entry(table, channel, coupling):
    for row in table:
        if row["channel"] == channel:
            return row["couplings"][coupling]
    raise KeyError(channel)


class HelicityCountingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with contextlib.redirect_stdout(io.StringIO()):
            cls.results = derive()
        cls.table = cls.results["table"]

    # Dirac algebra and distribution amplitudes -------------------------------------------
    def test_vertex_chirality(self):
        chirality = self.results["vertex_chirality"]
        self.assertEqual(chirality["vector gamma^mu (gluon, photon, c_q^V current)"], "preserving")
        self.assertEqual(chirality["axial gamma^mu gamma_5 (c_q^A current)"], "preserving")
        self.assertEqual(chirality["scalar 1 (quark mass, c_q^S term)"], "flipping")
        self.assertEqual(chirality["pseudoscalar i gamma_5 (c_q^P term)"], "flipping")
        self.assertEqual(chirality["tensor sigma^{mu nu}"], "flipping")

    def test_spinors_helicity_equals_chirality(self):
        for helicity, properties in self.results["spinor_properties"].items():
            self.assertTrue(properties["quark_on_shell"] and properties["antiquark_on_shell"])
            self.assertEqual(properties["quark_chirality_eigenvalue"], 2 * helicity)
            self.assertEqual(properties["quark_spin_z_eigenvalue"], 2 * helicity)
            # antiquark: physical spin opposite to the Sigma_z eigenvalue of v
            self.assertEqual(properties["antiquark_spin_z_eigenvalue"], -2 * helicity)
            self.assertEqual(properties["antiquark_chirality_eigenvalue"], -2 * helicity)

    def test_projector_helicity_content(self):
        content = self.results["projector_content"]
        for name in ("P (twist 2)", "V_L (twist 2)"):
            self.assertEqual(sorted(content[name]["collinear_pairs"]), [(-HALF, HALF), (HALF, -HALF)])
            self.assertEqual(content[name]["meson_helicities"], [0])
        self.assertEqual(content["V_T(+1) (twist 2)"]["collinear_pairs"], [(HALF, HALF)])
        self.assertEqual(content["V_T(+1) (twist 2)"]["meson_helicities"], [1])
        self.assertEqual(content["V_T(-1) (twist 2)"]["collinear_pairs"], [(-HALF, -HALF)])
        self.assertEqual(content["V_T(-1) (twist 2)"]["meson_helicities"], [-1])

    def test_twist_three_pseudoscalar_is_chirality_odd_and_not_collinear(self):
        content = self.results["projector_content"]["P (twist 3, pseudoscalar density)"]
        self.assertIsNone(content["collinear_decomposition"])
        self.assertEqual(sorted(content["chirality_block_pairs"]), [(-HALF, -HALF), (HALF, HALF)])

    def test_line_rule(self):
        line_rule = self.results["line_rule"]
        self.assertEqual(line_rule[0], {(HALF, -HALF), (-HALF, HALF)})
        self.assertEqual(line_rule[1], {(HALF, HALF), (-HALF, -HALF)})

    # Ward identities and invariant couplings --------------------------------------------
    def test_ward_operator_identities(self):
        self.assertTrue(is_zero_matrix(self.results["ward"]["axial_residual"]))
        self.assertTrue(is_zero_matrix(self.results["ward"]["vector_residual"]))
        self.assertTrue(is_zero_matrix(self.results["mass_term_residual"]))

    def test_derivative_vertex_reduces_to_flip_vertex_on_shell(self):
        residuals = self.results["open_line_residuals"]
        self.assertEqual(len(residuals), 8)
        for key, residual in residuals.items():
            with self.subTest(key=key):
                self.assertTrue(is_zero_matrix(residual))

    def test_effective_vertex_depends_only_on_invariant_combinations(self):
        effective = self.results["effective_vertex"]
        symbols = effective["symbols"]
        gamma5 = effective["gamma5_coefficient_invariant"]
        unit = effective["unit_coefficient_invariant"]
        for coefficient in (gamma5, unit):
            for raw in ("c^A", "c^P", "c^V", "c^S"):
                self.assertNotIn(symbols[raw], coefficient.free_symbols)
        mass_i, mass_j = symbols["m_i"], symbols["m_j"]
        self.assertEqual(sp.expand(gamma5 - symbols["c^AP"] * (mass_i + mass_j)), 0)
        self.assertEqual(sp.expand(unit - symbols["c^VS"] * (mass_i - mass_j)), 0)
        # shift invariance c^A -> c^A + k, c^P -> c^P + k (and the same for V, S)
        shift = sp.Symbol("kappa")
        raw_gamma5 = effective["gamma5_coefficient"]
        shifted = raw_gamma5.subs({symbols["c^A"]: symbols["c^A"] + shift, symbols["c^P"]: symbols["c^P"] + shift})
        self.assertEqual(sp.expand(shifted - raw_gamma5), 0)
        raw_unit = effective["unit_coefficient"]
        shifted = raw_unit.subs({symbols["c^V"]: symbols["c^V"] + shift, symbols["c^S"]: symbols["c^S"] + shift})
        self.assertEqual(sp.expand(shifted - raw_unit), 0)

    def test_flip_vertices_vanish_for_massless_or_degenerate_quarks(self):
        effective = self.results["effective_vertex"]
        symbols = effective["symbols"]
        self.assertEqual(effective["gamma5_coefficient_invariant"].subs({symbols["m_i"]: 0, symbols["m_j"]: 0}), 0)
        self.assertEqual(effective["unit_coefficient_invariant"].subs(symbols["m_j"], symbols["m_i"]), 0)

    def test_coupling_properties(self):
        properties = self.results["coupling_properties"]
        self.assertEqual(properties["c_GA"], dict(alp_vertex_flips=0, quark_mass_power=0, source_parity="pseudoscalar"))
        self.assertEqual(properties["c_q^AP"], dict(alp_vertex_flips=1, quark_mass_power=1, source_parity="pseudoscalar"))
        self.assertEqual(properties["c_q^VS"], dict(alp_vertex_flips=1, quark_mass_power=1, source_parity="scalar"))

    # Exact two-body constraints --------------------------------------------------------
    def test_two_body_angular_momentum(self):
        for final_state, by_key in self.results["two_body_amplitudes"].items():
            for key, by_helicity in by_key.items():
                for (first, second), values in by_helicity.items():
                    if first != second:
                        with self.subTest(final_state=final_state, key=key, helicities=(first, second)):
                            self.assertTrue(all(value == 0 for value in values))

    def test_vector_pair_helicity_amplitudes(self):
        amplitudes = self.results["two_body_amplitudes"]["VV"]
        with_epsilon = amplitudes["with_levi_civita"]
        self.assertEqual(with_epsilon[(0, 0)][0], 0)  # longitudinal pair needs no epsilon: zero
        self.assertNotEqual(with_epsilon[(1, 1)][0], 0)
        self.assertEqual(sp.simplify(with_epsilon[(1, 1)][0] + with_epsilon[(-1, -1)][0]), 0)
        without_epsilon = amplitudes["without_levi_civita"]
        self.assertNotEqual(without_epsilon[(0, 0)][0], 0)
        self.assertEqual(sp.simplify(without_epsilon[(1, 1)][0] - without_epsilon[(-1, -1)][0]), 0)
        self.assertEqual(without_epsilon[(1, 1)][1], 0)  # (eps1.p2)(eps2.p1) is longitudinal only

    def test_baryon_pair_same_helicity_only(self):
        amplitudes = self.results["two_body_amplitudes"]["BBbar"]
        for parity in ("scalar", "pseudoscalar"):
            self.assertNotEqual(sp.simplify(amplitudes[parity][(HALF, HALF)][0]), 0)
            self.assertEqual(amplitudes[parity][(HALF, -HALF)][0], 0)

    # Channel classification ------------------------------------------------------------
    def test_transverse_vector_pairs(self):
        for coupling in ("c_GA", "c_q^AP", "c_q^VS"):
            self.assertEqual(entry(self.table, "a -> V_T(+1) V_T(-1)", coupling)["status"], "forbidden (angular momentum)")
            self.assertEqual(entry(self.table, "a -> V_L V_T(+1)", coupling)["status"], "forbidden (angular momentum)")
            for channel in ("a -> V_T(+1) V_T(+1)", "a -> V_T(-1) V_T(-1)"):
                result = entry(self.table, channel, coupling)
                self.assertEqual(result["status"], "suppressed")
                self.assertEqual(result["quark_mass_power"] + result["hadronic_scale_power"], 2)
                self.assertEqual(result["width_power"], -5)
        self.assertEqual(entry(self.table, "a -> V_T(+1) V_T(+1)", "c_GA")["hadronic_scale_power"], 2)

    def test_longitudinal_vector_pair(self):
        for coupling in ("c_GA", "c_q^AP"):
            self.assertEqual(entry(self.table, "a -> V_L V_L", coupling)["status"], "forbidden (parity)")
        result = entry(self.table, "a -> V_L V_L", "c_q^VS")
        self.assertEqual((result["quark_mass_power"], result["hadronic_scale_power"]), (1, 1))

    def test_no_vector_pair_is_leading(self):
        for row in self.table:
            if row["channel"].count("V_") == 2:
                for coupling, result in row["couplings"].items():
                    self.assertNotEqual(result["status"], "leading")

    def test_pseudoscalar_channels(self):
        self.assertEqual(entry(self.table, "a -> P P", "c_GA")["status"], "forbidden (parity)")
        self.assertEqual(entry(self.table, "a -> P P P", "c_GA")["status"], "leading")
        self.assertEqual(entry(self.table, "a -> P P P", "c_GA")["width_power"], -3)
        self.assertEqual(entry(self.table, "a -> P P P P", "c_GA")["status"], "leading")
        self.assertEqual(entry(self.table, "a -> P P P", "c_q^VS")["status"], "forbidden (parity)")
        for channel in ("a -> P P P", "a -> P P P P"):
            result = entry(self.table, channel, "c_q^AP")
            self.assertEqual((result["quark_mass_power"], result["hadronic_scale_power"]), (1, 1))

    def test_vector_pseudoscalar_and_photon_channels(self):
        self.assertEqual(entry(self.table, "a -> V_L P", "c_GA")["status"], "leading")
        self.assertEqual(entry(self.table, "a -> V_L P", "c_q^VS")["status"], "forbidden (parity)")
        self.assertEqual(entry(self.table, "a -> V_T(+1) P", "c_GA")["status"], "forbidden (angular momentum)")
        self.assertEqual(entry(self.table, "a -> V_L P P", "c_GA")["status"], "forbidden (parity)")
        self.assertEqual(entry(self.table, "a -> V_T(+1) P P", "c_GA")["hadronic_scale_power"], 1)
        result = entry(self.table, "a -> V_T(+1) P P", "c_q^AP")
        self.assertEqual((result["quark_mass_power"], result["hadronic_scale_power"]), (1, 0))
        self.assertEqual(entry(self.table, "a -> gamma(+1) P P", "c_GA")["status"], "leading")
        self.assertEqual(entry(self.table, "a -> gamma(+1) P P", "c_GA")["width_power"], -1)

    def test_baryon_pairs_resolve_task_2_1(self):
        self.assertEqual(entry(self.table, "a -> B(+1/2) Bbar(-1/2)", "c_GA")["status"], "forbidden (angular momentum)")
        for coupling in ("c_GA", "c_q^AP", "c_q^VS"):
            for channel in ("a -> B(+1/2) Bbar(+1/2)", "a -> B(-1/2) Bbar(-1/2)"):
                result = entry(self.table, channel, coupling)
                self.assertEqual(result["status"], "suppressed")
                self.assertEqual(result["width_power"], -7)  # counting rule -5 is an upper bound
        self.assertEqual(entry(self.table, "a -> B(+1/2) Bbar(+1/2)", "c_GA")["hadronic_scale_power"], 1)
        self.assertEqual(entry(self.table, "a -> B(+1/2) Bbar(+1/2)", "c_q^AP")["hadronic_scale_power"], 0)

    # Helicity sum rule and chirality consistency ---------------------------------------
    def _all_meson_channels(self, maximum):
        names = ["P", "V_L", "V_T(+1)", "V_T(-1)"]
        for size in range(2, maximum + 1):
            yield from itertools.combinations_with_replacement(names, size)
        for baryon in ("B(+1/2)", "B(-1/2)"):
            for antibaryon in ("Bbar(+1/2)", "Bbar(-1/2)"):
                yield (baryon, antibaryon)
                yield (baryon, antibaryon, "P")

    def test_hadron_helicity_sum_rule_for_c_GA(self):
        """With chirality-conserving ALP couplings, the number of extra flips is |sum lambda_i|."""
        content, line_rule = self.results["projector_content"], self.results["line_rule"]
        for hadrons in self._all_meson_channels(4):
            helicity_sum = sum(HADRONS[name]["helicity"] for name in hadrons)
            additional, _ = minimal_additional_flips(hadrons, 0, content, line_rule)
            with self.subTest(hadrons=hadrons):
                self.assertEqual(additional, abs(helicity_sum))

    def test_helicity_rule_with_one_flipping_vertex(self):
        content, line_rule = self.results["projector_content"], self.results["line_rule"]
        for hadrons in self._all_meson_channels(4):
            helicity_sum = abs(sum(HADRONS[name]["helicity"] for name in hadrons))
            additional, _ = minimal_additional_flips(hadrons, 1, content, line_rule)
            with self.subTest(hadrons=hadrons):
                self.assertEqual(additional, 1 if helicity_sum == 0 else helicity_sum - 1)

    def test_chirality_bookkeeping_consistency(self):
        """Every way of joining partons into lines: the number of odd lines has the parity of
        sum lambda_i and is at least |sum lambda_i| (each odd line carries helicity +-1)."""
        content, line_rule = self.results["projector_content"], self.results["line_rule"]
        for hadrons in self._all_meson_channels(3):
            helicity_sum = sum(HADRONS[name]["helicity"] for name in hadrons)
            _, records = minimal_additional_flips(hadrons, 0, content, line_rule)
            for odd_lines, parton_helicity_sum in records:
                with self.subTest(hadrons=hadrons):
                    self.assertEqual(parton_helicity_sum, helicity_sum)
                    self.assertGreaterEqual(odd_lines, abs(helicity_sum))
                    self.assertEqual((odd_lines - helicity_sum) % 2, 0)

    def test_width_powers_follow_counting_rule_minus_suppression(self):
        for row in self.table:
            for result in row["couplings"].values():
                if "width_power" in result:
                    suppression = result["quark_mass_power"] + result["hadronic_scale_power"]
                    self.assertEqual(result["width_power"], row["counting_width_power"] - 2 * suppression)

    def test_flavour_singlet_vector_pseudoscalar_is_charge_conjugation_odd(self):
        for ratio in self.results["vector_pseudoscalar_charge_conjugation"].values():
            self.assertEqual(ratio, -1)


if __name__ == "__main__":
    unittest.main()
