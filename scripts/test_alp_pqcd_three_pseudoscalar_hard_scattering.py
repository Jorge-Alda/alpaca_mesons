"""Unit tests for the lowest-order hard-scattering amplitude of a -> P1 P2 P3.

Run: .venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_three_pseudoscalar_hard_scattering.py
(about 15-25 minutes: the derivation is executed once in setUpClass).
"""
import contextlib
import io
import itertools
import unittest

import sympy as sp

from derive_alp_pqcd_flavour_projection import meson as flavour_meson
from derive_alp_pqcd_flavour_projection import neutral_hermitian_coupling
from derive_alp_pqcd_three_pseudoscalar_hard_scattering import (
    ALL_FLOWS,
    TEST_POINTS,
    count_tree_solutions,
    evaluate_rational,
    redefined_couplings,
    unreduced_amplitude,
)

CYCLE_FLOWS = [(1, 2, 0), (2, 0, 1)]
TRANSPOSITION_FLOWS = [(0, 2, 1), (2, 1, 0), (1, 0, 2)]
IDENTITY_FLOW = (0, 1, 2)


class ThreePseudoscalarHardScatteringTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from derive_alp_pqcd_three_pseudoscalar_hard_scattering import derive

        with contextlib.redirect_stdout(io.StringIO()):
            cls.results = derive(verbose=False)

    # Order counting and diagram generation ---------------------------------------------
    def test_lowest_order_is_g_s_to_the_fourth(self):
        for alp_vertex in ("alp_two_gluons", "alp_three_gluons", "quark"):
            solutions = count_tree_solutions(alp_vertex, maximum_power=4)
            self.assertEqual(min(solutions), 4)
            self.assertFalse(any(power < 4 for power in solutions))
            self.assertTrue(all(solution["four_gluon_vertices"] == 0 for solution in solutions[4]))

    def test_diagram_counts(self):
        self.assertEqual(self.results["diagram_counts"], {"alp_two_gluons": 15, "alp_three_gluons": 1, "quark": 48})

    def test_colour_zero_and_nonzero_flows(self):
        general = self.results["general_gauge"]
        self.assertEqual(general[IDENTITY_FLOW]["nonzero_colour"], 0)
        self.assertTrue(general[IDENTITY_FLOW]["sum_is_zero"])
        for flow in CYCLE_FLOWS:
            self.assertEqual(general[flow]["nonzero_colour"], 16)
            self.assertFalse(general[flow]["sum_is_zero"])
        for flow in TRANSPOSITION_FLOWS:
            self.assertEqual(general[flow]["nonzero_colour"], 4)
            self.assertFalse(general[flow]["sum_is_zero"])

    # Gauge independence ------------------------------------------------------------------
    def test_gauge_parameter_drops_out_of_every_flow(self):
        for flow, data in self.results["general_gauge"].items():
            self.assertEqual(data["sum_xi_degree"], 0, flow)

    def test_gauge_probe_drops_out_of_every_flow(self):
        for flow, data in self.results["gauge_probe"].items():
            self.assertEqual(data["sum_zeta_degree"], 0, flow)

    def test_gauge_probe_cancels_only_in_the_sum(self):
        # The single-trace flows need the cancellation between diagrams with the
        # quark-gluon, three-gluon and ALP-three-gluon vertices.
        for flow in CYCLE_FLOWS:
            self.assertEqual(self.results["gauge_probe"][flow]["diagrams_zeta_dependent"], 16, flow)

    # Field-redefinition invariance --------------------------------------------------------
    def test_ward_identity_for_quark_vertices(self):
        for (structure, flow), (groups, nonzero_groups, _, _) in self.results["quark_vertex"].items():
            self.assertGreater(groups, 0)
            self.assertEqual(nonzero_groups, 0, (structure, flow))

    def test_axial_current_diagrams_are_nonzero_one_by_one(self):
        nonzero = sum(value[2] for (structure, _), value in self.results["quark_vertex"].items() if structure.startswith("axial"))
        self.assertGreater(nonzero, 0)

    def test_amplitude_unchanged_by_chiral_rotation_and_anomaly_shift(self):
        couplings = {
            "c_G": sp.Symbol("c_G"),
            "c_q^A": neutral_hermitian_coupling("A"),
            "c_q^P": neutral_hermitian_coupling("P"),
            "c_q^V": neutral_hermitian_coupling("V"),
            "c_q^S": neutral_hermitian_coupling("S"),
            "m_q": sp.diag(*sp.symbols("m_u m_d m_s", positive=True)),
        }
        axial_generator = neutral_hermitian_coupling("kappa")
        vector_generator = neutral_hermitian_coupling("delta")
        values = self.results["flow_values_at_test_point"]
        coefficients = self.results["quark_vertex_coefficients"]
        for names in (["K+", "K-", "pi0"], ["eta", "pi+", "pi-"], ["K+", "pi-", "pi0"], ["eta'", "eta'", "eta'"]):
            matrices = [flavour_meson(name).outgoing_matrix for name in names]
            original = unreduced_amplitude(matrices, couplings, values, coefficients)
            transformed = unreduced_amplitude(matrices, redefined_couplings(couplings, axial_generator, vector_generator), values, coefficients)
            self.assertEqual(sp.simplify(transformed - original), 0, names)

    def test_only_c_GA_appears(self):
        couplings = {
            "c_G": sp.Symbol("c_G"),
            "c_q^A": neutral_hermitian_coupling("A"),
            "c_q^P": neutral_hermitian_coupling("P"),
            "c_q^V": neutral_hermitian_coupling("V"),
            "c_q^S": neutral_hermitian_coupling("S"),
            "m_q": sp.diag(*sp.symbols("m_u m_d m_s", positive=True)),
        }
        for names in (["eta", "pi+", "pi-"], ["pi0", "pi+", "pi-"]):
            matrices = [flavour_meson(name).outgoing_matrix for name in names]
            amplitude = unreduced_amplitude(matrices, couplings, self.results["flow_values_at_test_point"], self.results["quark_vertex_coefficients"])
            c_GA = sp.Symbol("c_GA")
            reduced = sp.expand(amplitude.subs(couplings["c_G"], c_GA - couplings["c_q^A"].trace()))
            # only c_GA and the entries (lambda_P)_qq of the physical generators remain
            self.assertTrue(all(symbol == c_GA or symbol.name.startswith("(\\lambda_{") for symbol in reduced.free_symbols), reduced.free_symbols)
            self.assertNotEqual(sp.simplify(reduced), 0)

    def test_mass_vertices_and_mass_insertions_vanish(self):
        for (structure, _), value in self.results["quark_vertex"].items():
            if "mass" in structure or structure.startswith("vector"):
                self.assertEqual(value[2], 0, structure)
        self.assertTrue(all(count == 0 for count in self.results["mass_insertion_nonzero"].values()))

    # Charge conjugation and renaming ---------------------------------------------------
    def test_charge_conjugation(self):
        self.assertTrue(all(self.results["charge_conjugation"].values()))

    def test_renaming_of_mesons(self):
        self.assertTrue(all(self.results["renaming"].values()))

    def test_amplitude_scales_as_inverse_alp_mass_squared(self):
        feynman = self.results["feynman"]
        invariants, fractions = TEST_POINTS[0]
        scaled = tuple(4 * value for value in invariants)
        for flow in CYCLE_FLOWS + TRANSPOSITION_FLOWS:
            value = evaluate_rational(feynman[flow]["numerator"], feynman[flow]["common"], invariants, fractions)
            value_scaled = evaluate_rational(feynman[flow]["numerator"], feynman[flow]["common"], scaled, fractions)
            self.assertNotEqual(value, 0)
            self.assertEqual(sp.simplify(value_scaled - value / 4), 0)

    # Selection rules without isospin symmetry (pqcd-alp-flavour-projection.md) ------------
    G_PARITY_CHANNELS = ("pi0 pi+ pi-", "pi0 pi0 pi0", "eta eta pi0", "eta eta' pi0")
    ALLOWED_CHANNELS = ("K+ K- pi0", "K0 K0bar pi0", "K+ K0bar pi-", "eta pi+ pi-", "eta' eta' eta'")

    def test_charge_and_strangeness_zeros_are_exact(self):
        # zero pointwise in x for general lambda_P, so for any (flavour-dependent) DAs
        for channel in ("pi+ pi0 pi0", "K+ pi- pi0"):
            self.assertEqual(self.results["selection_rules"][channel]["amplitude"], 0, channel)

    def test_g_parity_zeros_hold_only_in_the_isospin_limit(self):
        for channel in self.G_PARITY_CHANNELS:
            data = self.results["selection_rules"][channel]
            self.assertNotEqual(data["charge_even"], 0, channel)  # general lambda_P (m_u != m_d)
            self.assertEqual(data["charge_even_isospin_limit"], 0, channel)  # lambda_pi0 -> lambda_3

    def test_three_pion_amplitude_is_linear_in_the_isospin_breaking_entries(self):
        # A(x) + A(1-x) for pi0 pi+ pi- depends on lambda_pi0 only through (lambda)_uu + (lambda)_dd and (lambda)_ss
        even = self.results["selection_rules"]["pi0 pi+ pi-"]["charge_even"]
        from derive_alp_pqcd_flavour_projection import generator_entry

        entries = [generator_entry("pi0", flavour) for flavour in ("u", "d", "s")]
        self.assertEqual(even.free_symbols, set(entries))
        polynomial = sp.Poly(even, *entries)
        self.assertEqual(polynomial.total_degree(), 1)
        self.assertEqual(polynomial.coeff_monomial(entries[0]), polynomial.coeff_monomial(entries[1]))

    def test_odd_moment_part_of_three_pion_survives_the_isospin_limit(self):
        # odd moments of pi+- multiply A(x) - A(1-x), which is nonzero for lambda_pi0 = lambda_3:
        # the zero of pi0 pi+ pi- needs both lambda_pi0 -> lambda_3 and no odd moments
        self.assertNotEqual(self.results["selection_rules"]["pi0 pi+ pi-"]["charge_odd_isospin_limit"], 0)
        self.assertNotEqual(self.results["selection_rules"]["pi0 pi+ pi-"]["amplitude_isospin_limit"], 0)
        for channel in ("pi0 pi0 pi0", "eta eta pi0", "eta eta' pi0"):  # all-neutral: no odd moments (exact, C)
            self.assertEqual(self.results["selection_rules"][channel]["amplitude_isospin_limit"], 0, channel)

    def test_allowed_channels_nonzero(self):
        for channel in self.ALLOWED_CHANNELS:
            self.assertNotEqual(self.results["selection_rules"][channel]["charge_even_isospin_limit"], 0, channel)

    def test_isospin_zero_relations_hold_only_in_the_limit(self):
        amplitudes = {channel: self.results["selection_rules"][channel] for channel in ("K+ K- pi0", "K0 K0bar pi0", "K+ K0bar pi-")}
        self.assertEqual(sp.simplify(amplitudes["K+ K- pi0"]["amplitude_isospin_limit"] + amplitudes["K0 K0bar pi0"]["amplitude_isospin_limit"]), 0)
        self.assertEqual(sp.simplify(amplitudes["K+ K0bar pi-"]["amplitude_isospin_limit"] - sp.sqrt(2) * amplitudes["K+ K- pi0"]["amplitude_isospin_limit"]), 0)
        self.assertNotEqual(sp.expand(amplitudes["K+ K- pi0"]["amplitude"] + amplitudes["K0 K0bar pi0"]["amplitude"]), 0)

    def test_three_pion_pointwise_antisymmetry_in_the_limit(self):
        data = self.results["selection_rules"]["pi0 pi+ pi-"]
        self.assertNotEqual(data["amplitude_isospin_limit"], 0)
        self.assertEqual(data["charge_even_isospin_limit"], 0)  # A(x) = -A(1-x) for lambda_pi0 = lambda_3

    # Poles at small two-meson invariant mass ----------------------------------------------
    def test_simple_pole_exactly_for_pairs_joined_by_a_quark_line(self):
        from derive_alp_pqcd_three_pseudoscalar_hard_scattering import joined_by_quark_line

        for (flow, pair), order in self.results["pole_orders"].items():
            if flow == IDENTITY_FLOW:
                continue  # T vanishes (colour)
            self.assertEqual(order, 1 if joined_by_quark_line(flow, pair) else 0, (flow, pair))

    def test_poles_in_every_pair_of_the_three_pseudoscalar_channels(self):
        residues = self.results["channel_residues"]
        for channel in self.ALLOWED_CHANNELS + self.G_PARITY_CHANNELS:
            for pair in ((0, 1), (0, 2), (1, 2)):
                self.assertNotEqual(residues[(channel, pair)]["residue"], 0, (channel, pair))
                self.assertTrue(residues[(channel, pair)]["joining_flows_with_nonzero_word"], (channel, pair))
        for channel in self.G_PARITY_CHANNELS:  # the residues of the C-even part are isospin breaking as well
            for pair in ((0, 1), (0, 2), (1, 2)):
                self.assertEqual(residues[(channel, pair)]["residue_charge_even_isospin_limit"], 0, (channel, pair))
        for channel in ("pi+ pi0 pi0", "K+ pi- pi0"):
            for pair in ((0, 1), (0, 2), (1, 2)):
                self.assertEqual(residues[(channel, pair)]["residue"], 0)

    # Helicity rule (pqcd-alp-helicity-counting.md) ---------------------------------------
    def test_helicity_flip_of_one_meson_gives_zero(self):
        self.assertTrue(all(count == 0 for count in self.results["twist_three_nonzero"].values()))

    # End points and convolution ------------------------------------------------------------
    def test_endpoint_powers_recorded_for_all_corners(self):
        for flow, powers in self.results["endpoint"].items():
            self.assertEqual(len(powers), 26)
            for corner, power in powers.items():
                self.assertLessEqual(power, 2 * len(corner) + 2)

    def test_endpoint_convergence_and_power_divergence_for_flat_amplitude(self):
        # phi ~ x(1-x): convergent iff p < 2k; phi not vanishing at the end points: convergent iff p < k.
        # Corners with p = k + 1 exist, so such a DA gives a power divergence 1/delta.
        for flow, powers in self.results["endpoint"].items():
            self.assertEqual(max(power - 2 * len(corner) for corner, power in powers.items()), -1, flow)
            self.assertEqual(max(power - len(corner) for corner, power in powers.items()), 1, flow)

    def test_convolution_values_finite(self):
        for flow, values in self.results["convolution"].items():
            for value in values.values():
                self.assertTrue(abs(value) < float("inf"))


if __name__ == "__main__":
    unittest.main()
