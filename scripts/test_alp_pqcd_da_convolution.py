"""Tests for scripts/derive_alp_pqcd_da_convolution.py.

Run: .venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_da_convolution.py
Run time: about three minutes (the T_H diagrams are generated once, about 10 s).
"""

import math
import unittest
import warnings

import numpy as np
import sympy as sp

warnings.simplefilter("ignore")

import derive_alp_pqcd_da_convolution as convolution  # noqa: E402
import derive_alp_pqcd_three_pseudoscalar_hard_scattering as hard  # noqa: E402

SINGLE_TRACE_FLOW = (1, 2, 0)
TRANSPOSITION_FLOW = (0, 2, 1)
ASYMPTOTIC = [convolution.coefficient_vector({})] * 3


FLAG_SET = "FLAG 2+1+1 masses, B_0 and m_0^2 of Alda:2026nrd"


def ball_parameters(alp_mass=1.0, number_of_points=32, isospin_breaking_inputs=None, charged_pion_odd_moments=None, neutral_kaon_odd_moments=None):
    """Ball:2006wn set at 2 GeV with explicit isospin-breaking inputs (default: the Alda:2026nrd fit) and a_1(pi+)."""
    return convolution.parameters_from_input_set(
        "Ball:2006wn, mu = 2 GeV",
        alpha_s=1.0,
        alp_mass=alp_mass,
        isospin_breaking_inputs=isospin_breaking_inputs or convolution.ISOSPIN_BREAKING_INPUT_SETS[convolution.CENTRAL_ISOSPIN_SET],
        charged_pion_odd_moments=charged_pion_odd_moments or {},
        neutral_kaon_odd_moments=neutral_kaon_odd_moments,
        number_of_points=number_of_points,
    )


class ConvergenceTests(unittest.TestCase):
    def test_asymptotic_convolution_converges_and_matches_hard_scattering_record(self):
        single = {n: 3 * convolution.reduced_flow_integral(SINGLE_TRACE_FLOW, convolution.SYMMETRIC_POINT, ASYMPTOTIC, n) for n in (32, 64)}
        transposition = {n: 3 * convolution.reduced_flow_integral(TRANSPOSITION_FLOW, convolution.SYMMETRIC_POINT, ASYMPTOTIC, n) for n in (64, 96)}
        self.assertLess(abs(single[64] / single[32] - 1), 1e-8)
        self.assertLess(abs(transposition[96] / transposition[64] - 1), 1e-7)
        self.assertAlmostEqual(single[64], -1257.50, delta=0.01)
        self.assertAlmostEqual(transposition[96], -110.3, delta=0.05)

    def test_every_diagram_converges_for_linearly_vanishing_amplitudes(self):
        # corner with k fractions: T ~ lambda^-p, convergent with phi ~ x(1-x) iff p < 2k
        for flow in (SINGLE_TRACE_FLOW, TRANSPOSITION_FLOW):
            for term in hard.diagram_terms(flow, gauge="feynman"):
                if not term["numerator"]:
                    continue
                powers = hard.endpoint_singularity_power(term["numerator"], dict(term["denominator"].factors), hard.REFERENCE_INVARIANTS)
                self.assertTrue(all(p < 2 * len(corner) for corner, p in powers.items()))

    def test_cut_dependence_vanishes_for_asymptotic_amplitude(self):
        values = [
            convolution.integral_tensors(convolution.SYMMETRIC_POINT, 64, basis_functions=(convolution.gegenbauer_basis_functions()[0],), lower=delta, flows=(SINGLE_TRACE_FLOW,))[SINGLE_TRACE_FLOW][0, 0, 0]
            for delta in (1e-4, 1e-5, 0.0)
        ]
        self.assertLess(abs(values[0] / values[2] - 1), 1e-3)
        self.assertLess(abs(values[1] / values[2] - 1), 1e-4)

    def test_flat_amplitude_diverges_as_inverse_cut(self):
        # flat phi = 1: corners with p = k + 1 give a power divergence ~ 1/delta (a logarithmic
        # divergence would grow by a factor of order 1-2 per decade of delta, not 6-10)
        def flat_value(flow, delta):
            tensors = convolution.integral_tensors(convolution.SYMMETRIC_POINT, 96, basis_functions=(convolution.flat_distribution_amplitude,), lower=delta, flows=(flow,))
            return float(np.real(tensors[flow][0, 0, 0]))

        for flow in (SINGLE_TRACE_FLOW, TRANSPOSITION_FLOW):
            self.assertGreater(flat_value(flow, 1e-5) / flat_value(flow, 1e-4), 6.0)
        ratio = flat_value(SINGLE_TRACE_FLOW, 1e-6) / flat_value(SINGLE_TRACE_FLOW, 1e-5)
        self.assertGreater(ratio, 7.0)
        self.assertLess(ratio, 11.0)


class ExactReductionTests(unittest.TestCase):
    def test_fully_exact_diagram_and_reduced_diagrams_agree_with_quadrature(self):
        invariants = (0.9, 1.4, 0.7)
        vectors = [convolution.coefficient_vector({1: 0.05, 2: 0.17}), convolution.coefficient_vector({2: 0.116}), convolution.coefficient_vector({1: -0.0525, 2: 0.106})]
        expressions = convolution.diagram_expressions()[SINGLE_TRACE_FLOW]
        checked_exact = 0
        for index in (1, 2, 12, 15):
            reduced, remaining = convolution.exact_reduction(expressions[index])
            self.assertLess(len(remaining), 3)
            exact_value = convolution.reduced_numerical_value(reduced, remaining, invariants, vectors, 96)
            direct_value = convolution.direct_numerical_value(expressions[index], invariants, vectors, 96)
            self.assertLess(abs(exact_value / direct_value - 1), 1e-9)
            checked_exact += not remaining
        self.assertEqual(checked_exact, 1)

    def test_exact_three_gluon_vertex_diagram_factorizes(self):
        # int_0^1 6x(1-x)[1 + a_1 C_1 + a_2 C_2] / (x(1-x)) dx = 6 (1 + a_2): independent of a_1
        reduced, remaining = convolution.exact_reduction(convolution.diagram_expressions()[SINGLE_TRACE_FLOW][15])
        self.assertEqual(remaining, [])
        symbols = convolution.GEGENBAUER_SYMBOLS
        product = sp.Mul(*[6 * (1 + symbols[m][1]) for m in range(3)])
        ratio = sp.simplify(reduced / product)
        self.assertFalse(ratio.free_symbols & {symbols[m][k] for m in range(3) for k in range(2)})


class AmplitudeTests(unittest.TestCase):
    def test_scaling_with_alp_mass(self):
        for channel in (("K+", "K-", "pi0"), ("pi0", "pi+", "pi-")):
            values = {mass: convolution.amplitude(channel, 0.5 * mass**2, 0.2 * mass**2, ball_parameters(mass)).real for mass in (2.0, 8.0)}
            self.assertLess(abs(values[2.0] / values[8.0] / 16.0 - 1), 1e-10, channel)

    def test_identical_meson_exchange(self):
        parameters = ball_parameters()
        s12, s23 = 0.45, 0.2
        s13 = 1.0 - s12 - s23
        # eta pi0 pi0: exchange of mesons 2 and 3 maps (s12, s13, s23) -> (s13, s12, s23)
        first = convolution.amplitude(("eta", "pi0", "pi0"), s12, s23, parameters)
        second = convolution.amplitude(("eta", "pi0", "pi0"), s13, s23, parameters)
        self.assertGreater(abs(first), 0)
        self.assertLess(abs(first / second - 1), 1e-10)
        # eta' eta' eta' and pi0 pi0 pi0: exchange of mesons 1 and 3 maps s12 <-> s23
        for channel in (("eta'", "eta'", "eta'"), ("pi0", "pi0", "pi0")):
            first = convolution.amplitude(channel, s12, s23, parameters)
            second = convolution.amplitude(channel, s23, s12, parameters)
            self.assertLess(abs(first / second - 1), 1e-10, channel)

    def test_charge_conjugation_exchanges_charged_pion_momenta(self):
        # C maps pi+(p2) pi-(p3) to pi-(p2) pi+(p3); with a_n(pi-) = (-1)^n a_n(pi+) the amplitude is
        # symmetric under s12 <-> s13 also for a conjectured a_1(pi+) != 0
        parameters = ball_parameters(charged_pion_odd_moments={1: 0.3})
        s12, s23 = 0.45, 0.2
        first = convolution.amplitude(("pi0", "pi+", "pi-"), s12, s23, parameters)
        second = convolution.amplitude(("pi0", "pi+", "pi-"), 1.0 - s12 - s23, s23, parameters)
        self.assertLess(abs(first / second - 1), 1e-10)

    def test_charge_and_strangeness_zeros_are_exact(self):
        parameters = ball_parameters(charged_pion_odd_moments={1: 0.3}, neutral_kaon_odd_moments={1: 0.01})
        for channel in (("pi+", "pi0", "pi0"), ("K+", "pi-", "pi0")):
            self.assertEqual(convolution.amplitude(channel, 0.45, 0.2, parameters), 0, channel)

    def test_odd_moments_of_neutral_components_are_rejected(self):
        parameters = ball_parameters()
        parameters.gegenbauer["pi0"]["u"] = {1: 0.01, 2: 0.17}
        with self.assertRaises(ValueError):
            convolution.amplitude(("pi0", "pi+", "pi-"), 0.45, 0.2, parameters)

    def test_neutral_generators_from_alda_fit(self):
        # Alda:2026nrd displays lambda_pi0 = diag(1.01707, -0.98257, -0.01140), lambda_eta = diag(0.79999, 0.83749, -0.81156)
        generators = convolution.neutral_generators(ball_parameters())
        self.assertTrue(np.allclose(generators["pi0"], [1.01707, -0.98257, -0.01140], atol=1e-5))
        self.assertTrue(np.allclose(generators["eta"], [0.79999, 0.83749, -0.81156], atol=1e-5))
        self.assertTrue(np.allclose(generators["eta'"], [0.57061, 0.57721, 1.15812], atol=1e-5))

    def test_only_products_of_condensate_parameter_and_quark_masses_enter(self):
        inputs = dict(convolution.ISOSPIN_BREAKING_INPUT_SETS[FLAG_SET])
        rescaled = {**inputs, "condensate_parameter": 2 * inputs["condensate_parameter"]}
        for key in ("up_quark_mass", "down_quark_mass", "strange_quark_mass"):
            rescaled[key] = inputs[key] / 2
        first = convolution.amplitude(("pi0", "pi+", "pi-"), 0.45, 0.2, ball_parameters(isospin_breaking_inputs=inputs))
        second = convolution.amplitude(("pi0", "pi+", "pi-"), 0.45, 0.2, ball_parameters(isospin_breaking_inputs=rescaled))
        self.assertLess(abs(first / second - 1), 1e-10)

    def test_three_pion_nonzero_for_different_up_and_down_masses(self):
        # FLAG 2+1+1 masses, B_0 and m_0^2 of Alda:2026nrd, all passed explicitly; a_1(pi+) = 0
        parameters = ball_parameters(isospin_breaking_inputs=convolution.ISOSPIN_BREAKING_INPUT_SETS[FLAG_SET])
        reference = abs(convolution.amplitude(("K+", "K-", "pi0"), 0.45, 0.2, parameters))
        for channel in (("pi0", "pi+", "pi-"), ("pi0", "pi0", "pi0"), ("eta", "eta", "pi0")):
            ratio = abs(convolution.amplitude(channel, 0.45, 0.2, parameters)) / reference
            self.assertGreater(ratio, 1e-3, channel)
            self.assertLess(ratio, 0.5, channel)

    def test_triple_product_of_physical_generators_vanishes(self):
        triple = convolution.derive_triple_product_of_generators()
        self.assertEqual(triple["identity_difference"], 0)
        self.assertEqual(triple["result"], 0)
        generators = convolution.neutral_generators(ball_parameters(isospin_breaking_inputs=convolution.ISOSPIN_BREAKING_INPUT_SETS[FLAG_SET]))
        self.assertLess(abs(np.sum(generators["pi0"] * generators["eta"] * generators["eta'"])), 1e-14)

    def test_eta_etaprime_pi0_needs_flavour_dependent_shapes(self):
        # zero with one DA shape for all flavour components (triple product and orthogonality of lambda_P);
        # nonzero with different a_2 of the u ubar and d dbar components of pi0 (no source: conjecture)
        parameters = ball_parameters(isospin_breaking_inputs=convolution.ISOSPIN_BREAKING_INPUT_SETS[FLAG_SET])
        reference = abs(convolution.amplitude(("K+", "K-", "pi0"), 0.45, 0.2, parameters))
        self.assertLess(abs(convolution.amplitude(("eta", "eta'", "pi0"), 0.45, 0.2, parameters)) / reference, 1e-12)
        parameters.gegenbauer["pi0"]["u"] = {2: 0.20}
        self.assertGreater(abs(convolution.amplitude(("eta", "eta'", "pi0"), 0.45, 0.2, parameters)) / reference, 1e-4)

    def test_g_parity_channels_vanish_in_the_limit_of_equal_up_and_down_masses(self):
        inputs = dict(convolution.ISOSPIN_BREAKING_INPUT_SETS[FLAG_SET])
        average = 0.5 * (inputs["up_quark_mass"] + inputs["down_quark_mass"])
        values = {}
        for difference in (0.0, 1e-4, 0.5e-4):
            inputs["up_quark_mass"], inputs["down_quark_mass"] = average - difference / 2, average + difference / 2
            parameters = ball_parameters(isospin_breaking_inputs=dict(inputs))
            if difference == 0.0:
                generators = convolution.neutral_generators(parameters)
                self.assertTrue(np.allclose(generators["pi0"], [1.0, -1.0, 0.0], atol=1e-12))  # lambda_pi0 -> lambda_3
                self.assertAlmostEqual(generators["eta"][0], generators["eta"][1], places=12)
                reference = abs(convolution.amplitude(("K+", "K-", "pi0"), 0.45, 0.2, parameters))
                for channel in (("pi0", "pi+", "pi-"), ("pi0", "pi0", "pi0"), ("eta", "eta", "pi0"), ("eta", "eta'", "pi0")):
                    self.assertLess(abs(convolution.amplitude(channel, 0.45, 0.2, parameters)) / reference, 1e-12, channel)
                # an odd moment of pi+- alone lifts the zero of pi0 pi+ pi- (the limit also needs a_1(pi+) = 0)
                odd = ball_parameters(isospin_breaking_inputs=dict(inputs), charged_pion_odd_moments={1: 0.01})
                self.assertGreater(abs(convolution.amplitude(("pi0", "pi+", "pi-"), 0.45, 0.2, odd)) / reference, 1e-4)
            values[difference] = convolution.amplitude(("pi0", "pi+", "pi-"), 0.45, 0.2, parameters).real
        # first order in m_d - m_u
        self.assertLess(abs(values[1e-4] / values[0.5e-4] / 2 - 1), 1e-3)

    def test_kaon_isospin_relations_only_in_the_limit(self):
        inputs = dict(convolution.ISOSPIN_BREAKING_INPUT_SETS[FLAG_SET])
        def relations(inputs):
            parameters = ball_parameters(isospin_breaking_inputs=inputs)
            charged = convolution.amplitude(("K+", "K-", "pi0"), 0.45, 0.2, parameters)
            neutral = convolution.amplitude(("K0", "K0bar", "pi0"), 0.45, 0.2, parameters)
            mixed = convolution.amplitude(("K+", "K0bar", "pi-"), 0.45, 0.2, parameters)
            return abs(charged + neutral) / abs(charged), abs(charged - mixed / math.sqrt(2)) / abs(charged)
        first, _ = relations(inputs)
        self.assertGreater(first, 1e-4)  # broken through lambda_pi0 - lambda_3
        average = 0.5 * (inputs["up_quark_mass"] + inputs["down_quark_mass"])
        inputs["up_quark_mass"] = inputs["down_quark_mass"] = average
        first, second = relations(inputs)
        self.assertLess(first, 1e-12)
        self.assertLess(second, 1e-12)

    def test_kaon_and_antikaon_amplitudes_are_reflections(self):
        parameters = ball_parameters()
        (_, kaon), = convolution.meson_components("K+", parameters)
        (_, antikaon), = convolution.meson_components("K-", parameters)
        x = np.linspace(0.05, 0.95, 7)
        basis = convolution.gegenbauer_basis_functions()
        values = lambda vector, points: sum(vector[n] * basis[n](points) for n in range(3))  # noqa: E731
        self.assertTrue(np.allclose(values(kaon, x), values(antikaon, 1 - x)))
        self.assertAlmostEqual(antikaon[1], 0.05)  # K- has the s quark: a_1^K of Ball:2006wn
        self.assertAlmostEqual(kaon[1], -0.05)

    def test_simple_pole_in_every_pair_of_three_pion(self):
        parameters = ball_parameters(number_of_points=64)
        for pair in ((0, 1), (0, 2), (1, 2)):
            products = convolution.edge_products(("pi0", "pi+", "pi-"), parameters, pair, (1e-3, 1e-4))
            self.assertGreater(abs(products[1e-4][0]), 1e-3, pair)
            self.assertLess(abs(products[1e-4][0] / products[1e-3][0] - 1), 0.1, pair)

    def test_quadrature_error_estimate_is_small(self):
        value, error = convolution.amplitude_with_error(("K+", "K-", "pi0"), 0.45, 0.2, ball_parameters(number_of_points=48))
        # the s sbar admixture of pi0 enters the slower-converging transposition flows
        self.assertLess(error / abs(value), 1e-5)

    def test_leading_log_exponent(self):
        self.assertEqual(convolution.leading_log_evolution_exponent(2, 3), sp.Rational(50, 81))


if __name__ == "__main__":
    unittest.main()
