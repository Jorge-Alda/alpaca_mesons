"""Unit tests for the pQCD flavour projection of exclusive ALP decays without isospin symmetry.

The physical neutral generators lambda_{pi0}, lambda_eta, lambda_eta' are the eigenvectors of the LO mass matrix
of Alda:2026nrd; the amplitudes are exact in their entries.  First order in m_d - m_u is tested as a limit, with
lambda_{pi0} derived from the mass matrix.

Run: .venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_flavour_projection.py
"""
import contextlib
import io
import unittest

import numpy as np
import sympy as sp

from derive_alp_pqcd_flavour_projection import (
    B0,
    CHANNELS,
    EXACT_REASONS,
    GAN_GENERATORS,
    GLUON_COUPLING,
    LAMBDA_3,
    NEUTRAL_BASIS,
    QUARK_MASSES,
    SOURCE_MATRICES,
    SPLIT_MASSES,
    THREE_NEUTRAL_PION,
    THREE_PION,
    alp_mass,
    amplitude,
    central_value_inputs,
    chpt_gluon_sources_exact,
    chpt_single_trace_pairs,
    classify,
    derive,
    derive_da_symmetry,
    down_mass,
    exact_physical_generator,
    first_order_in_mass_difference,
    first_order_neutral_pion,
    flavour_flows,
    flavour_projection,
    gan_comparison,
    generator_entry,
    hard_coefficient,
    is_zero,
    isospin_limit,
    isospin_limit_generators,
    isospin_limit_moment_map,
    leading_order_neutral_mass_matrix,
    light_mass,
    lowest_moment_part,
    mass_matrix_on_diagonal_entries,
    mass_operator,
    meson,
    moment_symbol,
    number_of_flavours,
    numerical_physical_generators,
    parity_allows,
    reduce_with_normalization,
    secular_function,
    singlet_mass,
    strange_mass,
    up_down_difference,
    up_mass,
)

c_u, c_d, c_s = (sp.Symbol(f"c^AP_{f}", real=True) for f in "uds")
ODD_CHARGED_PION = moment_symbol("pi+", 1)
PION_UU, PION_DD, PION_SS = (generator_entry("pi0", f) for f in "uds")
PION_TRACE = PION_UU + PION_DD + PION_SS
DELTA = up_down_difference
EPSILON_PER_DELTA = sp.sqrt(3) / (4 * (strange_mass - light_mass))  # Gan:2020aco epsilon / (m_d - m_u)
GAN_SINGLET_MASS = {singlet_mass: sp.sqrt(3 * B0 * (strange_mass - light_mass))}  # m_0^2 at which Gan's generators agree


class DistributionAmplitudeSymmetryTests(unittest.TestCase):
    """Item (4): C forbids odd moments of the flavour-diagonal components of neutral C eigenstates."""

    @classmethod
    def setUpClass(cls):
        cls.results = derive_da_symmetry(verbose=False)

    def test_bilinear_charge_conjugation_signs(self):
        expected = {
            "1 (scalar)": 1,
            "i gamma5 (pseudoscalar)": 1,
            "gamma^mu (vector), mu=0..3": -1,
            "gamma^mu gamma5 (axial vector), mu=0..3": 1,
            "sigma^{01} (tensor)": -1,
        }
        self.assertEqual(self.results["bilinear_signs"], expected)

    def test_odd_moments_of_neutral_mesons_vanish(self):
        self.assertTrue(self.results["z_reflection_is_x_reflection"])
        for overall, solution in self.results["neutral"].values():
            self.assertEqual(overall, +1)
            self.assertEqual(solution, {sp.Symbol("a_1"): 0, sp.Symbol("a_3"): 0})

    def test_antiparticle_moments(self):
        solution = self.results["antiparticle"]
        for n in range(1, 5):
            self.assertEqual(solution[sp.Symbol(f"abar_{n}")], (-1) ** n * sp.Symbol(f"a_{n}"))

    def test_charge_conjugation_constraint_is_needed_for_rho0_pi0(self):
        # with independent odd moments for the u and d components of rho0 the C zero would be lost
        violated = amplitude("c_GA", ["rho0", "pi0"], impose_charge_conjugation=False)
        self.assertFalse(is_zero(violated))
        self.assertTrue(is_zero(amplitude("c_GA", ["rho0", "pi0"])))


class NeutralMassMatrixTests(unittest.TestCase):
    def test_mass_matrix_entries(self):
        matrix = leading_order_neutral_mass_matrix()
        self.assertEqual(sp.expand(matrix[0, 0] - B0 * (up_mass + down_mass)), 0)
        self.assertEqual(sp.expand(matrix[0, 1] - B0 * (up_mass - down_mass) / sp.sqrt(3)), 0)
        self.assertEqual(sp.expand(matrix[2, 2] - (2 * B0 * (up_mass + down_mass + strange_mass) / 3 + singlet_mass**2)), 0)
        # same as the formula of finite-alp-meson-mixing.md
        chi = 2 * B0 * QUARK_MASSES
        for i in range(3):
            for j in range(3):
                formula = ((NEUTRAL_BASIS[i] * NEUTRAL_BASIS[j] + NEUTRAL_BASIS[j] * NEUTRAL_BASIS[i]) * chi).trace() / 4 \
                    + singlet_mass**2 / 6 * NEUTRAL_BASIS[i].trace() * NEUTRAL_BASIS[j].trace()
                self.assertEqual(sp.simplify(matrix[i, j] - formula), 0)

    def test_entry_form_is_the_same_matrix(self):
        with contextlib.redirect_stdout(io.StringIO()):
            results = derive(verbose=False, with_table=False)
        self.assertTrue(results["entry_form_agrees"])
        self.assertEqual(results["exact_residual_over_secular"], sp.zeros(3, 3))
        self.assertEqual(results["exact_normalization"], 2)
        self.assertTrue(results["lambda3_is_eigenvector_in_isospin_limit"])

    def test_exact_eigenvector_at_a_numerical_root(self):
        # rational test point (not physical input): solve the secular equation numerically, check M(lambda) = m^2 lambda
        point = {B0: 1, up_mass: sp.Rational(3), down_mass: sp.Rational(5), strange_mass: sp.Rational(100), singlet_mass: 20}
        eigenvalue = sp.Symbol("m_P^2", positive=True)
        root = sp.nsolve(secular_function(eigenvalue).subs(point), eigenvalue, 7.5)
        generator = exact_physical_generator(eigenvalue).subs(point).subs(eigenvalue, root)
        residual = (mass_operator(generator).subs(point) - root * generator).applyfunc(lambda e: abs(sp.N(e)))
        self.assertLess(max(residual), 1e-12)

    def test_reproduces_the_generators_of_alda(self):
        # inputs: fit of Alda:2026nrd (memory/extracts/Alda:2026nrd/neutral-meson-generators.md), MeV^2
        result = numerical_physical_generators(6568.0, 11740.0, 235921.0, 671240.0)
        displayed = {"pi0": (1.01707, -0.98257, -0.01140), "eta": (0.79999, 0.83749, -0.81156), "eta'": (0.57061, 0.57721, 1.15812)}
        for name, entries in displayed.items():
            self.assertTrue(np.allclose(result[name][1], entries, atol=2e-5), msg=name)
        self.assertAlmostEqual(result["eta"][0], 494.10, places=1)  # LO eta mass quoted by the source

    def test_first_order_pion_generator(self):
        shift, mass_shift = first_order_neutral_pion()
        self.assertEqual(mass_shift, 0)
        expected = sp.diag(*(2 * [(singlet_mass**2 + 6 * B0 * (strange_mass - light_mass)) / (4 * singlet_mass**2 * (strange_mass - light_mass))]
                             + [-1 / (2 * (strange_mass - light_mass))]))
        self.assertEqual((shift - expected).applyfunc(sp.simplify), sp.zeros(3, 3))
        # residual of the eigenvalue equation is of second order in delta
        vector = sp.Matrix([LAMBDA_3[k, k] + DELTA * shift[k, k] for k in range(3)])
        matrix = mass_matrix_on_diagonal_entries().subs(SPLIT_MASSES)
        residual = matrix * vector - 2 * B0 * light_mass * vector
        for entry in residual:
            self.assertEqual(sp.simplify(sp.series(entry, DELTA, 0, 2).removeO()), 0)
        # heavy singlet: lambda_3 + epsilon lambda_8 with the epsilon of Gan:2020aco
        heavy = shift.applyfunc(lambda e: sp.limit(e, singlet_mass, sp.oo))
        lambda_8 = sp.diag(1, 1, -2) / sp.sqrt(3)
        self.assertEqual((heavy - EPSILON_PER_DELTA * lambda_8).applyfunc(sp.simplify), sp.zeros(3, 3))

    def test_gan_printed_generators(self):
        comparison = gan_comparison()
        self.assertEqual(sp.simplify(comparison["singlet_mass_squared_for_agreement"] - 3 * B0 * (strange_mass - light_mass)), 0)
        for name, checks in comparison["checks_at_that_value"].items():
            self.assertTrue(checks["isospin_limit_eigenvector"], name)
            self.assertTrue(checks["first_order_agrees"], name)
        self.assertEqual(sorted(GAN_GENERATORS), ["eta", "eta'", "pi0"])

    def test_isospin_limit_generators(self):
        self.assertEqual(sp.Matrix(meson("pi0", include_mixing=False).outgoing_matrix), LAMBDA_3)
        for name in ("eta", "eta'"):
            matrix = sp.Matrix(meson(name, include_mixing=False).outgoing_matrix)
            self.assertEqual(matrix[0, 0], matrix[1, 1])
            self.assertEqual(isospin_limit_generators(sp.Matrix(meson(name).outgoing_matrix)) - matrix, sp.zeros(3, 3))


class FlowAndExactZeroTests(unittest.TestCase):
    def test_number_of_flavour_flows(self):
        self.assertEqual(len(flavour_flows(2, True)), 4)
        self.assertEqual(len(flavour_flows(3, True)), 18)
        self.assertEqual(len(flavour_flows(3, False)), 6)

    def test_charge_zero_for_generic_neutral_source(self):
        generic = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"g_{i}{j}"))
        generic[0, 1] = generic[0, 2] = generic[1, 0] = generic[2, 0] = 0
        self.assertTrue(is_zero(amplitude("c_q^AP", ["pi+", "pi0", "pi0"], generic)))

    def test_strangeness_zero_for_diagonal_source(self):
        self.assertEqual(amplitude("c_q^AP", ["K+", "pi-", "pi0"], sp.diag(c_u, c_d, c_s)), 0)
        self.assertEqual(amplitude("c_GA", ["K+", "pi-", "pi0"]), 0)
        self.assertNotEqual(amplitude("c_q^AP", ["K+", "pi-", "pi0"]), 0)

    def test_charge_conjugation_zero_with_exact_mixing_and_flavour_dependent_moments(self):
        for names in (["rho0", "pi0"], ["rho0", "eta"]):
            for coupling in ("c_GA", "c_q^AP"):
                self.assertTrue(is_zero(amplitude(coupling, names)), msg=f"{names} {coupling}")


class TwoPionTests(unittest.TestCase):
    def test_parity(self):
        for coupling in ("c_GA", "c_q^AP"):
            self.assertFalse(parity_allows(coupling, ["pi+", "pi-"]))
        self.assertTrue(parity_allows("c_q^VS", ["pi+", "pi-"]))

    def test_c_vs_zero_for_any_up_down_masses_and_its_limit(self):
        for names in (["pi+", "pi-"], ["pi0", "pi0"]):
            full = amplitude("c_q^VS", names)
            self.assertEqual(full, 0)
            self.assertEqual(isospin_limit(full), 0)

    def test_c_vs_k_pi_word_agrees_with_chpt(self):
        projection = flavour_projection("c_q^VS", ["K0", "pi0"], include_mixing=False)
        value = projection[("(1,2,0)", (0, 0))]  # word tr(X K0 pi0)
        omega_k, omega_pi = (sp.Matrix(meson(n, False).outgoing_matrix) for n in ("K0", "pi0"))
        chpt_word = (SOURCE_MATRICES["c_q^VS"] * (omega_k * omega_pi + omega_pi * omega_k)).trace()
        self.assertEqual(sp.expand(value - chpt_word), 0)
        self.assertEqual(sp.expand(value + sp.sqrt(2) * sp.Symbol("c^VS_ds") * (down_mass - strange_mass)), 0)


class ThreePionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.full = amplitude("c_GA", THREE_PION)
        cls.neutral_full = amplitude("c_GA", THREE_NEUTRAL_PION)

    def test_c_ga_nonzero_with_mixing_and_zero_in_isospin_limit(self):
        for full in (self.full, self.neutral_full):
            self.assertFalse(is_zero(full))
            self.assertFalse(is_zero(central_value_inputs(full)))  # lambda_pi0 and sourced DA shapes give a nonzero value
            self.assertEqual(isospin_limit(full), 0)

    def test_exact_central_value_charged(self):
        lowest = lowest_moment_part(central_value_inputs(self.full))
        self.assertEqual(set(lowest), {hard_coefficient("(2,3,1)", (0, 0, 0)), hard_coefficient("(1,3,2)", (0, 0, 0))})
        self.assertEqual(sp.expand(lowest[hard_coefficient("(2,3,1)", (0, 0, 0))] - 2 * (PION_UU + PION_DD)), 0)
        self.assertEqual(sp.expand(lowest[hard_coefficient("(1,3,2)", (0, 0, 0))] - 2 * PION_TRACE), 0)

    def test_exact_central_value_neutral(self):
        lowest = lowest_moment_part(central_value_inputs(self.neutral_full))
        cubes = PION_UU**3 + PION_DD**3 + PION_SS**3
        squares = PION_UU**2 + PION_DD**2 + PION_SS**2
        expected = {"(2,3,1)": 2 * cubes, "(1,3,2)": PION_TRACE * squares, "(2,1,3)": PION_TRACE * squares,
                    "(3,2,1)": PION_TRACE * squares, "(1,2,3)": PION_TRACE**3}
        self.assertEqual(set(lowest), {hard_coefficient(k, (0, 0, 0)) for k in expected})
        for key, value in expected.items():
            self.assertEqual(sp.expand(lowest[hard_coefficient(key, (0, 0, 0))] - value), 0, key)
        # tr(lambda_pi0^2) = 2
        self.assertEqual(reduce_with_normalization(PION_TRACE * squares - 2 * PION_TRACE), 0)

    def test_first_order_limit(self):
        shift, _ = first_order_neutral_pion()
        light_shift, strange_shift = shift[0, 0], shift[2, 2]
        charged = lowest_moment_part(first_order_in_mass_difference(central_value_inputs(self.full)))
        neutral = lowest_moment_part(first_order_in_mass_difference(central_value_inputs(self.neutral_full)))
        double = 2 * DELTA * (2 * light_shift + strange_shift)
        expectations = [(charged, "(2,3,1)", 4 * DELTA * light_shift), (charged, "(1,3,2)", double),
                        (neutral, "(2,3,1)", 12 * DELTA * light_shift), (neutral, "(1,3,2)", double),
                        (neutral, "(2,1,3)", double), (neutral, "(3,2,1)", double), (neutral, "(1,2,3)", 0)]
        for part, key, value in expectations:
            self.assertEqual(sp.simplify(part.get(hard_coefficient(key, (0, 0, 0)), 0) - value), 0, key)
        # at m_0^2 = 3 B_0 (m_s - m_hat), where Gan's printed generators are the first-order eigenvectors:
        # 4 sqrt3, 8 sqrt3/3, 12 sqrt3 times epsilon (the coefficients of the previous version)
        previous = [(charged, "(2,3,1)", 4 * sp.sqrt(3)), (charged, "(1,3,2)", 8 * sp.sqrt(3) / 3),
                    (neutral, "(2,3,1)", 12 * sp.sqrt(3)), (neutral, "(1,3,2)", 8 * sp.sqrt(3) / 3)]
        for part, key, value in previous:
            self.assertEqual(sp.simplify(part[hard_coefficient(key, (0, 0, 0))].subs(GAN_SINGLET_MASS) - value * EPSILON_PER_DELTA * DELTA), 0)

    def test_charged_pion_odd_moments_add_and_vanish_in_limit(self):
        odd_part = sp.expand(self.full).coeff(ODD_CHARGED_PION)
        self.assertFalse(is_zero(odd_part))
        self.assertEqual(sp.expand(odd_part.coeff(hard_coefficient("(2,3,1)", (0, 1, 0))) - 2 * (PION_DD - PION_UU)), 0)
        self.assertEqual(sp.expand(odd_part.coeff(hard_coefficient("(2,3,1)", (0, 0, 1))) + 2 * (PION_DD - PION_UU)), 0)
        # double-trace flows equal their reverse and cannot carry an odd total moment order
        self.assertEqual(sp.expand(odd_part.coeff(hard_coefficient("(1,3,2)", (0, 1, 0)))), 0)
        self.assertEqual(isospin_limit(odd_part * ODD_CHARGED_PION), 0)

    def test_three_neutral_pions_have_no_odd_moment_terms(self):
        for flavour in "uds":
            self.assertNotIn(moment_symbol("pi0", 1, flavour), self.neutral_full.free_symbols)

    def test_c_ap_isoscalar_coupling_needs_isospin_breaking(self):
        total = amplitude("c_q^AP", THREE_PION)
        self.assertFalse(is_zero(isospin_limit(total)))  # isovector coupling c_u != c_d conserves isospin
        isoscalar = central_value_inputs(total.subs(c_d, c_u))
        self.assertFalse(is_zero(isospin_limit_generators(isoscalar)))  # m_d - m_u in the source matrix
        self.assertFalse(is_zero(isoscalar.subs(down_mass, up_mass)))  # admixtures in lambda_pi0 alone
        self.assertEqual(isospin_limit(isoscalar), 0)

    def test_c_vs_three_pions_zero(self):
        self.assertFalse(parity_allows("c_q^VS", THREE_PION))
        self.assertEqual(amplitude("c_q^VS", THREE_PION), 0)


class KaonKaonPionTests(unittest.TestCase):
    def setUp(self):
        self.charged = central_value_inputs(amplitude("c_GA", ["K+", "K-", "pi0"]))
        self.neutral = central_value_inputs(amplitude("c_GA", ["K0", "K0bar", "pi0"]))
        self.mixed = central_value_inputs(amplitude("c_GA", ["K+", "K0bar", "pi-"]))

    def test_allowed(self):
        for value in (self.charged, self.neutral, self.mixed):
            self.assertFalse(is_zero(isospin_limit(value)))

    def test_isospin_zero_relations_hold_only_in_limit(self):
        # hard coefficients are named by the flow permutation, so they are shared by the three channels
        self.assertEqual(isospin_limit(self.charged + self.neutral), 0)
        self.assertEqual(isospin_limit(self.mixed - sp.sqrt(2) * self.charged), 0)
        broken = sp.expand(self.charged + self.neutral)
        self.assertFalse(is_zero(broken))  # broken by the admixtures in lambda_pi0
        self.assertEqual(isospin_limit_generators(broken), 0)
        # and by different odd moments of K+ and K0 (conjecture)
        general = sp.expand(amplitude("c_GA", ["K+", "K-", "pi0"]) + amplitude("c_GA", ["K0", "K0bar", "pi0"]))
        split = isospin_limit_generators(general).xreplace({moment_symbol("K0", 1): moment_symbol("K+", 1) + sp.Symbol("delta_1")})
        split = sp.expand(split.xreplace({k: v for k, v in isospin_limit_moment_map().items() if k != moment_symbol("K0", 1)}))
        self.assertFalse(is_zero(split.coeff(sp.Symbol("delta_1"))))

    def test_c_vs_forbidden(self):
        self.assertFalse(parity_allows("c_q^VS", ["K+", "K-", "pi0"]))
        self.assertEqual(amplitude("c_q^VS", ["K+", "K-", "pi0"]), 0)


class GParityViolatingTests(unittest.TestCase):
    def test_eta_eta_pi0_from_mixing(self):
        full = amplitude("c_GA", ["eta", "eta", "pi0"])
        self.assertFalse(is_zero(central_value_inputs(full)))
        self.assertEqual(isospin_limit_generators(central_value_inputs(full)), 0)
        self.assertEqual(isospin_limit(full), 0)

    def test_rho_pi_from_odd_moments_only(self):
        full = amplitude("c_GA", ["rho+", "pi-"])
        self.assertFalse(is_zero(full))
        self.assertEqual(central_value_inputs(full), 0)  # no sourced input breaks G here
        self.assertEqual(isospin_limit(full), 0)


class ChannelTableTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = {(channel, coupling): classify(channel, coupling) for channel in CHANNELS for coupling in SOURCE_MATRICES}

    def test_exact_zero_iff_charge_strangeness_or_c(self):
        for key, entry in self.table.items():
            self.assertEqual(entry["zero"], bool(entry["exact_reasons"]), msg=f"{key}: {entry['exact_reasons']}")

    def test_isospin_limit_zero_iff_exact_or_isospin_g_parity(self):
        for key, entry in self.table.items():
            reasons = set(entry["isospin_limit_reasons"]) & (EXACT_REASONS | {"G (isospin)"})
            self.assertEqual(entry["zero_in_isospin_limit"], bool(reasons), msg=f"{key}: {entry['isospin_limit_reasons']}")

    def test_g_parity_zeros_are_lifted(self):
        lifted = {key for key, entry in self.table.items() if entry["zero_in_isospin_limit"] and not entry["zero"]}
        expected = {
            ("a -> pi0 pi+ pi-", "c_GA"), ("a -> pi0 pi0 pi0", "c_GA"), ("a -> eta eta pi0", "c_GA"),
            ("a -> eta eta' pi0", "c_GA"), ("a -> rho+ pi-", "c_GA"),
        }
        self.assertEqual(lifted, expected)


class ParityAgainstHelicityCountingTests(unittest.TestCase):
    def test_parity_rule_matches_helicity_table(self):
        from derive_alp_pqcd_helicity_counting import derive as derive_helicity

        with contextlib.redirect_stdout(io.StringIO()):
            table = derive_helicity()["table"]
        rows = {row["channel"]: row["couplings"] for row in table}
        for number, name in ((2, "a -> P P"), (3, "a -> P P P"), (4, "a -> P P P P")):
            for coupling in SOURCE_MATRICES:
                expected = not rows[name][coupling]["status"].startswith("forbidden")
                self.assertEqual(parity_allows(coupling, ["pi0"] * number), expected, msg=f"{name} {coupling}")
        for coupling in SOURCE_MATRICES:
            expected = not rows["a -> V_L P"][coupling]["status"].startswith("forbidden")
            self.assertEqual(classify("a -> rho+ pi-", coupling)["parity_allowed"], expected)


class ComparisonWithChiralPerturbationTheoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with contextlib.redirect_stdout(io.StringIO()):
            cls.results = derive(verbose=False, with_table=False)

    def test_mixing_matrix_is_combination_of_pqcd_sources(self):
        self.assertTrue(self.results["mixing_matrix_identity"])

    def test_chpt_tensors_are_c_even_single_trace_words(self):
        p1, p2, p3 = sp.symbols("pp_1 pp_2 pp_3")
        p_dot = {1: p1, 2: p2, 3: p3}
        for middle, entry in self.results["chpt_pairs"].items():
            self.assertTrue(entry["C_even"])
            self.assertEqual(sp.expand(entry["kinetic"] - (p1 + p2 + p3 - 3 * p_dot[middle])), 0)
            self.assertEqual(entry["mass"], 1)

    def test_large_alp_mass_sources(self):
        f_ap = SOURCE_MATRICES["c_q^AP"]
        expected_axial = -B0 * f_ap - singlet_mass**2 / number_of_flavours * GLUON_COUPLING * sp.eye(3)
        self.assertEqual((self.results["leading_axial_source"] - expected_axial).applyfunc(sp.expand), sp.zeros(3, 3))
        self.assertEqual((self.results["mass_source_order0"] + f_ap).applyfunc(sp.expand), sp.zeros(3, 3))
        gluon_part = self.results["mass_source_order1"].applyfunc(lambda e: sp.expand(e).coeff(GLUON_COUPLING))
        self.assertEqual((gluon_part + 2 * singlet_mass**2 / number_of_flavours * QUARK_MASSES).applyfunc(sp.expand), sp.zeros(3, 3))

    def test_chpt_three_pion_direct_and_mixing_terms(self):
        chpt = self.results["chpt_three_pion"]
        self.assertNotEqual(chpt["direct"]["mass"], 0)
        self.assertNotEqual(chpt["direct"]["kinetic"], 0)
        self.assertEqual(chpt["mixing only"]["kinetic"], 0)
        self.assertNotEqual(chpt["mixing only"]["mass"], 0)
        # without m_d - m_u neither term exists
        kinetic, mass = chpt_gluon_sources_exact()
        for source in (kinetic, mass):
            pairs = chpt_single_trace_pairs(source, THREE_PION, include_mixing=False)
            self.assertTrue(all(sp.simplify(v.subs(down_mass, up_mass)) == 0 for v in pairs.values()))

    def test_chpt_mixing_term_leading_power(self):
        chpt = self.results["chpt_three_pion"]
        mass_constant = sp.Symbol("M")
        leading = sp.simplify(sp.limit(chpt["mixing only"]["mass"] * alp_mass**2, alp_mass, sp.oo))
        expected = -2 * mass_constant * GLUON_COUPLING * light_mass * (singlet_mass**2 + 6 * B0 * (strange_mass - light_mass)) / (strange_mass - light_mass)
        self.assertEqual(sp.simplify(leading - expected), 0)
        # at m_0^2 = 3 B_0 (m_s - m_hat): the expression of the previous version, -6 M c_GA m_0^2 m_hat / (m_s - m_hat)
        previous = -6 * mass_constant * GLUON_COUPLING * singlet_mass**2 * light_mass / (strange_mass - light_mass)
        self.assertEqual(sp.simplify((leading - previous).subs(GAN_SINGLET_MASS)), 0)

    def test_pqcd_has_no_direct_term(self):
        # pQCD leading power: identity source, so with pi0 = lambda_3 and isospin-symmetric DAs the amplitude is zero
        full = amplitude("c_GA", THREE_PION)
        self.assertEqual(isospin_limit_generators(central_value_inputs(full)), 0)


if __name__ == "__main__":
    unittest.main()
