import unittest
import sympy as sp
from derive_alp_pqcd_helicity_counting import open_line_ward_residual
from derive_alp_pqcd_photon_gluon_probe import (colour_factors, charged_pion_flavour_factors,
                                               feynman_prefactors, pion_current_probe, probe,
                                               pion_current_calibration, two_gauge_vertex_coefficient,
                                               gluon_ward_test, conversion_tensor_at_probe,
                                               conversion_tensor_orientation_check,
                                               invariant_transform_checks, gluon_convolution,
                                               hard_point_assembly, photon_line_ward_test,
                                               general_endpoint_polynomials,
                                               conversion_current_orientation_check,
                                               gluon_vertex_orientation_check,
                                               general_hard_point_coefficients,
                                               pion_current_da_ratio, massless_current_telescope,
                                               slash, GAMMA_5, leading_diagram_inventory,
                                               one_dimensional_gluon_convolution,
                                               common_anomalous_vertex_audit,
                                               quark_source_diagram_inventory,
                                               assembled_source_shift_check, METRIC, square,
                                               lowest_order_gluon_vertex_counts, GAMMA,
                                               emission, fermion_wick_pairing_signs,
                                               projector_axial_current_checks,
                                               outgoing_bilocal_conjugation_checks,
                                               gluon_skeleton_loop_number,
                                               conversion_photon_vertex_counts,
                                               gluon_line_momenta)


class PhotonGluonProbeTests(unittest.TestCase):
    def test_leading_diagram_inventory(self):
        counts = lowest_order_gluon_vertex_counts()
        self.assertEqual(counts, ((2, 1, 1, 0, 0),))
        self.assertEqual([gluon_skeleton_loop_number(entry) for entry in counts], [0])
        inventory = leading_diagram_inventory()
        self.assertEqual(len(inventory), 4)
        self.assertEqual({(line, order) for _, line, order in inventory},
                         {(line, order) for line in range(2) for order in ('before', 'after')})
        quark_sources = quark_source_diagram_inventory()
        self.assertEqual(len(quark_sources), 20)
        self.assertEqual(len(set(quark_sources)), 20)

    def test_conversion_photon_orders(self):
        # The ALP contact itself contains the common two powers of e.
        self.assertEqual(conversion_photon_vertex_counts(), ((0, 3), (1, 1)))

    def test_crossed_line_momentum_routing(self):
        first = sp.Matrix(sp.symbols('P1_0:4', real=True))
        second = sp.Matrix(sp.symbols('P2_0:4', real=True))
        photon = sp.Matrix(sp.symbols('k_0:4', real=True))
        first_fraction, second_fraction = sp.symbols('x y', real=True)
        for emitter in (0, 1):
            first_gluon, second_gluon = gluon_line_momenta(
                first, second, photon, first_fraction, second_fraction, emitter)
            self.assertEqual(sp.simplify(first_gluon + second_gluon
                                         - first - second - photon), sp.zeros(4, 1))
            self.assertEqual(sp.simplify(first_gluon - first_fraction*first
                                         - (1-second_fraction)*second
                                         - (photon if emitter == 0 else sp.zeros(4, 1))),
                             sp.zeros(4, 1))

    def test_two_gauge_vertex(self):
        self.assertEqual(two_gauge_vertex_coefficient(), 0)
        self.assertTrue(gluon_vertex_orientation_check())
        self.assertEqual(common_anomalous_vertex_audit(), (0, 0))

    def test_gluon_transversality(self):
        self.assertEqual(gluon_ward_test(), ([0]*4, [0]*4))

    def test_anomaly_invariants(self):
        self.assertEqual(invariant_transform_checks(), (0, 0))
        self.assertEqual(assembled_source_shift_check(), 0)

    def test_conversion_tensor(self):
        self.assertEqual(conversion_tensor_at_probe(), -4)
        self.assertEqual(conversion_tensor_orientation_check(), 0)

    def test_conversion_tensor_orientation_at_general_hard_kinematics(self):
        first, second, photon, angle = sp.symbols('E1 E2 Eg t', positive=True)
        pion_plus = sp.Matrix([first, 0, 0, first])
        pion_minus = sp.Matrix([second, 0, 0, -second])
        photon_momentum = photon*sp.Matrix([1, 2*angle/(1+angle**2), 0,
                                           (1-angle**2)/(1+angle**2)])
        polarization = sp.Matrix([0, 0, 1, 0])
        contraction = -sp.det(sp.Matrix.hstack(photon_momentum, polarization,
                                                pion_plus+pion_minus,
                                                pion_plus-pion_minus))
        expected = -4*first*second*photon*2*angle/(1+angle**2)
        self.assertEqual(sp.factor(contraction-expected), 0)

    def test_conversion_matches_direct_calibrated_current(self):
        polarization, residual = conversion_current_orientation_check()
        self.assertEqual(polarization, sp.Matrix([0, 0, 0, 2]))
        self.assertEqual(residual, 0)

    def test_conversion_direct_current_at_general_kinematics(self):
        x, y, first, second, photon, angle = sp.symbols('x y E1 E2 Eg t', positive=True)
        pion_plus = sp.Matrix([first, 0, 0, first])
        pion_minus = sp.Matrix([second, 0, 0, -second])
        k = photon*sp.Matrix([1, 2*angle/(1+angle**2), 0,
                              (1-angle**2)/(1+angle**2)])
        polarization = sp.Matrix([0, 0, 1, 0])
        current = sp.Matrix(sp.symbols('J0:4', real=True))
        tensor = -sp.det(sp.Matrix.hstack(k, polarization, pion_plus+pion_minus, current))
        current_polarization = sp.Matrix([METRIC[i]*sp.diff(tensor, current[i])
                                          for i in range(4)])
        difference = pion_plus-pion_minus
        direct = pion_current_probe(current_polarization, x, y, first, second)
        reference = pion_current_probe(difference, x, y, first, second)
        factor = sp.factor(tensor.subs(dict(zip(current, difference)))/square(difference))
        self.assertEqual([sp.factor(d-factor*r) for d, r in zip(direct, reference)], [0, 0])

    def test_prefactor_relative_sign(self):
        gluon, photon, current = feynman_prefactors()
        e, g_s, coefficient_gluon, coefficient_photon, f_1, f_2 = sp.symbols(
            'e g_s kappa_G kappa_gamma f_1 f_2', real=True)
        self.assertEqual(gluon, -e*f_1*f_2*g_s**2*coefficient_gluon/4)
        self.assertEqual(photon, -4*e*coefficient_photon)
        self.assertEqual(current, -e*f_1*f_2*g_s**2/16)
        # Both diagrams contain two gauge propagators, one fermion
        # propagator, two quark-gluon vertices, one photon vertex and the
        # same crossed external-state pairing. Only the local contact's
        # tensor ordering contributes the relative sign in these factors.
        self.assertEqual(sp.simplify(gluon/coefficient_gluon
                                     + (-4*coefficient_photon*current)
                                     /coefficient_photon), 0)

    def test_common_fermion_wick_permutation(self):
        self.assertEqual(fermion_wick_pairing_signs(), (1, -1))

    def test_crossed_bilinear_index_contraction(self):
        # The four matrices stand for the two ordered bilocal projectors
        # and the two open-line matrices; no gamma-matrix basis is assumed.
        entries = sp.symbols('p0:4 v0:4 q0:4 w0:4')
        first_projector, first_line, second_projector, second_line = [
            sp.Matrix(2, 2, entries[start:start+4]) for start in range(0, 16, 4)]
        indexed = sum(first_projector[a, b]*first_line[b, c]
                      * second_projector[c, d]*second_line[d, a]
                      for a in range(2) for b in range(2)
                      for c in range(2) for d in range(2))
        ordered_trace = sp.trace(first_projector*first_line*second_projector*second_line)
        self.assertEqual(sp.expand(indexed-ordered_trace), 0)
        wrong_order = sp.trace(first_projector*second_line*second_projector*first_line)
        self.assertNotEqual(sp.expand(indexed-wrong_order), 0)

    def test_projector_axial_current_normalization(self):
        self.assertEqual(projector_axial_current_checks(), ([0]*4, [0]*4, sp.zeros(4)))

    def test_outgoing_bilocal_conjugation(self):
        self.assertEqual(outgoing_bilocal_conjugation_checks(), (sp.zeros(4), 0, 0))

    def test_color_contractions(self):
        self.assertEqual(colour_factors(), (0, sp.Rational(4, 9)))

    def test_charged_pion_flavour_factors(self):
        self.assertEqual(charged_pion_flavour_factors(), (sp.Rational(4, 3), sp.Rational(-2, 3)))

    def test_photon_ward_identity_on_each_line(self):
        self.assertEqual(probe(sp.Matrix([1, 1, 0, 0])), [0, 0])

    def test_photon_ward_at_second_kinematic_point(self):
        self.assertEqual(probe(sp.Matrix([3, sp.Rational(12, 5), 0, sp.Rational(9, 5)]),
                               sp.Rational(1, 3), sp.Rational(2, 7), 2, 4, 3,
                               sp.Rational(1, 2)), [0, 0])

    def test_transverse_value_is_nonzero(self):
        self.assertEqual(probe(sp.Matrix([0, 0, 1, 0])),
                         [sp.Rational(-203, 40), sp.Rational(1015, 216)])

    def test_gluon_contact_from_field_strengths(self):
        # Rebuild the differentiated local density using antisymmetric field
        # strengths, independently of the epsilon ordering used by probe().
        first = sp.Matrix([1, 0, 0, 1])
        second = sp.Matrix([1, 0, 0, -1])
        photon = sp.Matrix([1, 1, 0, 0])
        polarization = sp.Matrix([0, 0, 1, 0])
        quark_first, antiquark_first = first*sp.Rational(2, 5), first*sp.Rational(3, 5)
        quark_second, antiquark_second = second*sp.Rational(3, 7), second*sp.Rational(4, 7)
        line_momenta = [quark_first+antiquark_second, quark_second+antiquark_first]
        values = []
        for emitter in (0, 1):
            momenta = [line_momenta[i]+(photon if emitter == i else sp.zeros(4, 1))
                       for i in range(2)]
            total = 0
            for mu in range(4):
                for nu in range(4):
                    strengths = []
                    for momentum, index in zip(momenta, (mu, nu)):
                        lower = [METRIC[i]*momentum[i] for i in range(4)]
                        strengths.append(sp.Matrix(4, 4, lambda a, b: -sp.I*(
                            lower[a]*sp.KroneckerDelta(b, index)
                            - lower[b]*sp.KroneckerDelta(a, index))))
                    vertex = sum(sp.LeviCivita(a, b, c, d)*strengths[0][a, b]
                                 * strengths[1][c, d] for a in range(4) for b in range(4)
                                 for c in range(4) for d in range(4))
                    first_vertex = (emission(quark_first, antiquark_second, photon, polarization, mu)
                                    if emitter == 0 else METRIC[mu]*GAMMA[mu])
                    second_vertex = (emission(quark_second, antiquark_first, photon, polarization, nu)
                                     if emitter == 1 else METRIC[nu]*GAMMA[nu])
                    total += vertex*sp.trace(slash(first)*GAMMA_5*first_vertex
                                             *slash(second)*GAMMA_5*second_vertex)
            values.append(sp.simplify(total/(square(momenta[0])*square(momenta[1]))))
        self.assertEqual(values, [4*value for value in probe(polarization)])

    def test_in_plane_transverse_polarization(self):
        self.assertEqual(probe(sp.Matrix([0, 0, 0, 1])), [0, 0])

    def test_in_plane_polarization_general_hard_kinematics(self):
        x, y, first, second, photon, angle = sp.symbols(
            'x y E1 E2 Eg t', positive=True)
        polarization = sp.Matrix([0, (1-angle**2)/(1+angle**2), 0,
                                  -2*angle/(1+angle**2)])
        values = probe(polarization, x, y, first, second, photon, angle,
                       simplify_result=False)
        self.assertEqual([sp.simplify(sp.factor(value)) for value in values], [0, 0])

    def test_general_expression_matches_rational_point(self):
        x, y, first_energy, second_energy, photon_energy, angle = sp.symbols('x y E1 E2 Eg t', positive=True)
        values = probe(sp.Matrix([0, 0, 1, 0]), x, y, first_energy, second_energy,
                       photon_energy, angle, simplify_result=False)
        substitutions = {x: sp.Rational(2, 5), y: sp.Rational(3, 7), first_energy: 1,
                         second_energy: 1, photon_energy: 1, angle: 1}
        self.assertEqual([sp.simplify(value.subs(substitutions)) for value in values],
                         [sp.Rational(-203, 40), sp.Rational(1015, 216)])

    def test_ward_symbolic_fractions(self):
        x, y = sp.symbols('x y', positive=True)
        photon = sp.Matrix([1, 1, 0, 0])
        values = probe(photon, x, y, simplify_result=False)
        self.assertEqual([sp.cancel(value) for value in values], [0, 0])

    def test_ward_symbolic_angle(self):
        angle = sp.symbols('t', positive=True)
        photon = sp.Matrix([1, 2*angle/(1+angle**2), 0, (1-angle**2)/(1+angle**2)])
        values = probe(photon, angle_parameter=angle, simplify_result=False)
        self.assertEqual([sp.cancel(value) for value in values], [0, 0])

    def test_open_line_ward_symbolic_energies_and_angle(self):
        self.assertEqual(photon_line_ward_test(), [sp.zeros(4)]*4)

    def test_fixed_angle_scaling(self):
        scale = sp.symbols('scale', positive=True)
        values = probe(sp.Matrix([0, 0, 1, 0]), first_energy=scale,
                       second_energy=scale, photon_energy=scale)
        self.assertEqual(values, [sp.Rational(-203, 40)/scale,
                                  sp.Rational(1015, 216)/scale])

    def test_pion_current_ward(self):
        self.assertEqual(pion_current_probe(sp.Matrix([-2, 0, 0, 0])), [0, 0])

    def test_pion_current_normalization(self):
        integrated, _, difference = pion_current_calibration()
        self.assertEqual(integrated, [-96, -48])
        self.assertEqual(difference, 0)

    def test_pion_current_normalization_at_general_pair_energies(self):
        x, y, first, second = sp.symbols('x y E1 E2', positive=True)
        difference = sp.Matrix([first-second, 0, 0, first+second])
        incoming_photon = sp.Matrix([-first-second, 0, 0, second-first])
        general = pion_current_probe(difference, x, y, first, second)
        reference = pion_current_probe(sp.Matrix([0, 0, 0, 2]), x, y)
        self.assertEqual([sp.factor(a-b) for a, b in zip(general, reference)], [0, 0])
        self.assertEqual(pion_current_probe(incoming_photon, x, y, first, second), [0, 0])

    def test_massless_quark_current_ward_with_photon_and_gluon(self):
        quark = [sp.Rational(2, 5), 0, 0, sp.Rational(2, 5)]
        antiquark = [sp.Rational(4, 7), 0, 0, -sp.Rational(4, 7)]
        gauge_bosons = [([1, 1, 0, 0], [0, 0, 1, 0]),
                       ([2, 0, 1, 0], [0, 1, 0, 0])]
        for current in ('axial', 'vector'):
            self.assertEqual(open_line_ward_residual(current, quark, antiquark, 0, 0,
                                                    gauge_bosons), sp.zeros(4))

    def test_current_telescope_for_general_vector_insertions(self):
        momentum = sp.Matrix(sp.symbols('p_0:4', real=True))
        self.assertEqual(slash(momentum)*GAMMA_5 + GAMMA_5*slash(momentum), sp.zeros(4))
        for count in range(1, 5):
            for axial in (False, True):
                self.assertEqual(massless_current_telescope(count, axial), 0)

    def test_convolution_stability(self):
        coarse = gluon_convolution(1e-6)
        fine = gluon_convolution(1e-9)
        for first, second in zip(coarse, fine):
            self.assertAlmostEqual(first[1], second[1], places=6)
            self.assertLess(second[2], 1e-6)
        independent, error = one_dimensional_gluon_convolution()
        self.assertAlmostEqual(independent, fine[0][1], places=8)
        self.assertLess(error, 1e-7)

    def test_asymptotic_convolution_corner_structure(self):
        x, y = sp.symbols('x_1 x_2', positive=True)
        u, v = sp.symbols('u v', nonnegative=True)
        integrands = [entry[0] for entry in gluon_convolution(1e-6)]
        numerator = 3*u**2 - 4*u*v - u + 3*v**2 - v
        denominator = u + v + 2*u*v
        self.assertEqual(sp.cancel(integrands[0].subs({x: u, y: 1-v})
                                   - 24*numerator/denominator), 0)
        self.assertEqual(sp.cancel(integrands[1].subs({x: 1-u, y: v})
                                   - 12*numerator/denominator), 0)

    def test_general_hard_kinematics_endpoint_structure(self):
        (first, second, photon, angle, u, v), polynomials = general_endpoint_polynomials()
        expected = -first*second*angle*(first*second*(1+angle**2)*u*v
                                         + first*photon*angle**2*u + second*photon*v)
        for numerator, denominator in polynomials:
            self.assertEqual(sp.factor(denominator-expected), 0)
            self.assertEqual(numerator.subs({u: 0, v: 0}), 0)

    def test_hard_point_assembly_coupling_dependence(self):
        gluon, photon = hard_point_assembly(1e-6)
        e, alpha_s, alpha_em, f_pi, f_a, c_GA, c_gammaA = sp.symbols(
            'e alpha_s alpha_em f_pi f_a c_GA c_gammaA', real=True)
        energy = sp.symbols('E', positive=True)
        self.assertEqual(sp.diff(gluon, c_gammaA), 0)
        self.assertEqual(sp.diff(photon, c_GA), 0)
        self.assertEqual(sp.simplify(photon + 4*e*alpha_em*alpha_s*f_pi**2*c_gammaA/(f_a*energy)), 0)
        self.assertAlmostEqual(float(sp.simplify(gluon*f_a*energy/(e*alpha_s**2*f_pi**2*c_GA))),
                               0.138796524657, places=6)

    def test_general_hard_coefficients_and_scaling(self):
        first = general_hard_point_coefficients(1, 1, 1, 1, 1e-6)
        scaled = general_hard_point_coefficients(2, 2, 2, 1, 1e-6)
        self.assertAlmostEqual(first[0], 0.138796524657, places=6)
        self.assertAlmostEqual(first[1], -4, places=12)
        self.assertAlmostEqual(scaled[0], first[0]/2, places=6)
        self.assertAlmostEqual(scaled[1], first[1]/2, places=12)
        second_point = general_hard_point_coefficients(2, 3, 4, 0.5, 1e-6)
        second_scaled = general_hard_point_coefficients(4, 6, 8, 0.5, 1e-6)
        self.assertAlmostEqual(second_scaled[0], second_point[0]/2, places=6)
        self.assertAlmostEqual(second_scaled[1], second_point[1]/2, places=12)
        for _, error in first[2] + scaled[2]:
            self.assertLess(error, 1e-5)

    def test_gegenbauer_dependence_of_both_contributions(self):
        a1, a2, b1, b2 = sp.symbols('a1_1 a2_1 a1_2 a2_2', real=True)
        ratio = pion_current_da_ratio()
        self.assertEqual(ratio.subs({a1: 0, a2: 0, b1: 0, b2: 0}), 1)
        self.assertEqual(sp.factor(ratio.subs({a1: 0, b1: 0, b2: a2})), (1+a2)**2)
        for moment in (a1, a2, b1, b2):
            self.assertNotEqual(sp.diff(ratio, moment), 0)
        first = general_hard_point_coefficients(1, 1, 1, 1, 1e-6)
        changed = general_hard_point_coefficients(1, 1, 1, 1, 1e-6,
                                                  first_even=0.2, second_even=0.2)
        self.assertNotAlmostEqual(first[0], changed[0], places=5)
        self.assertAlmostEqual(changed[1], first[1]*1.2**2, places=9)

    def test_charge_conjugation_with_independent_moments(self):
        # Exchange the charged pions, reverse their odd DA moments and rotate
        # the frame back to its original orientation.  The normal polarization
        # reverses under that rotation, as does the C-odd pion current.
        first = general_hard_point_coefficients(
            2, 3, 4, 0.5, 1e-6, first_odd=0.1, first_even=0.2,
            second_odd=0.3, second_even=0.4)
        exchanged = general_hard_point_coefficients(
            3, 2, 4, 2, 1e-6, first_odd=-0.3, first_even=0.4,
            second_odd=-0.1, second_even=0.2)
        for original, transformed in zip(first[:2], exchanged[:2]):
            self.assertAlmostEqual(original, transformed, places=6)


if __name__ == '__main__':
    unittest.main()
