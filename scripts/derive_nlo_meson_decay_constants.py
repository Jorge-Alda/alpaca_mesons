#!/usr/bin/env python3
"""Partial axial-current contribution; run with --test. Units: GeV.

Neutral mixing and one-loop tadpoles are derived; numerical diagonalization is not implemented.
The axial source and meson derivative are projected onto the same charged
flavour generator; f is the LO constant in u=exp(i Phi/(2f)).
"""
import sys
import unittest
import sympy as sp


def local_projection():
    f, L4, L5, L18, Lambda1 = sp.symbols('f L_4 L_5 L_18 Lambda_1', real=True, nonzero=True)
    chi_u, chi_d, chi_s = sp.symbols('chi_u chi_d chi_s', real=True)
    derivative, source = sp.symbols('derivative source', real=True)
    chi = sp.diag(chi_u, chi_d, chi_s)
    results = {}
    for name, first, second in [('pion', 0, 1), ('charged_kaon', 0, 2), ('neutral_kaon', 1, 2)]:
        generator = sp.zeros(3)
        generator[first, second] = generator[second, first] = 1
        vielbein = (2*source - derivative/f)*generator
        chi_plus = 2*chi
        lagrangian = (f**2*sp.trace(vielbein*vielbein)/4
                      + L4*sp.trace(vielbein*vielbein)*sp.trace(chi_plus)
                      + L5*sp.trace(vielbein*vielbein*chi_plus)
                      + f**2*Lambda1*sp.trace(vielbein)**2/12
                      + L18*sp.trace(vielbein)*sp.trace(vielbein*chi_plus))
        kinetic = sp.diff(lagrangian, derivative, derivative).subs({source: 0, derivative: 0})
        current = sp.diff(lagrangian, source, derivative).subs({source: 0, derivative: 0})
        bookkeeping = sp.Symbol('t')
        replacements = {L4: bookkeeping*L4, L5: bookkeeping*L5, L18: bookkeeping*L18, Lambda1: bookkeeping*Lambda1}
        relative = sp.series(((current/current.subs({L4:0,L5:0,L18:0,Lambda1:0})) /
                             sp.sqrt(kinetic/kinetic.subs({L4:0,L5:0,L18:0,Lambda1:0}))).subs(replacements),
                             bookkeeping, 0, 2).removeO().subs(bookkeeping,1).expand()
        results[name] = (sp.simplify(relative), sp.simplify(kinetic), sp.simplify(current))
    return (f,L4,L5,L18,Lambda1,chi_u,chi_d,chi_s), results




def loop_projection():
    """One-loop current plus residue in the nonet generator basis."""
    import derive_nlo_loop_self_energies as previous
    data = previous.self_energy('nonet')
    results = {}
    for name, label in [('pion',1),('charged_kaon',4),('neutral_kaon',6)]:
        current = previous.axial_current_loop_ratio('nonet',label,data['tadpole'])
        results[name] = sp.simplify(current-data['sigma_one'][label,label]/2)
    return previous, data, results

def finite_loop_projection():
    """Use LO neutral mass eigenvectors and finite dimensionally subtracted tadpoles."""
    previous, data, loops = loop_projection()
    mu = sp.Symbol('mu', positive=True)
    neutral_masses_squared = sp.symbols('m_pi0_sq m_eta_sq m_etaprime_sq', positive=True)
    rotation = sp.Matrix(3, 3, lambda i,j: sp.Symbol(f'O_{i}{j}', real=True))
    neutral = rotation*sp.diag(*[m/(16*sp.pi**2)*sp.log(m/mu**2) for m in neutral_masses_squared])*rotation.T
    tadpoles = sp.zeros(9)
    for i, label in enumerate((3,8,0)):
        for j, other in enumerate((3,8,0)):
            tadpoles[label,other] = neutral[i,j]
    for label in (1,2,4,5,6,7):
        mass = data['mass_matrix'][label,label]
        tadpoles[label,label] = mass/(16*sp.pi**2)*sp.log(mass/mu**2)
    substitution = previous.tadpole_substitution(data['tadpole'], tadpoles)
    return previous, data, {name: sp.expand(value.subs(substitution)) for name,value in loops.items()}, mu, rotation, neutral_masses_squared
class TestLocalProjection(unittest.TestCase):
    def test_charged_generator_trace_formula(self):
        (f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange), results = local_projection()
        quark_mass_matrix = sp.diag(mass_up, mass_down, mass_strange)
        for name, row, column in [('pion', 0, 1), ('charged_kaon', 0, 2), ('neutral_kaon', 1, 2)]:
            generator = sp.zeros(3)
            generator[row, column] = sp.sqrt(2)
            anticommutator = generator * generator.H + generator.H * generator
            # The diagonal variables represent 2 B_0 times the quark masses.
            trace_formula = 1 + (4 * L4 * sp.trace(quark_mass_matrix)
                                 + L5 * sp.trace(quark_mass_matrix * anticommutator)) / f**2
            self.assertEqual(sp.simplify(results[name][0] - trace_formula), 0)

    def test_local_terms(self):
        (f,L4,L5,L18,Lambda1,u,d,s), result = local_projection()
        for name, x, y in [('pion',u,d),('charged_kaon',u,s),('neutral_kaon',d,s)]:
            expected = 1+4*L4*(u+d+s)/f**2+2*L5*(x+y)/f**2
            self.assertEqual(sp.simplify(result[name][0]-expected), 0)
            self.assertFalse(result[name][0].has(L18,Lambda1))

    def test_poles(self):
        previous, data, loops = loop_projection()
        variables, local = local_projection()
        f,L4,L5,L18,Lambda1,u,d,s = variables
        pole = sp.Symbol('lambda')
        tadpoles = previous.tadpole_substitution(data['tadpole'], 2*pole*data['mass_matrix'])
        mass_map = {u: 2*previous.B_ZERO*previous.MASS_UP,
                    d: 2*previous.B_ZERO*previous.MASS_DOWN,
                    s: 2*previous.B_ZERO*previous.MASS_STRANGE,
                    f: previous.F_PI,
                    L4: pole/sp.Integer(8), L5: 3*pole/sp.Integer(8)}
        for name in loops:
            residual = loops[name].subs(tadpoles)+(local[name][0]-1).subs(mass_map)
            self.assertEqual(sp.simplify(residual), 0)

    def test_octet_isospin_limit(self):
        import derive_nlo_loop_self_energies as previous
        checks = previous.gasser_leutwyler_checks()
        for name in ('F_pi/F','F_K/F'):
            self.assertEqual(checks[name], 0)

    def test_strict_ratio_octet_limit(self):
        previous, data, loops = loop_projection()
        variables, local = local_projection()
        f,L4,L5,L18,Lambda1,u,d,s = variables
        t_pi,t_K,t_eta = sp.symbols('t_pi t_K t_eta', real=True)
        tadpoles = sp.zeros(9)
        for label in (1,2,3): tadpoles[label,label] = t_pi
        for label in (4,5,6,7): tadpoles[label,label] = t_K
        tadpoles[8,8] = t_eta
        substitution = previous.tadpole_substitution(data['tadpole'],tadpoles)
        difference = (loops['neutral_kaon']-loops['pion']).subs(substitution)
        expected = 5*t_pi/(8*previous.F_PI**2)-t_K/(4*previous.F_PI**2)-3*t_eta/(8*previous.F_PI**2)
        self.assertEqual(sp.simplify(difference-expected),0)
        local_ratio = sp.expand(local['neutral_kaon'][0]-local['pion'][0])
        self.assertEqual(sp.simplify(local_ratio-2*L5*(s-u)/f**2),0)

    def test_scale_independence(self):
        previous, data, loops = loop_projection()
        variables, local = local_projection()
        f,L4,L5,L18,Lambda1,u,d,s = variables
        mu = sp.Symbol('mu', positive=True)
        tadpoles = previous.tadpole_substitution(
            data['tadpole'], -data['mass_matrix']*sp.log(mu)/(8*sp.pi**2))
        mass_map = {u: 2*previous.B_ZERO*previous.MASS_UP,
                    d: 2*previous.B_ZERO*previous.MASS_DOWN,
                    s: 2*previous.B_ZERO*previous.MASS_STRANGE,
                    f: previous.F_PI,
                    L4: -sp.log(mu)/(128*sp.pi**2),
                    L5: -3*sp.log(mu)/(128*sp.pi**2)}
        for name in loops:
            total = loops[name].subs(tadpoles)+(local[name][0]-1).subs(mass_map)
            self.assertEqual(sp.simplify(mu*sp.diff(total,mu)),0)

    def test_lo_equality(self):
        (f,L4,L5,L18,Lambda1,u,d,s), local = local_projection()
        for name in local:
            self.assertEqual(local[name][0].subs({L4:0,L5:0,L18:0,Lambda1:0}),1)

    def test_neutral_spectral_derivative(self):
        previous, data, finite, mu, rotation, masses = finite_loop_projection()
        spectral = rotation*sp.diag(*masses)*rotation.T
        scale_mass = sp.zeros(9)
        for i, label in enumerate((3,8,0)):
            for j, other in enumerate((3,8,0)):
                scale_mass[label,other] = spectral[i,j]
        for label in (1,2,4,5,6,7):
            scale_mass[label,label] = data['mass_matrix'][label,label]
        _, _, loops = loop_projection()
        tadpoles = previous.tadpole_substitution(data['tadpole'], -scale_mass/(8*sp.pi**2))
        for name in finite:
            self.assertEqual(sp.simplify(mu*sp.diff(finite[name],mu)-loops[name].subs(tadpoles)),0)

    def test_finite_full_scale_cancellation(self):
        previous, data, finite, mu, rotation, masses = finite_loop_projection()
        variables, local = local_projection()
        f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
        neutral_mass = data['mass_matrix'].extract((3, 8, 0), (3, 8, 0))
        spectral = rotation * sp.diag(*masses) * rotation.T
        mass_map = {mass_up: 2 * previous.B_ZERO * previous.MASS_UP,
                    mass_down: 2 * previous.B_ZERO * previous.MASS_DOWN,
                    mass_strange: 2 * previous.B_ZERO * previous.MASS_STRANGE,
                    f: previous.F_PI,
                    L4: -sp.log(mu)/(128*sp.pi**2),
                    L5: -3*sp.log(mu)/(128*sp.pi**2)}
        for name in finite:
            _, _, loops = loop_projection()
            spectral_matrix = sp.zeros(9)
            for i, label in enumerate((3, 8, 0)):
                for j, other in enumerate((3, 8, 0)):
                    spectral_matrix[label, other] = spectral[i, j]
            for label in (1, 2, 4, 5, 6, 7):
                spectral_matrix[label, label] = data['mass_matrix'][label, label]
            scale_loop = loops[name].subs(previous.tadpole_substitution(
                data['tadpole'], -spectral_matrix/(8*sp.pi**2)))
            self.assertEqual(sp.simplify(mu*sp.diff(finite[name], mu)-scale_loop), 0)
            for i, label in enumerate((3, 8, 0)):
                for j, other in enumerate((3, 8, 0)):
                    spectral_matrix[label, other] = neutral_mass[i, j]
            scale_loop = loops[name].subs(previous.tadpole_substitution(
                data['tadpole'], -spectral_matrix/(8*sp.pi**2)))
            local_scale = mu * sp.diff((local[name][0]-1).subs(mass_map), mu)
            self.assertEqual(sp.simplify(scale_loop + local_scale), 0)

    def test_actual_octet_limit(self):
        previous, data, loops = loop_projection()
        variables, local = local_projection()
        f,L4,L5,L18,Lambda1,u,d,s = variables
        t_pi,t_K,t_eta = sp.symbols('t_pi t_K t_eta', real=True)
        tadpoles = sp.zeros(9)
        for label in (1,2,3): tadpoles[label,label] = t_pi
        for label in (4,5,6,7): tadpoles[label,label] = t_K
        tadpoles[8,8] = t_eta
        substitution = previous.tadpole_substitution(data['tadpole'],tadpoles)
        actual = {name: sp.simplify(value.subs(substitution)) for name,value in loops.items()}
        self.assertEqual(sp.simplify(actual['pion']+(2*t_pi+t_K)/(2*previous.F_PI**2)),0)
        self.assertEqual(sp.simplify(actual['neutral_kaon']+(3*t_pi+6*t_K+3*t_eta)/(8*previous.F_PI**2)),0)
        ratio = (local['neutral_kaon'][0]-local['pion'][0]).subs(d,u) + (actual['neutral_kaon']-actual['pion']).subs(previous.F_PI,f)
        expected = 2*L5*(s-u)/f**2 + (5*t_pi-2*t_K-3*t_eta)/(8*f**2)
        self.assertEqual(sp.simplify(ratio-expected),0)

    def test_finite_eta_prime_decoupling(self):
        previous, data, finite, mu, rotation, masses = finite_loop_projection()
        rotation_identity = {rotation[i, j]: int(i == j) for i in range(3) for j in range(3)}
        isospin = {previous.MASS_DOWN: previous.MASS_UP}
        pion_mass = data['mass_matrix'][1, 1].subs(isospin)
        kaon_mass = data['mass_matrix'][4, 4].subs(isospin)
        eta_mass = data['mass_matrix'][8, 8].subs(isospin)
        substitution = {**rotation_identity, masses[0]: pion_mass, masses[1]: eta_mass}
        tadpole = lambda mass: mass*sp.log(mass/mu**2)/(16*sp.pi**2)
        pion = -(2*tadpole(pion_mass)+tadpole(kaon_mass))/(2*previous.F_PI**2)
        kaon = -(3*tadpole(pion_mass)+6*tadpole(kaon_mass)+3*tadpole(eta_mass))/(8*previous.F_PI**2)
        self.assertEqual(sp.simplify(finite['pion'].subs(substitution).subs(isospin)-pion), 0)
        self.assertEqual(sp.simplify(finite['neutral_kaon'].subs(substitution).subs(isospin)-kaon), 0)
        self.assertEqual(sp.simplify((finite['neutral_kaon']-finite['pion']).subs(substitution).subs(isospin)-(kaon-pion)), 0)

    def test_non_derivative_strong_operators_have_no_current_or_residue(self):
        import derive_nlo_loop_self_energies as previous
        field, source, field_derivative = sp.symbols('field source field_derivative', real=True)
        for label in (1, 4, 6):
            generator = previous.GENERATORS[label]
            chi = previous.chi_zero()
            u = sp.eye(3) + sp.I*field*generator/(2*previous.F_PI) - field**2*generator**2/(8*previous.F_PI**2)
            udagger = u.conjugate().T
            chi_plus = udagger*chi*udagger + u*chi* u
            chi_minus = udagger*chi*udagger - u*chi*u
            # The singlet invariant X_TC is independent of off-diagonal
            # mesons. All these terms contain no axial source or derivatives.
            terms = [sp.trace(chi_plus**2+chi_minus**2), sp.trace(chi_plus)**2,
                     sp.trace(chi_minus)**2, sp.trace(chi_minus),
                     sp.trace(chi_plus*chi_minus)]
            for term in terms:
                self.assertEqual(sp.diff(term, source), 0)
                self.assertEqual(sp.diff(term, field_derivative, 2), 0)

    def test_neutral_octet_current_singlet_coupling(self):
        import derive_nlo_loop_self_energies as previous
        f,L18,Lambda1 = sp.symbols('f L_18 Lambda_1', real=True, nonzero=True)
        u,d,s = sp.symbols('chi_u chi_d chi_s', real=True)
        singlet_derivative, octet_source = sp.symbols('singlet_derivative octet_source', real=True)
        chi = sp.diag(u,d,s)
        vielbein = -singlet_derivative*previous.GENERATORS[0]/f + 2*octet_source*previous.GENERATORS[8]
        singlet_term = f**2*Lambda1*sp.trace(vielbein)**2/12
        l18_term = L18*sp.trace(vielbein)*sp.trace(vielbein*2*chi)
        mixing = sp.simplify(sp.diff(l18_term, singlet_derivative, octet_source))
        self.assertEqual(sp.simplify(mixing+4*sp.sqrt(2)*L18*(u+d-2*s)/f),0)
        self.assertEqual(sp.diff(singlet_term,singlet_derivative,octet_source),0)
        self.assertNotEqual(sp.diff(singlet_term,singlet_derivative,2),0)

    def test_isospin_kaons(self):
        symbols, result = local_projection()
        u,d = symbols[-3:-1]
        self.assertEqual(sp.simplify((result['charged_kaon'][0]-result['neutral_kaon'][0]).subs(d,u)),0)

    def test_finite_loop_output_has_no_contraction_brackets(self):
        _, _, finite, _, _, _ = finite_loop_projection()
        for expression in finite.values():
            self.assertNotIn(r'\langle', sp.latex(expression))
            self.assertNotIn('<', sp.latex(expression))


if __name__ == '__main__':
    if '--test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        _, result = local_projection()
        print('Local and finite loop contributions; O diagonalizes the neutral mass matrix.')
        for name, values in result.items():
            print(name + ' local f_P/f = ' + sp.latex(values[0]))
        previous, data, finite, _, rotation, masses = finite_loop_projection()
        for name, value in finite.items():
            print(name + ' finite neutral-mixing correction = ' + sp.latex(value.subs(previous.F_PI, sp.Symbol('f', positive=True))))
        symbols, local = local_projection()
        full_ratio = 1 + local['neutral_kaon'][0] - local['pion'][0] + finite['neutral_kaon'] - finite['pion']
        print('f_K0/f_pi strict NLO = ' + sp.latex(sp.simplify(full_ratio.subs(previous.F_PI, symbols[0]))))
        neutral_mass = data['mass_matrix'].extract((3,8,0),(3,8,0))
        print('Neutral spectral condition: ' + sp.latex(sp.Eq(neutral_mass, rotation*sp.diag(*masses)*rotation.T, evaluate=False)))
        print('Neutral orthogonality: ' + sp.latex(sp.Eq(rotation.T*rotation, sp.eye(3), evaluate=False)))
