"""Baryon valence hard-tree coupling counting; run with .venv/bin/python scripts/derive_alp_pqcd_baryon_coupling_order.py.

Natural units. This is topology and color counting, not a hard-amplitude calculation.
"""
import sympy as sp
from sympy.physics.quantum import TensorProduct


def color_generators():
    """Construct SU(3) fundamental generators with tr(T^a T^b)=delta/2."""
    generators = []
    for row in range(3):
        for column in range(row + 1, 3):
            elementary = sp.zeros(3)
            elementary[row, column] = 1
            generators.extend([(elementary + elementary.T) / 2,
                               -sp.I * (elementary - elementary.T) / 2])
    generators.extend([sp.diag(1, -1, 0) / 2,
                       sp.diag(1, 1, -2) / (2 * sp.sqrt(3))])
    return generators


def color_factors():
    """Evaluate two representative contractions of normalized epsilon states."""
    generators = color_generators()
    singlet = sp.Matrix([sp.LeviCivita(i, j, k) / sp.sqrt(6)
                         for i in range(3) for j in range(3) for k in range(3)])
    identity = sp.eye(3)
    quark_color = sum(((singlet.T * TensorProduct(t, t, identity) * singlet)[0]
                       for t in generators), sp.S.Zero)
    gluon_color = sum(((singlet.T * TensorProduct(t, t * u, u) * singlet)[0]
                       for t in generators for u in generators), sp.S.Zero)
    return sp.simplify(quark_color), sp.simplify(gluon_color)


def derive():
    """Solve tree incidence relations and evaluate representative color factors."""
    quark_gluon, triple_gluon, quartic_gluon, alp_gluon_legs = sp.symbols(
        'n_qg n_3g n_4g n_a_g', integer=True, nonnegative=True)
    gluon_edges = sp.symbols('n_edges', integer=True, nonnegative=True)
    g_s, alpha_s = sp.symbols('g_s alpha_s', positive=True)
    # Contract each open quark line to one vertex; the ALP-quark insertion is
    # part of one such vertex.  Only connected tree graphs are counted.
    quark_tree = sp.Eq(gluon_edges, 2 + triple_gluon + quartic_gluon)
    quark_incidence = sp.Eq(quark_gluon + 3 * triple_gluon + 4 * quartic_gluon,
                            2 * gluon_edges)
    quark_vertices = sp.solve(quark_incidence.subs(gluon_edges, quark_tree.rhs), quark_gluon)[0]
    quark_power = sp.simplify(quark_vertices + triple_gluon + 2 * quartic_gluon)
    # The ALP-gluon insertion is an extra vertex; its n-leg term supplies g_s^(n-2).
    gluon_tree = sp.Eq(gluon_edges, 3 + triple_gluon + quartic_gluon)
    gluon_incidence = sp.Eq(quark_gluon + 3 * triple_gluon + 4 * quartic_gluon
                            + alp_gluon_legs, 2 * gluon_edges)
    gluon_vertices = sp.solve(gluon_incidence.subs(gluon_edges, gluon_tree.rhs), quark_gluon)[0]
    gluon_power = sp.simplify(gluon_vertices + triple_gluon + 2 * quartic_gluon
                              + alp_gluon_legs - 2)
    quark_factor = sp.expand((g_s ** quark_power).subs(g_s**2, 4 * sp.pi * alpha_s))
    gluon_factor = sp.expand((alpha_s / (4 * sp.pi) * g_s ** gluon_power)
                             .subs(g_s**2, 4 * sp.pi * alpha_s))
    quark_color, gluon_color = color_factors()
    for label, result in [('quark tree relation', quark_tree),
                          ('quark incidence relation', quark_incidence),
                          ('quark-gluon vertices, quark source', quark_vertices),
                          ('QCD coupling power, quark source', quark_power),
                          ('gluon tree relation', gluon_tree),
                          ('gluon incidence relation', gluon_incidence),
                          ('quark-gluon vertices, gluon source', gluon_vertices),
                          ('QCD coupling power, gluon source', gluon_power),
                          ('quark source coupling factor', quark_factor),
                          ('gluon source coupling factor', gluon_factor),
                          ('quark color contraction', quark_color),
                          ('gluon color contraction', gluon_color)]:
        print(f'{label}:\n{sp.latex(result)}\n')
    return quark_power, gluon_power, quark_factor, gluon_factor, quark_color, gluon_color


if __name__ == '__main__':
    derive()
