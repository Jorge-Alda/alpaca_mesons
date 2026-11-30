"""Derive conditional tree-level partonic widths; not an NLO inclusive rate.

Run: .venv/bin/python scripts/derive_alp_pqcd_partonic_tree_width.py
All masses and decay constants use GeV; couplings are dimensionless.
"""
import math
import sympy as sp
from sympy.physics.matrices import mgamma


def compare_exclusive_widths(exclusive_widths, inclusive_width):
    """Compare GeV widths, using a separately supplied infrared-safe inclusive rate."""
    if inclusive_width < 0 or any(width < 0 for width in exclusive_widths):
        raise ValueError('Decay widths must be non-negative')
    return sum(exclusive_widths) > inclusive_width


def effective_gluon_coefficient(alp_mass, c_ga, quark_masses, c_ap):
    """One-loop coefficient, using Eq. (15) of Bauer:2020jbp in the invariant basis.

    This does not include real or virtual QCD corrections to the total width.
    """
    if len(quark_masses) != len(c_ap):
        raise ValueError('A coupling is required for each quark mass')
    coefficient = complex(c_ga)
    for mass, coupling in zip(quark_masses, c_ap):
        if mass == 0:
            continue
        tau = 4 * mass**2 / alp_mass**2
        if tau >= 1:
            loop_function = math.asin(1 / math.sqrt(tau))
        else:
            velocity = math.sqrt(1 - tau)
            loop_function = math.pi / 2 + 0.5j * (2 * math.log1p(velocity) - math.log(tau))
        coefficient -= coupling * tau * loop_function**2
    return coefficient


def gluon_two_body_width(alp_mass, decay_constant, alpha_s, coefficient):
    """Two-body one-loop width in GeV, with no inclusive QCD correction."""
    return alpha_s**2 * alp_mass**3 * abs(coefficient)**2 / (8 * math.pi**3 * decay_constant**2)


def flavour_changing_tree_width(alp_mass, decay_constant, quark_mass, antiquark_mass, c_ap, c_vs):
    """Tree width of one charge assignment a -> q_i anti-q_j, in GeV.

    Assumes Hermitian source matrices; the charge-conjugate width is equal
    for the same masses and therefore is not included in this value.
    """
    if alp_mass <= quark_mass + antiquark_mass:
        return 0.0
    sum_mass = quark_mass + antiquark_mass
    difference_mass = quark_mass - antiquark_mass
    momentum = math.sqrt((alp_mass**2 - sum_mass**2) * (alp_mass**2 - difference_mass**2)) / (2 * alp_mass)
    spin_sum = 2 * (
        abs(c_ap)**2 * sum_mass**2 * (alp_mass**2 - difference_mass**2)
        + abs(c_vs)**2 * difference_mass**2 * (alp_mass**2 - sum_mass**2)
    ) / decay_constant**2
    return 3 * momentum * spin_sum / (8 * math.pi * alp_mass**2)


def inclusive_hadronic_width(alp_mass, decay_constant, alpha_s, c_ga, quark_masses, c_ap, active_flavours, flavour_pairs=()):
    """Approximate inclusive rate in GeV with optional off-diagonal sources.

    Running inputs are supplied at the same scale, conventionally m_a. The
    massless-QCD correction is unreliable near heavy-flavour thresholds.
    Each flavour_pairs entry is (m_i, m_j, c_AP_ij, c_VS_ij), listed once;
    both charge assignments enter. Off-diagonal rates are at tree level.
    Higher-order off-diagonal corrections and gluon–quark interference in
    q qbar (+g) are omitted, and may be significant for generic couplings.
    """
    if len(quark_masses) != len(c_ap):
        raise ValueError('A coupling is required for each quark mass')
    quark_width = sum(
        3 * alp_mass * mass**2 * abs(coupling)**2
        * math.sqrt(1 - 4 * mass**2 / alp_mass**2)
        / (2 * math.pi * decay_constant**2)
        for mass, coupling in zip(quark_masses, c_ap)
        if 2 * mass < alp_mass
    )
    coefficient = effective_gluon_coefficient(alp_mass, c_ga, quark_masses, c_ap)
    gluon_width = gluon_two_body_width(alp_mass, decay_constant, alpha_s, coefficient)
    flavour_changing_width = sum(
        2 * flavour_changing_tree_width(alp_mass, decay_constant, mass_i, mass_j, coupling_ap, coupling_vs)
        for mass_i, mass_j, coupling_ap, coupling_vs in flavour_pairs
    )
    return flavour_changing_width + quark_width * (1 + 5.67 * alpha_s / math.pi) + gluon_width * (
        1 + (97 / 4 - 7 * active_flavours / 6) * alpha_s / math.pi
    )


def derive_widths():
    mass, quark_mass, decay_constant = sp.symbols('m_a m_q f_a', positive=True)
    alpha_s, c_ga, c_ap = sp.symbols('alpha_s c_GA c_qAP', real=True)
    momentum = sp.sqrt(mass**2 / 4 - quark_mass**2)
    identity = sp.eye(4)
    slash_quark = mass * mgamma(0) / 2 - momentum * mgamma(3)
    slash_antiquark = mass * mgamma(0) / 2 + momentum * mgamma(3)
    gamma_five = mgamma(5)
    # Spin sum for i g a qbar gamma5 q: conjugate vertex also i gamma5.
    trace = sp.simplify(-sp.trace((slash_quark + quark_mass * identity) * gamma_five * (slash_antiquark - quark_mass * identity) * gamma_five))
    quark_coupling = 2 * quark_mass * c_ap / decay_constant
    phase_space = momentum / (8 * sp.pi * mass**2)
    quark_width = sp.simplify(3 * quark_coupling**2 * trace * phase_space)
    # Direct contraction of epsilon^{mu nu rho sigma} p1_rho p2_sigma.
    p1 = [mass / 2, 0, 0, -mass / 2]
    p2 = [mass / 2, 0, 0, mass / 2]
    metric = [1, -1, -1, -1]
    tensor = sp.Matrix(4, 4, lambda mu, nu: sum(sp.LeviCivita(mu, nu, rho, sigma) * p1[rho] * p2[sigma] for rho in range(4) for sigma in range(4)))
    tensor_square = sp.simplify(sum(metric[mu] * metric[nu] * tensor[mu, nu]**2 for mu in range(4) for nu in range(4)))
    vertex_coefficient = alpha_s * c_ga / (sp.pi * decay_constant)
    gluon_spin_colour_sum = sp.simplify(8 * vertex_coefficient**2 * tensor_square)
    gluon_width = sp.simplify(gluon_spin_colour_sum / (32 * sp.pi * mass))
    return mass, quark_mass, trace, tensor_square, quark_width, gluon_width


def derive_flavour_changing_spin_traces():
    """Spin sums before applying the scalar and pseudoscalar couplings."""
    mass, quark_mass, antiquark_mass = sp.symbols('m_a m_i m_j', positive=True)
    energy_quark = (mass**2 + quark_mass**2 - antiquark_mass**2) / (2 * mass)
    energy_antiquark = mass - energy_quark
    momentum_squared = energy_quark**2 - quark_mass**2
    momentum = sp.sqrt(momentum_squared)
    slash_quark = energy_quark * mgamma(0) - momentum * mgamma(3)
    slash_antiquark = energy_antiquark * mgamma(0) + momentum * mgamma(3)
    identity = sp.eye(4)
    fermion_quark = slash_quark + quark_mass * identity
    fermion_antiquark = slash_antiquark - antiquark_mass * identity
    scalar = sp.simplify(sp.trace(fermion_quark * fermion_antiquark))
    pseudoscalar = sp.simplify(-sp.trace(fermion_quark * mgamma(5) * fermion_antiquark * mgamma(5)))
    mixed = sp.simplify(sp.trace(fermion_quark * fermion_antiquark * mgamma(5)))
    return mass, quark_mass, antiquark_mass, scalar, pseudoscalar, mixed


def main():
    print('Direct tree-level contributions; no real or virtual QCD corrections; GeV units.')
    labels = ['ALP mass', 'quark mass', 'fermion spin trace', 'two-gluon tensor contraction', 'quark-pair width', 'two-gluon width']
    for label, expression in zip(labels, derive_widths()):
        print(f'{label}:\n{sp.latex(expression)}\n')
    _, _, _, scalar, pseudoscalar, mixed = derive_flavour_changing_spin_traces()
    for label, expression in [('Off-diagonal scalar trace', scalar), ('Off-diagonal pseudoscalar trace', pseudoscalar), ('Scalar-pseudoscalar interference trace', mixed)]:
        print(f'{label}:\n{sp.latex(expression)}\n')
    energy, maximum_energy, minimum_energy = sp.symbols(
        'E E_max E_min', positive=True
    )
    soft_integral = sp.integrate(1 / energy, (energy, minimum_energy, maximum_energy))
    print(f'Soft real-emission energy integral:\n{sp.latex(soft_integral)}\n')
    print(f'Removal of the soft regulator:\n{sp.latex(sp.limit(soft_integral, minimum_energy, 0, dir="+"))}\n')


if __name__ == '__main__':
    main()
