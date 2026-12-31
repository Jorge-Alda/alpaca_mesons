#!/usr/bin/env python3
"""ALP emission from partons: gluon splitting and tree-level 2 -> 2 scattering.

Invocation:
    .venv/bin/python scripts/derive_alp_parton_amplitudes.py

Only L = (alpha_s c_GA/4 pi)(a/f_a) G Gtilde is used, with Gtilde = (1/2) epsilon G
(conventions of Alda:2026nrd, parametrisation c_q^A = 0). Quarks are massless.
Amplitudes are evaluated from Feynman diagrams with explicit polarisation
vectors, spinors and colour matrices, and compared with closed forms.
Squared amplitudes are averaged over initial and summed over final spins and
colours. Natural units; all functions are for f_a in the units of the momenta.
The explanations are in memory/alp/production/alp-gluon-splitting.md and
memory/alp/production/alp-parton-two-to-two-amplitudes.md.
"""

from functools import lru_cache
from itertools import product

import numpy as np

from derive_alp_production_operator import METRIC, dirac_matrices, levi_civita

GAMMAS, GAMMA5 = dirac_matrices()
EPSILON = levi_civita()
CASIMIR_ADJOINT = 3.0
SQUARED_COUPLING_FACTOR = 4 * np.pi  # g_s^2 = 4 pi alpha_s


# ---------------------------------------------------------------------------
# Closed forms
# ---------------------------------------------------------------------------


def gluon_fusion_strength(alpha_s, gluon_coupling, decay_constant):
    """sigma(g g -> a) / [m_a^2 delta(s - m_a^2)]."""
    return alpha_s**2 * abs(gluon_coupling) ** 2 / (64 * np.pi * decay_constant**2)


def squared_gg_to_ag(s, t, u, alp_mass_squared):
    """|M|^2 for g g -> a g, in units of alpha_s^3 c_GA^2/f_a^2."""
    return 3 / (8 * np.pi) * (s**4 + t**4 + u**4 + alp_mass_squared**4) / (s * t * u)


def squared_qg_to_aq(s, momentum_transfer, u):
    """|M|^2 for q g -> a q (or antiquark), in units of alpha_s^3 c_GA^2/f_a^2.

    momentum_transfer is (p_g - p_a)^2 = (p_q - p_q')^2; u is (p_q - p_a)^2.
    """
    return (s**2 + u**2) / (-momentum_transfer) / (6 * np.pi)


def squared_qqbar_to_ag(s, t, u):
    """|M|^2 for q qbar -> a g, in units of alpha_s^3 c_GA^2/f_a^2."""
    return 4 / (9 * np.pi) * (t**2 + u**2) / s


def splitting_density(virtuality, momentum_fraction, alp_mass, polarisations="transverse"):
    """dP/(dt dz) for g*(t) -> g a, in units of alpha_s^2 c_GA^2/f_a^2.

    momentum_fraction z is the light-cone fraction of the ALP, between m_a^2/t and 1.
    "transverse": average over the two helicities of the g*.
    "metric sum": sum with -g_{mu nu} divided by two (three spin states over two).
    """
    minimum = alp_mass**2 / virtuality
    flat = (1 - minimum) ** 2 / (64 * np.pi**4)
    if polarisations == "metric sum":
        return flat * np.ones_like(np.asarray(momentum_fraction, float))
    rescaled = (momentum_fraction - minimum) / (1 - minimum)
    return flat * (rescaled**2 + (1 - rescaled) ** 2)


def splitting_probability(maximal_virtuality, minimal_virtuality=0.0, polarisations="transverse"):
    """Integral over z and over t (GeV^2) for m_a = 0, in units of alpha_s^2 c_GA^2/f_a^2."""
    factor = 2 / 3 if polarisations == "transverse" else 1.0
    return factor * (maximal_virtuality - minimal_virtuality) / (64 * np.pi**4)


def codexb_splitting(virtuality, alp_mass):
    """P_{g -> a g} of CODEX-b:2019jve in units of alpha_s c_GA^2/f_a^2.

    Its coupling 4 pi alpha_s c_G/Lambda equals alpha_s c_GA/(4 pi f_a).
    """
    coupling_ratio = 1 / (16 * np.pi**2)
    return np.pi * coupling_ratio**2 * virtuality * (1 - alp_mass**2 / virtuality) ** 2


# ---------------------------------------------------------------------------
# Building blocks of the diagrams (all momenta incoming, fields e^{-i p x})
# ---------------------------------------------------------------------------


def dot(first, second):
    return np.einsum("...m,m,...m->...", first, np.diag(METRIC), second)


def lower(vector):
    return vector * np.diag(METRIC)


def field_tensor(momentum, polarisation):
    """-i (p_mu e_nu - p_nu e_mu), lower indices."""
    outer = np.multiply.outer(lower(momentum), lower(polarisation))
    return -1j * (outer - outer.T)


def dual_contraction(first, second):
    """first_{mu nu} epsilon^{mu nu rho sigma} second_{rho sigma} / 2."""
    return 0.5 * np.einsum("mnrs,mn,rs", EPSILON, first, second)


def polarisation_vectors(momentum):
    """Two real transverse vectors for a massless momentum of either sign of energy."""
    direction = momentum[1:] / np.linalg.norm(momentum[1:])
    reference = np.eye(3)[np.argmin(np.abs(direction))]
    first = np.cross(direction, reference)
    first /= np.linalg.norm(first)
    second = np.cross(direction, first)
    return [np.concatenate([[0], first]), np.concatenate([[0], second])]


def slash(vector):
    return np.einsum("m,mab->ab", lower(vector), GAMMAS)


def massless_spinors(momentum):
    """Columns u with sum u ubar = pslash, for positive energy."""
    values, vectors = np.linalg.eigh(slash(momentum) @ GAMMAS[0])
    return [np.sqrt(value) * vector for value, vector in zip(values, vectors.T) if value > 1e-9 * momentum[0]]


def two_to_two_momenta(energy, first_mass, cosine, azimuth=0.4, orientation=(0.3, 1.1)):
    """p1, p2 (massless) -> p3 (first_mass), p4 (massless), rotated to a general direction."""
    size = (energy**2 - first_mass**2) / (2 * energy)
    sine = np.sqrt(1 - cosine**2)
    final = size * np.array([sine * np.cos(azimuth), sine * np.sin(azimuth), cosine])
    beam = energy / 2 * np.array([0, 0, 1])
    polar, turn = orientation
    rotation = np.array(
        [[np.cos(turn), -np.sin(turn), 0], [np.sin(turn), np.cos(turn), 0], [0, 0, 1]]
    ) @ np.array([[np.cos(polar), 0, np.sin(polar)], [0, 1, 0], [-np.sin(polar), 0, np.cos(polar)]])
    beam, final = rotation @ beam, rotation @ final
    return (
        np.array([energy / 2, *beam]),
        np.array([energy / 2, *-beam]),
        np.array([np.sqrt(size**2 + first_mass**2), *final]),
        np.array([size, *-final]),
    )


@lru_cache
def gell_mann_matrices():
    """Generators T^a = lambda^a/2 and structure constants f^{abc}."""
    matrices = np.zeros((8, 3, 3), complex)
    for index, (row, column) in zip((0, 3, 5), ((0, 1), (0, 2), (1, 2))):
        matrices[index, row, column] = matrices[index, column, row] = 1
        matrices[index + 1, row, column], matrices[index + 1, column, row] = -1j, 1j
    matrices[2] = np.diag([1, -1, 0])
    matrices[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    generators = matrices / 2
    commutators = np.einsum("aij,bjk->abik", generators, generators)
    commutators = commutators - commutators.transpose(1, 0, 2, 3)
    structure = np.real(-2j * np.einsum("abik,cki->abc", commutators, generators))
    return generators, structure


# ---------------------------------------------------------------------------
# Diagrams. Units g_s = alpha_s c_GA/(4 pi f_a) = 1.
# ---------------------------------------------------------------------------


def two_gluon_field(first_momentum, first, second_momentum, second):
    """Gluon field emitted by two gluons, Feynman gauge, colour factor f^{abc} removed.

    G^a = d_mu A_nu^a - d_nu A_mu^a + g f^{abc} A_mu^b A_nu^c. The three-gluon
    vertex times the propagator gives A; the returned tensor also contains the
    commutator, which supplies the contact vertex with one ALP and three gluons.
    """
    total = first_momentum + second_momentum
    current = (
        dot(first, second) * (first_momentum - second_momentum)
        + 2 * dot(second_momentum, first) * second
        - 2 * dot(first_momentum, second) * first
        + dot(first_momentum, first) * second
        - dot(second_momentum, second) * first
    )
    potential = -1j * current / dot(total, total)
    commutator = np.multiply.outer(lower(first), lower(second))
    return field_tensor(total, potential) + commutator - commutator.T, potential


def three_gluon_alp_amplitude(momenta, polarisations):
    """Coefficient of f^{abc} in the g g g a amplitude (gluon momenta incoming)."""
    amplitude = 0.0
    for first, second, third in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        pair, _ = two_gluon_field(
            momenta[first], polarisations[first], momenta[second], polarisations[second]
        )
        amplitude += 2 * dual_contraction(pair, field_tensor(momenta[third], polarisations[third]))
    return amplitude


def quark_gluon_alp_amplitude(outgoing, incoming, exchanged, gluon_momentum, polarisation):
    """Current outgoing-bar gamma^mu incoming -> g* -> with one external gluon and the ALP.

    exchanged is the momentum carried by the g*; the colour factor T^a is removed.
    """
    current = np.einsum("a,ab,mbc,c->m", outgoing.conj(), GAMMAS[0], GAMMAS, incoming)
    potential = -current / dot(exchanged, exchanged)
    return 2 * dual_contraction(
        field_tensor(exchanged, potential), field_tensor(gluon_momentum, polarisation)
    )


def numerical_squared_amplitudes(energy, alp_mass, cosine):
    """|M|^2 for gg->ag, qg->aq, q qbar->ag from the diagrams, units alpha_s^3 c_GA^2/f_a^2.

    In all processes p1 + p2 -> p_a + p4 and, for q g, the quark is p1.
    """
    generators, structure = gell_mann_matrices()
    p1, p2, _, p4 = two_to_two_momenta(energy, alp_mass, cosine)
    conversion = SQUARED_COUPLING_FACTOR / (4 * np.pi) ** 2
    momenta = (p1, p2, -p4)
    gluons = sum(
        abs(three_gluon_alp_amplitude(momenta, choice)) ** 2
        for choice in product(*(polarisation_vectors(p) for p in momenta))
    ) * np.sum(structure**2) / (4 * 64)
    quark_colour = np.einsum("aij,aji->", generators, generators).real
    scattering = sum(
        abs(quark_gluon_alp_amplitude(final, initial, p1 - p4, p2, polarisation)) ** 2
        for final in massless_spinors(p4)
        for initial in massless_spinors(p1)
        for polarisation in polarisation_vectors(p2)
    ) * quark_colour / (4 * 24)
    annihilation = sum(
        abs(quark_gluon_alp_amplitude(antiquark, quark, p1 + p2, -p4, polarisation)) ** 2
        for antiquark in massless_spinors(p2)
        for quark in massless_spinors(p1)
        for polarisation in polarisation_vectors(p4)
    ) * quark_colour / (4 * 9)
    return conversion * np.array([gluons, scattering, annihilation])


# ---------------------------------------------------------------------------
# Splitting and test of the independent-emission picture
# ---------------------------------------------------------------------------


def numerical_splitting_density(virtuality, momentum_fraction, alp_mass, polarisations="transverse"):
    """dP/(dt dz) from the g* g a vertex, units alpha_s^2 c_GA^2/f_a^2.

    dP = dt/(2 pi t^2) dPhi_2 <|V|^2>; colour gives one (delta^{ab}).
    """
    minimum = alp_mass**2 / virtuality
    cosine = 2 * (momentum_fraction - minimum) / (1 - minimum) - 1  # ALP in the g* rest frame
    size = (virtuality - alp_mass**2) / (2 * np.sqrt(virtuality))
    direction = np.array([np.sqrt(1 - cosine**2), 0, cosine])
    parent = np.array([np.sqrt(virtuality), 0, 0, 0])
    gluon = np.array([size, *-size * direction])
    spins = np.eye(4)[1:4] if polarisations == "metric sum" else np.eye(4)[1:3]
    squared = sum(
        abs(2 * dual_contraction(field_tensor(parent, spin), field_tensor(-gluon, outgoing))) ** 2
        for spin in spins
        for outgoing in polarisation_vectors(gluon)
    ) / 2
    phase_space = 1 / (8 * np.pi)  # dPhi_2/dz: (1 - m_a^2/t) dcos/2 = dz
    return squared * phase_space / (2 * np.pi * virtuality**2) / (4 * np.pi) ** 2


def colour_singlet_squared_amplitudes(first, second, alp_mass=0.0):
    """S -> g(k1) g(k2) a for S coupled to G G, with m_S = 1 and spins summed.

    first = (k1 + k_a)^2, second = (k2 + k_a)^2. Returns |M|^2 of the complete
    amplitude, of the diagram in which the ALP comes from the g* of virtuality
    first, and of the other diagram. Units of the vertices S G G/(-4), a G Gtilde.
    """
    pair = 1 + alp_mass**2 - first - second  # (k1 + k2)^2
    energy1, energy2 = (1 - second) / 2, (1 - first) / 2
    cosine = 1 - pair / (2 * energy1 * energy2)
    k1 = energy1 * np.array([1, 0, 0, 1])
    k2 = energy2 * np.array([1, np.sqrt(max(1 - cosine**2, 0)), 0, cosine])
    alp = np.array([1.0, 0, 0, 0]) - k1 - k2
    raise_indices = np.multiply.outer(np.diag(METRIC), np.diag(METRIC))
    squares = np.zeros(3)
    for e1, e2 in product(polarisation_vectors(k1), polarisation_vectors(k2)):
        parts = []
        for near, e_near, far, e_far in ((k1, e1, k2, e2), (k2, e2, k1, e1)):
            # j^nu = -4 d_mu a Gtilde^{mu nu} and A = j/q^2, from L = a G Gtilde
            dual = 0.5 * np.einsum("mnrs,rs", EPSILON, field_tensor(-near, e_near))
            source = -4 * np.einsum("m,mn->n", 1j * lower(alp), dual)
            parent = near + alp
            emitted = field_tensor(-parent, source / dot(parent, parent))
            parts.append(-0.5 * np.sum(emitted * raise_indices * field_tensor(-far, e_far)))
        squares += np.abs([sum(parts), *parts]) ** 2
    return squares


# dPhi_3 = ds1 ds2/(128 pi^3 m_S^2); two-body: |M|^2 summed = m_S^4/2, Phi_2 = 1/(8 pi)
DECAY_NORMALISATION = (1 / (128 * np.pi**3)) / (0.5 / (8 * np.pi)) / (4 * np.pi) ** 2


def colour_singlet_distribution(first, alp_mass=0.0, nodes=30):
    """dGamma(S -> g g a)/dt over Gamma(S -> g g) at t = first (m_S = 1).

    Same three terms as colour_singlet_squared_amplitudes, units alpha_s^2 c_GA^2/f_a^2.
    """
    points, weights = np.polynomial.legendre.leggauss(nodes)
    squared_mass = alp_mass**2
    pair_range = (first - squared_mass) * (1 - first) / first  # range of (k1 + k2)^2
    return DECAY_NORMALISATION * pair_range * sum(
        weight / 2 * colour_singlet_squared_amplitudes(
            first, 1 + squared_mass - first - pair_range * (point + 1) / 2, alp_mass
        )
        for point, weight in zip(points, weights)
    )


def colour_singlet_decay_ratio(alp_mass=0.0, nodes=30):
    """Gamma(S -> g g a)/Gamma(S -> g g), units alpha_s^2 c_GA^2 m_S^2/f_a^2.

    Returns the complete result and the sum of the two separately squared diagrams.
    """
    points, weights = np.polynomial.legendre.leggauss(nodes)
    width = 1 - alp_mass**2
    total = sum(
        weight / 2 * width
        * colour_singlet_distribution(alp_mass**2 + width * (point + 1) / 2, alp_mass, nodes)
        for point, weight in zip(points, weights)
    )
    return total[0], total[1] + total[2]


def main():
    random = np.random.default_rng(20261224)
    print("|M|^2 / closed form at random points: gg->ag, qg->aq, q qbar->ag")
    for _ in range(4):
        energy, fraction, cosine = random.uniform(1, 9), random.uniform(0, 0.9), random.uniform(-0.95, 0.95)
        alp_mass = energy * fraction
        p1, p2, alp, _ = two_to_two_momenta(energy, alp_mass, cosine)
        s, t, u = energy**2, dot(p1 - alp, p1 - alp), dot(p2 - alp, p2 - alp)
        closed = [
            squared_gg_to_ag(s, t, u, alp_mass**2),
            squared_qg_to_aq(s, u, t),
            squared_qqbar_to_ag(s, t, u),
        ]
        print("  ", numerical_squared_amplitudes(energy, alp_mass, cosine) / closed)

    print("\ng*(t) -> g a: diagram / closed form")
    for kind in ("transverse", "metric sum"):
        print("  ", kind, [
            round(numerical_splitting_density(4.0, z, 0.8, kind) / float(splitting_density(4.0, z, 0.8, kind)), 12)
            for z in (0.2, 0.5, 0.9)
        ])
    virtuality, alp_mass = 25.0, 0.5
    standard = codexb_splitting(virtuality, alp_mass) / (2 * np.pi * virtuality)
    print("(alpha_s/2 pi) dt/t dz P of CODEX-b:2019jve over dP/(dt dz):")
    grid, weights = np.polynomial.legendre.leggauss(20)
    minimum = alp_mass**2 / virtuality
    fractions = minimum + (1 - minimum) * (grid + 1) / 2
    average = np.sum(weights / 2 * splitting_density(virtuality, fractions, alp_mass))
    print("   metric sum:", standard / splitting_density(virtuality, 0.5, alp_mass, "metric sum"),
          " transverse, z average:", standard / average)

    print("\nS -> g g a over S -> g g, units alpha_s^2 c_GA^2 m_S^2/f_a^2: complete, separate squares")
    for alp_mass in (0.0, 0.1):
        complete, separate = colour_singlet_decay_ratio(alp_mass)
        print(f"   m_a/m_S={alp_mass}: {complete:.6e} {separate:.6e} ratio {complete / separate:.5f}")
    print("   m_a = 0: dGamma/dt over the splitting density (transverse, z integrated):")
    for virtuality in (1e-4, 1e-2, 0.1, 0.5):
        values = colour_singlet_distribution(virtuality) / splitting_probability(1.0)
        print(f"   t/m_S^2={virtuality:g}: complete {values[0]:.4f}, one diagram {values[1]:.4f}")
    print("   two gluons times splitting probability up to t = m_S^2 (transverse):",
          2 * splitting_probability(1.0))


if __name__ == "__main__":
    main()
