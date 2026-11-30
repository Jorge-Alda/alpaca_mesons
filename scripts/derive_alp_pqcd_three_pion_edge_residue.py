"""Sample the C-even charged-pion edge of the existing three-pion hard amplitude.

Run: .venv/bin/python scripts/derive_alp_pqcd_three_pion_edge_residue.py
This is an interior hard-region diagnostic, not an ALP edge model or width.
"""

import argparse

from derive_alp_pqcd_da_convolution import CHANNELS, amplitude, central_parameters


def edge_invariants(pair_fraction, pion_fraction):
    """Massless s12 and s23 divided by m_a^2, with the charged pair (23)."""
    return (1 - pair_fraction) * pion_fraction, pair_fraction


def normalized_residue(pair_fraction, pion_fraction, number_of_points):
    """Return pair_fraction * M per unit alpha_s^3 c_GA/(m_a^2 f_a).

    The unit values of m_a, alpha_s, c_GA and f_a are normalization choices,
    not physical parameter estimates. The meson inputs follow the sourced
    Alda:2026nrd fit and asymptotic distribution amplitudes.
    """
    parameters = central_parameters("asymptotic", alp_mass=1.0,
                                    number_of_points=number_of_points)
    s12, s23 = edge_invariants(pair_fraction, pion_fraction)
    value = amplitude(CHANNELS["pi0 pi+ pi-"], s12, s23, parameters)
    return pair_fraction * value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--points', type=int, default=32)
    args = parser.parse_args()
    for pair_fraction in (1e-3, 1e-4, 1e-6):
        for pion_fraction in (0.2, 0.35, 0.5, 0.65, 0.8):
            result = normalized_residue(pair_fraction, pion_fraction, args.points)
            print(f's23/ma^2={pair_fraction:g}, s12/(ma^2-s23)={pion_fraction:g}: '
                  f'{result.real:+.9g}{result.imag:+.2g}j GeV^3')
    print('Only the existing hard amplitude is sampled; no soft matching is supplied.')


if __name__ == '__main__':
    main()
