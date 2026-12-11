#!/usr/bin/env python3
"""Enumerate physical pseudoscalar pairs, Q in units of e, S dimensionless.

Invocation: .venv/bin/python scripts/derive_two_meson_pair_inventory.py
The particle and charge conventions follow Alda:2026nrd.
"""

from itertools import combinations_with_replacement
from itertools import product

import sympy as sp


# Each entry is (electric charge, strangeness, charge-conjugate state).
MESONS = {
    r"\pi^0": (0, 0, r"\pi^0"),
    r"\pi^+": (1, 0, r"\pi^-"),
    r"\pi^-": (-1, 0, r"\pi^+"),
    r"K^+": (1, 1, r"K^-"),
    r"K^-": (-1, -1, r"K^+"),
    r"K^0": (0, 1, r"\bar K^0"),
    r"\bar K^0": (0, -1, r"K^0"),
    r"\eta": (0, 0, r"\eta"),
    r"\eta'": (0, 0, r"\eta'"),
}

# Charges of a quark state, not a quark annihilation field.
QUARKS = {
    "u": (sp.Rational(2, 3), 0),
    "d": (-sp.Rational(1, 3), 0),
    "s": (-sp.Rational(1, 3), -1),
}


def pair_creation_operators(charge, strangeness):
    """Operators O in <meson pair|O|0>, with exact Q and S selection.

    For O = bar(q_i) Gamma q_j the operator charge is Q_i-Q_j,
    because bar(q_i) creates a quark and q_j creates an antiquark.
    Dirac structures, dynamics and detailed C parity are not constrained here.
    """
    quark_operators = [
        (first, second)
        for first, second in product(QUARKS, repeat=2)
        if (QUARKS[first][0] - QUARKS[second][0] == charge
            and QUARKS[first][1] - QUARKS[second][1] == strangeness)
    ]
    return quark_operators, charge == 0 and strangeness == 0


def meson_pairs():
    """Return each unordered species pair with its additive quantum numbers."""
    return [
        (first, second, MESONS[first][0] + MESONS[second][0],
         MESONS[first][1] + MESONS[second][1],
         (MESONS[first][2], MESONS[second][2]))
        for first, second in combinations_with_replacement(MESONS, 2)
    ]


def main():
    print("Charge is measured in units of e; strangeness is dimensionless.")
    print("No isospin relation or strangeness conservation for ALP sources is assumed.")
    print("Number of unordered pairs: " + sp.latex(sp.binomial(len(MESONS) + 1, 2)))
    print("| Pair | Q/e | S | Charge-conjugate pair | Charge-compatible bachelor | Allowed quark flavours | Gluon operator |")
    print("|---|---:|---:|---|---|---|---|")
    for first, second, charge, strangeness, conjugate in meson_pairs():
        compatible = "yes" if abs(charge) <= 1 else "no"
        quark_operators, gluon_allowed = pair_creation_operators(charge, strangeness)
        flavours = ", ".join(f"$\\bar {first_flavour}{second_flavour}$" for first_flavour, second_flavour in quark_operators) or "none"
        print(f"| ${first}{second}$ | ${sp.latex(charge)}$ | ${sp.latex(strangeness)}$ | "
              f"${conjugate[0]}{conjugate[1]}$ | {compatible} | {flavours} | "
              f"{'yes' if gluon_allowed else 'no'} |")


if __name__ == "__main__":
    main()
