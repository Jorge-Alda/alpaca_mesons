"""Integrate a supplied parity-odd four-pseudoscalar amplitude.

Run: .venv/bin/python scripts/derive_alp_pqcd_four_body_width.py
The amplitude in the demonstration is synthetic, with all masses in GeV.
"""

from dataclasses import dataclass
from collections.abc import Callable
import numpy as np
from scipy.integrate import cubature

from implementation.alp_four_pseudoscalar import four_pseudoscalar_integrand


@dataclass(frozen=True)
class SuppliedFourPseudoscalarAmplitude:
    """A complete amplitude epsilon(p1,p2,p3,p4) times a supplied scalar.

    The scalar receives six pair invariants in the ordering (12,13,14,23,24,34)
    and must be vectorized, valid on the full phase space, and in GeV^-5.
    The complete invariant amplitude has units GeV^-1. The identical factor
    is the product of factorials for repeated final particles.
    """

    alp_mass: float
    masses: tuple[float, float, float, float]
    symmetry_factor: int
    scalar: Callable


def integrate_four_body_width(amplitude, *, relative_tolerance=1e-3,
                              absolute_tolerance=0.0, max_subdivisions=10000):
    """Return width and cubature result; require caller to inspect convergence."""
    if amplitude.alp_mass <= sum(amplitude.masses):
        return 0.0, None
    if amplitude.symmetry_factor < 1:
        raise ValueError("symmetry_factor must be at least one")
    result = cubature(four_pseudoscalar_integrand(amplitude), np.zeros(5), np.ones(5),
                      rule="genz-malik", rtol=relative_tolerance, atol=absolute_tolerance,
                      max_subdivisions=max_subdivisions)
    return float(result.estimate), result


def main():
    amplitude = SuppliedFourPseudoscalarAmplitude(
        1.0, (0.0, 0.0, 0.0, 0.0), 1,
        lambda invariants: np.ones(invariants.shape[:-1]),
    )
    width, result = integrate_four_body_width(amplitude, relative_tolerance=1e-3)
    print(f"Synthetic four-body width: {width:.8g} GeV; cubature {result.status}")
    print("No matched ALP pQCD amplitude is supplied by this demonstration.")


if __name__ == "__main__":
    main()
