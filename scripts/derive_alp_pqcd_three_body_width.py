"""Integrate a supplied three-body ALP amplitude over physical phase space.

Run: .venv/bin/python scripts/derive_alp_pqcd_three_body_width.py
The demonstration amplitude is synthetic and is not an ALP prediction.
All masses are in GeV, invariants in GeV^2, and the returned width in GeV.
"""

import math
from dataclasses import dataclass
from collections.abc import Callable

from implementation.three_meson_width import _integrate_one_dimension, _s23_bounds


@dataclass(frozen=True)
class PairEdgeInput:
    """Supplied ALP-to-bachelor/pair amplitude and sourced pair form factor."""

    pair_amplitude: Callable | None
    form_factor: Callable | None
    form_factor_bibtex_key: str | None


def unavailable_pairs(pair_inputs: dict[tuple[int, int], PairEdgeInput]) -> dict[tuple[int, int], tuple[str, ...]]:
    """List missing inputs for each of the three ordered-meson pairs.

    A source for the form factor is required independently of the callable.
    This inventory does not establish validity or resolve overlapping edges.
    """
    missing_pairs = {}
    for pair in ((0, 1), (0, 2), (1, 2)):
        supplied = pair_inputs.get(pair)
        missing = []
        if supplied is None or supplied.pair_amplitude is None:
            missing.append("ALP-to-bachelor/pair amplitude")
        if supplied is None or supplied.form_factor is None:
            missing.append("timelike form factor")
        if supplied is None or not supplied.form_factor_bibtex_key:
            missing.append("form-factor source")
        if missing:
            missing_pairs[pair] = tuple(missing)
    return missing_pairs


def integrate_three_body_width(
    alp_mass: float,
    meson_masses: tuple[float, float, float],
    amplitude: Callable[[float, float], complex],
    identical_factor: int = 1,
) -> float:
    """Integrate the complete amplitude using repository Dalitz conventions.

    The amplitude must be valid on the full physical Dalitz plane, including
    all low-invariant-mass regions. This integrator does not perform matching
    and does not turn a divergent hard-scattering amplitude into a prediction.
    """
    if alp_mass <= sum(meson_masses):
        return 0.0
    if identical_factor < 1:
        raise ValueError("identical_factor must be at least one")
    first_mass, second_mass, third_mass = meson_masses
    mass_squared = alp_mass**2
    lower = (first_mass + second_mass)**2
    upper = (alp_mass - third_mass)**2

    def integrate_second_invariant(first_invariant):
        low, high = _s23_bounds(first_invariant, mass_squared, *meson_masses)
        return _integrate_one_dimension(
            lambda second_invariant: abs(amplitude(first_invariant, second_invariant))**2,
            low, high,
        )

    integral = _integrate_one_dimension(integrate_second_invariant, lower, upper)
    return integral / (256 * math.pi**3 * alp_mass**3 * identical_factor)


def integrate_classified_widths(alp_mass, meson_masses, amplitude, classify, labels,
                                identical_factor=1):
    """Integrate a complete amplitude separately over caller-defined regions.

    The classifier must return exactly one supplied label at every point.
    Region definitions and any overlap treatment remain the caller's input.
    """
    labels = tuple(labels)
    if not labels or len(labels) != len(set(labels)):
        raise ValueError("Region labels must be nonempty and distinct")
    def region_amplitude(first_invariant, second_invariant, selected_label):
        label = classify(first_invariant, second_invariant)
        if label not in labels:
            raise ValueError(f"Unrecognized region label: {label}")
        if label != selected_label:
            return 0.0
        return amplitude(first_invariant, second_invariant)

    widths = {
        label: integrate_three_body_width(
            alp_mass, meson_masses,
            lambda first, second, selected=label: region_amplitude(first, second, selected),
            identical_factor,
        ) for label in labels
    }
    total = sum(widths.values())
    fractions = {label: width / total for label, width in widths.items()} if total else None
    return widths, fractions


def main():
    synthetic_width = integrate_three_body_width(1.0, (0.0, 0.0, 0.0), lambda _s12, _s23: 1.0)
    print(f"Synthetic massless constant-amplitude width: {synthetic_width:.12g} GeV")
    print("No hard/edge model or physical input is supplied by this demonstration.")


if __name__ == "__main__":
    main()
