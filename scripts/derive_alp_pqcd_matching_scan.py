"""Assess supplied ALP matching samples and join supplied amplitudes or widths.

Run: .venv/bin/python scripts/derive_alp_pqcd_matching_scan.py
The demonstration uses synthetic inputs only; masses and widths are in GeV.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class MatchingSample:
    """One supplied mass point; unavailable quantities are None.

    Width bands are ordered (lower, upper) in GeV. The strong-coupling maximum
    and the fraction of the integral above alpha_s=0.7 refer to the hard
    region of the Dalitz integral. minimum_pair_invariant is in GeV^2.
    """

    alp_mass: float
    low_energy_valid: bool | None
    low_energy_width_band: tuple[float, float] | None
    hard_width_band: tuple[float, float] | None
    minimum_pair_invariant: float | None
    largest_alpha_s: float | None
    large_alpha_s_fraction: float | None


def assess_sample(sample: MatchingSample, separation_scale: float) -> str:
    """Return overlap, no_overlap, or unavailable for one supplied point.

    separation_scale is the supplied lower bound for hard pair invariants in
    GeV^2, motivated but not fixed for ALP decays by Krankl:2015fha.
    """
    fields = (sample.low_energy_valid, sample.low_energy_width_band,
              sample.hard_width_band, sample.minimum_pair_invariant,
              sample.largest_alpha_s, sample.large_alpha_s_fraction)
    if any(value is None for value in fields):
        return "unavailable"
    low_min, low_max = sample.low_energy_width_band
    hard_min, hard_max = sample.hard_width_band
    if low_min > low_max or hard_min > hard_max:
        raise ValueError("Width-band endpoints must be ordered")
    if not 0 <= sample.large_alpha_s_fraction <= 1:
        raise ValueError("Fraction of the integral must lie between zero and one")
    valid_hard_region = (sample.minimum_pair_invariant >= separation_scale
                         and sample.largest_alpha_s < 1
                         and sample.large_alpha_s_fraction < 0.5)
    bands_overlap = max(low_min, hard_min) <= min(low_max, hard_max)
    return "overlap" if sample.low_energy_valid and valid_hard_region and bands_overlap else "no_overlap"


def scan_matching(samples, separation_scale):
    """Return sorted point classifications and the lowest tested overlap.

    A lowest tested mass is not a continuous threshold; finer scans and a
    justified interpolation are needed to locate a threshold between points.
    """
    classified = [(sample.alp_mass, assess_sample(sample, separation_scale))
                  for sample in sorted(samples, key=lambda point: point.alp_mass)]
    overlap = [mass for mass, status in classified if status == "overlap"]
    return classified, min(overlap) if overlap else None


def join_amplitudes(low_energy, hard, hard_weight):
    """Blend complex amplitudes at a caller-supplied weight in [0,1]."""
    if not 0 <= hard_weight <= 1:
        raise ValueError("hard_weight must lie between zero and one")
    return (1 - hard_weight) * low_energy + hard_weight * hard


def join_widths(low_energy, hard, hard_weight):
    """Blend supplied widths at the same caller-supplied weight."""
    return join_amplitudes(low_energy, hard, hard_weight)


def main():
    # Synthetic inputs demonstrate the scan; they are not physical values.
    sample = MatchingSample(10.0, True, (1.0, 2.0), (1.5, 2.5), 10.0, 0.4, 0.2)
    classifications, lowest = scan_matching([sample], separation_scale=8.0)
    print(f"Synthetic matching scan: {classifications}; lowest tested overlap: {lowest} GeV")


if __name__ == "__main__":
    main()
