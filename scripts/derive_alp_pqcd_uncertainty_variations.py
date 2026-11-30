"""Evaluate separate variations of an ALP partial width in GeV.

Run the deterministic synthetic demonstration with:
    .venv/bin/python scripts/derive_alp_pqcd_uncertainty_variations.py

The demonstration is a test of bookkeeping, not a physical prediction.
Physical inputs and a validated width evaluator must be supplied separately.
"""

from dataclasses import dataclass
from collections.abc import Callable, Mapping, Sequence


UNCERTAINTY_SOURCES = (
    "distribution_amplitudes",
    "isospin_breaking",
    "renormalization_scale",
    "helicity_and_power",
    "endpoint_and_soft_overlap",
    "matching_region",
)


@dataclass(frozen=True)
class Variation:
    """A named change of physical inputs, relative to the same central input."""

    name: str
    parameters: Mapping[str, float]


@dataclass(frozen=True)
class WidthVariation:
    """Separate downward and upward variations, in GeV."""

    downward: float
    upward: float
    evaluated_widths: Mapping[str, float]


def evaluate_variations(
    width: Callable[[Mapping[str, float]], float],
    central_parameters: Mapping[str, float],
    variations: Mapping[str, Sequence[Variation]],
    cut_cross_check: Sequence[Variation],
) -> tuple[float, dict[str, WidthVariation | None]]:
    """Evaluate all one-source-at-a-time variations from a common central point.

    An absent or empty source is reported as None, never as zero. The matching
    line is unavailable unless it includes both matching-region variations and
    cut-scan variations. Scenarios must not introduce new parameter names.
    """
    unknown_sources = set(variations) - set(UNCERTAINTY_SOURCES)
    if unknown_sources:
        raise ValueError(f"Unknown uncertainty sources: {sorted(unknown_sources)}")
    central = width(dict(central_parameters))
    output = {}
    for source in UNCERTAINTY_SOURCES:
        source_variations = list(variations.get(source, ()))
        if source == "matching_region":
            if not source_variations or not cut_cross_check:
                output[source] = None
                continue
            source_variations.extend(cut_cross_check)
        if not source_variations:
            output[source] = None
            continue
        names = [scenario.name for scenario in source_variations]
        if len(names) != len(set(names)):
            raise ValueError(f"Repeated variation name for {source}")
        widths = {}
        for scenario in source_variations:
            unknown_parameters = set(scenario.parameters) - set(central_parameters)
            if unknown_parameters:
                raise ValueError(f"Unknown central parameters: {sorted(unknown_parameters)}")
            point = dict(central_parameters)
            point.update(scenario.parameters)
            widths[scenario.name] = width(point)
        output[source] = WidthVariation(
            downward=max(0.0, central - min(widths.values())),
            upward=max(0.0, max(widths.values()) - central),
            evaluated_widths=widths,
        )
    return central, output


def main():
    # Dimensionless synthetic inputs and a synthetic GeV width.
    central_parameters = {source: 1.0 for source in UNCERTAINTY_SOURCES}
    central_parameters["cut"] = 1.0
    variations = {
        source: [Variation("down", {source: 0.9}), Variation("up", {source: 1.1})]
        for source in UNCERTAINTY_SOURCES
    }
    central, results = evaluate_variations(
        lambda parameters: sum(parameters.values()), central_parameters, variations,
        [Variation("cut_down", {"cut": 0.8}), Variation("cut_up", {"cut": 1.2})],
    )
    print(f"Synthetic central width: {central:.6g} GeV")
    for source, result in results.items():
        print(f"{source}: -{result.downward:.6g} +{result.upward:.6g} GeV")


if __name__ == "__main__":
    main()
