---
title: Outcome of the joint vector fit with the light-quark mass split x_u != x_d (task 5.2, first run not converged; restart pending)
status: numerical
created: 2026-11-17
updated: 2026-11-17
bibtex_keys: [Alda:2026nrd, ParticleDataGroup:2024cfk, BaBar:2007ceh]
provenance: numerical-computation
---

# Outcome of the joint vector fit with the light-quark mass split $x_u\ne x_d$

This record holds the result of task 5.2 of `extend-joint-vector-model-diagnostics`. The joint likelihood has the [light-quark mass split option](joint-vector-isospin-quark-mass-split-likelihood-option.md) switched on and is refitted with the starts, bounds and gates fixed in the [fit plan](joint-vector-isospin-quark-mass-split-fit-plan.md). Conventions of Alda:2026nrd [@Alda:2026nrd]; data are the PDG rows [@ParticleDataGroup:2024cfk] and BaBar $KK\pi$ [@BaBar:2007ceh] of the baseline likelihood.

**Status: the first run did not converge, so no run was accepted and the criterion was not evaluated on an accepted endpoint. A restart is pending** (fit plan, "Restart"). Task 5.2 is not complete.

## First run (numerical)

- Ledger: `data/vector_sector/joint_vector_isospin_quark_mass_split_fit.json`. Parts are in `...fit.json.parts/` and the log is `...fit.log`. The command is the one of the fit plan, with four workers; it took $5296$ s of wall time.
- All four runs stopped with "The maximum number of function evaluations is exceeded." at `nfev` $=5000$ (`njev` $4766$–$4856$). The final optimality is $1.02$–$1.50$, no bound is active, and no near-singular direction was found. Since the optimizer did not succeed, the quadrature ladder was not evaluated, and **no run was accepted**. No run is selected.

| run (start) | $\chi^2(4,128,128)$ | fit-order $\chi^2$ | optimality | scaled distance to best baseline endpoint |
|---|---|---|---|---|
| `from_basin_probes__even_shared_widths` | 255.512 | 255.449 | 1.50 | 60.63 |
| `from_basin_probes__babar` | **255.498** | 255.436 | 1.11 | 62.36 |
| `from_continuation_4128128__stored_negative_c4` | 255.499 | 255.437 | 1.12 | 62.32 |
| `from_basin_probes__odd` | 255.501 | 255.439 | 1.02 | 62.04 |

- **Scaled distances.** Each run moved about $61$ scaled units from its start and ended $60.6$–$62.4$ scaled units from the best baseline endpoint. The four endpoints lie close to each other: pairwise scaled distances $0.08$–$3.07$ (computed with the 32 optimizer scales from the ledger endpoints). The largest coordinate shift is in the $\eta'$ total-width pull, $3.7$ baseline local errors.
- **Best run** `from_basin_probes__babar`: $\chi^2=255.498$ for 43 dof, total nominal $p=5.4\times10^{-32}$. The baseline has $\chi^2=225.727$. Block $\chi^2$ at $(4,128,128)$, with nominal $p$ using the row count as dof:

| block (rows) | baseline | best run | nominal $p$ |
|---|---|---|---|
| odd (12) | 35.18 | 38.97 | $1.1\times10^{-4}$ |
| masses and leptonic widths (7) | 12.93 | 21.00 | $3.8\times10^{-3}$ |
| shared widths (7) | 106.84 | 120.72 | $5.4\times10^{-23}$ |
| $\phi\to K\bar K$ (2) | 17.88 | 18.91 | $7.8\times10^{-5}$ |
| BaBar (45) | 52.83 | 55.77 | $0.13$ |
| normalization constraints (2) | 0.06 | 0.13 | $0.94$ |

- **Failing blocks** (nominal $p<10^{-3}$), the same in all four runs: odd, $\phi\to K\bar K$, shared widths.
- The $\eta'\to\omega\gamma$ row has pull $-0.86$ at all four endpoints (from the stored $(4,128,128)$ residuals). At the fixed starting coordinates it was $-15.68$ (fit plan, dry run).

These numbers belong to unconverged endpoints and are not a fit result. The $\Delta\chi^2=+29.8$ against the baseline is not a measured effect of the option.

## Restart (pending)

The lead agent chose to restart from the endpoint of `from_basin_probes__babar` with a larger evaluation cap. The start, cap, command, run-time estimate and refusal rules are given in the fit plan, "Restart". The acceptance rule and the criterion are unchanged. The restart ledger will be `data/vector_sector/joint_vector_isospin_quark_mass_split_restart.json`.

## Criterion

At $(4,128,128)$, with 43 nominal dof: total nominal $p>0.01$ and no block with nominal $p<10^{-3}$ (row count as block dof), as in [joint-vector-fit-adequacy-assessment-method.md](joint-vector-fit-adequacy-assessment-method.md).

## Expectation stated before the run (assumption, not a result)

The criterion is not expected to be met. The $\phi\to K\bar K$ block cannot improve at first order in $x_u-x_d$ ([5.1 record](joint-vector-rho-omega-mixing-and-phi-channel-split.md)). The shared-width rows do not depend on the option at fixed coordinates (fit plan, "Expected outcome").
