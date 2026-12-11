---
title: Joint vector fit with the light-quark mass split x_u != x_d (starts, bounds, gates and dry run)
status: numerical
created: 2026-11-17
updated: 2026-11-18
bibtex_keys: [Alda:2026nrd, ParticleDataGroup:2024cfk, BaBar:2007ceh]
provenance: numerical-computation
---

# Joint vector fit with the light-quark mass split $x_u\ne x_d$: starts, bounds, gates and dry run

This record fixes the starts, bounds, quadrature, gates, degrees of freedom and adequacy criterion of the refit of task 5.2 of `extend-joint-vector-model-diagnostics`, **before any optimizer call**. The only numbers below come from a dry run: residual evaluations at the four starts and one Jacobian at the best one. No fit, refit or scan has been run. The result will be recorded in the [outcome record](joint-vector-isospin-quark-mass-split-fit-outcome.md).

Driver: [`scripts/fit_joint_vector_isospin_quark_mass_split.py`](../../../scripts/fit_joint_vector_isospin_quark_mass_split.py); likelihood option: [joint-vector-isospin-quark-mass-split-likelihood-option.md](joint-vector-isospin-quark-mass-split-likelihood-option.md); driver tests: [`scripts/test_fit_joint_vector_isospin_quark_mass_split.py`](../../../scripts/test_fit_joint_vector_isospin_quark_mass_split.py).

## Conventions and units

Conventions of Alda:2026nrd and of the baseline likelihood [@Alda:2026nrd]. GeV, nb; $x_q$ in GeV$^2$; residuals, $\chi^2$ and scaled distances dimensionless.

## Inputs

- Likelihood option `IsospinQuarkMassSplitLikelihood(isospin_quark_mass_split=True)`: [option record](joint-vector-isospin-quark-mass-split-likelihood-option.md); physics input: [5.1 record](joint-vector-rho-omega-mixing-and-phi-channel-split.md).
- Accepted endpoints of alp-uzh.6 and the 32 fixed optimizer scales: [joint-vector-fit-endpoint-comparison.md](joint-vector-fit-endpoint-comparison.md), [joint-vector-fit-multistart-results.md](joint-vector-fit-multistart-results.md).
- Baseline $(4,128,128)$ $\chi^2=225.727$ for 43 dof, local errors and the adequacy criterion: [joint-vector-fit-adequacy-assessment-method.md](joint-vector-fit-adequacy-assessment-method.md), [joint-vector-fit-goodness-of-fit.md](joint-vector-fit-goodness-of-fit.md).
- Refit gates and ledger format: [joint-vector-block-exclusion-and-variation-refits.md](joint-vector-block-exclusion-and-variation-refits.md); template of task 4.2: [joint-vector-double-trace-singlet-source-fit-plan.md](joint-vector-double-trace-singlet-source-fit-plan.md); 4.2 timings: [joint-vector-double-trace-singlet-source-fit-outcome.md](joint-vector-double-trace-singlet-source-fit-outcome.md).

## Coordinates, bounds and degrees of freedom

- **No new coordinate** (scope decision of the lead agent; 5.1 "Consequence for task 5.2"). The 32 baseline coordinates with their baseline bounds, checked by the driver against `parameter_bounds` of the baseline.
- 75 residual rows. Nominal degrees of freedom $75-32=43$, the baseline count. Per-block $p$-values use the row count as degrees of freedom (assumption, as in alp-uzh.6).
- The $r_2-r_3$ direction of the [isospin-breaking $VPP$ option](joint-vector-isospin-breaking-vpp-likelihood-option.md) is not part of this option.

## Starting points

| start | coordinates |
|---|---|
| `from_basin_probes__even_shared_widths` | accepted endpoint `basin_probes/even_shared_widths` (best) |
| `from_basin_probes__babar` | accepted endpoint `basin_probes/babar` |
| `from_continuation_4128128__stored_negative_c4` | accepted endpoint `continuation_4128128/stored_negative_c4` |
| `from_basin_probes__odd` | accepted endpoint `basin_probes/odd` |

Only the accepted alp-uzh.6 minima are used; there is no other start and no control run, because the option has no coefficient that could be set to its baseline value (the option off is bitwise the baseline, tested).

## Method (gates, identical to the alp-uzh.6 and 4.2 refits)

1. Source-hash gate (the accepted-endpoint ledgers and every file hashed in `data/vector_sector/joint_vector_sensitivity_variations.json` unchanged).
2. Ledger with options, spurion, names, bounds, starts, scales, gates and hashes written (state `prepared`) before any optimizer call.
3. scipy `least_squares` (trf, `max_nfev=5000`, `ftol=1e-8`, `xtol=1e-9`, `gtol=1e-7`) at quadrature $(2,16,16)$ with four-bin blocks, the 32 optimizer scales of the endpoint comparison; status, message, `nfev`, `njev`, optimality, active bounds and near-singular directions recorded; failed runs kept; per-run checkpoints (`refit_joint_vector_sensitivity.refit`).
4. Re-evaluation at $(4,128,128)$ for reporting: $\chi^2$, dof, nominal $p$, block $\chi^2$, row pulls; mixing quantities at the endpoint.
5. Local errors $\sqrt{\mathrm{diag}((J^TJ)^{-1})}$ from the $(4,128,128)$ Jacobian (linearized, not profile intervals).
6. Quadrature ladder of the endpoint comparison from $(2,64,64)$ (certification orders energy $2,4$; pair and angle $64,128$). A run is accepted when the optimizer succeeds and the ladder is certified.
7. Selected run: lowest $(4,128,128)$ $\chi^2$ among accepted runs.
8. **Adequacy criterion**: total nominal $p>0.01$ and no block with nominal $p<10^{-3}$, at $(4,128,128)$, with 43 dof.

## Command (to be run by the user)

```bash
.venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --output data/vector_sector/joint_vector_isospin_quark_mass_split_fit.json --workers 4 > data/vector_sector/joint_vector_isospin_quark_mass_split_fit.log 2>&1
```

Per-run parts and checkpoints go to `data/vector_sector/joint_vector_isospin_quark_mass_split_fit.json.parts/`; an interrupted run resumes from its checkpoint when the command is repeated.

**Runtime estimate.** One residual plus Jacobian evaluation costs the same as the baseline within $4\%$ ($0.046$ s and $0.81$ s at $(2,16,16)$, against $0.045$ s and $0.78$ s). The 4.2 runs from the accepted endpoints needed $1826$–$2349$ evaluations, $1600$–$2200$ s of refit and about $250$ s of ladder each. With four workers (one run per worker) this gives about $35$–$45$ min; if a run reaches the $5000$-evaluation cap, about $80$ min. With two workers, about twice as long.

## Dry-run result (starting points only, not a fit)

Command `.venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --dry-run`, run 2026-11-17, $4.2$ s wall time. Orders $(2,16,16)$, four-bin blocks; 75 rows, 32 Jacobian columns, residuals and Jacobian finite; source-hash gate passed; option off equals the baseline residual bitwise; no optimizer called.

| block (rows) | baseline at best | option on, best | `basin_probes/babar` | `stored_negative_c4` | `basin_probes/odd` |
|---|---|---|---|---|---|
| odd (12) | 35.18 | 283.71 | 283.08 | 282.90 | 283.00 |
| masses and leptonic widths (7) | 12.93 | 27.86 | 27.86 | 27.86 | 27.86 |
| shared widths (7) | 106.84 | 106.84 | 106.84 | 106.84 | 106.84 |
| $\phi\to K\bar K$ (2) | 17.88 | 19.62 | 19.63 | 19.63 | 19.63 |
| BaBar (45) | 52.77 | 53.44 | 53.49 | 53.51 | 53.50 |
| normalization constraints (2) | 0.06 | 0.06 | 0.06 | 0.06 | 0.06 |
| total | 225.67 | 491.54 | 490.96 | 490.81 | 490.89 |

Rows that move most at the best endpoint (pull, baseline $\to$ option): $\eta'\to\omega\gamma$ $-0.72\to-15.68$; $\Gamma(\omega\to e^+e^-)$ $-1.12\to3.25$; $\Gamma(\rho\to e^+e^-)$ $0.01\to2.35$; $\eta'\to\gamma\gamma$ $2.46\to1.12$; $\eta\to\gamma\gamma$ $-1.59\to-2.34$. These are changes at fixed coordinates: the $z_V$ residue shift raises $R_\omega$ by $8\%$, and the $\eta'\to\omega\gamma$ amplitude is sensitive to the $\omega$ part of the photon–vector response. At the minimum $F_V$, $z_V$ and the odd coefficients readjust; the dry run says nothing about the minimum.

## Restart (prepared 2026-11-17; not run)

The first run did not converge: all four runs stopped at the $5000$-evaluation cap ([outcome record](joint-vector-isospin-quark-mass-split-fit-outcome.md)). The lead agent chose to continue the best of them with a larger cap. The driver option `--restart-from` follows the pattern of the [3.2 restart option](joint-vector-isospin-breaking-vpp-restart-option.md).

- **Start.** The run of the first-run ledger with the lowest $(4,128,128)$ $\chi^2$ among finished runs with a valid high-order evaluation, accepted or not: run 1, `from_basin_probes__babar`, $\chi^2(4,128,128)=255.498$, fit-order $\chi^2=255.4364$. Its 32-coordinate endpoint is read from the ledger, not typed in. The ledger path and SHA-256, the run index and name, its $\chi^2$, message, `nfev` and optimality are stored in the start definition. Single start; no other start.
- **Refusal rules.** The driver refuses to start if:
  - the ledger is not a ledger of this study (study name, model options, coordinate names, bounds or optimizer scales differ);
  - the restart ledger gate fails. The source-hash gate of the plan must pass with the reference-ledger hash recorded in the ledger. Every input file hashed in the ledger must be unchanged. Every Python source hashed in the ledger must be unchanged, except the driver itself (choice: the driver gained the restart mode; it does not enter the residual). A changed driver is listed in `changed_exempt_sources`;
  - the endpoint is outside the bounds, or the residual is nonfinite or the penalty value;
  - the recomputed $(2,16,16)$ $\chi^2$ at the endpoint differs from the stored fit-order $\chi^2$ by more than $10^{-9}$ (relative). This checks that the likelihood is the one that produced the ledger;
  - the output equals the input ledger. The default output in restart mode is `data/vector_sector/joint_vector_isospin_quark_mass_split_restart.json`.
- **Cap.** `--max-nfev N` replaces `max_nfev` (default $5000$, unchanged). `--ftol`, `--xtol`, `--gtol` keep the plan values unless given. The settings are written to the ledger (`optimizer_settings`) and to every run. The restart has a fresh evaluation budget and its own checkpoint in `..._restart.json.parts/`. The capped checkpoints of the first run are never read: they lie in another directory, and their start differs.
- **Unchanged.** Bounds, quadrature $(2,16,16)$ with four-bin blocks, optimizer scales, the $(4,128,128)$ evaluation, local errors, the quadrature ladder, the acceptance rule (optimizer success and certified ladder), the selection rule and the adequacy criterion are those of the Method section. Nothing is relaxed. A capped restart is not accepted.
- **Added logging, all runs (first-run mode included).** The 12 odd rows at the endpoint (label, unit, observed value, uncertainty, prediction, pull, and the stored $(4,128,128)$ residual row for comparison) are written as `odd_rows`. They are computed after all gates and change no residual.

```bash
.venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --restart-from data/vector_sector/joint_vector_isospin_quark_mass_split_fit.json --max-nfev 20000 --output data/vector_sector/joint_vector_isospin_quark_mass_split_restart.json > data/vector_sector/joint_vector_isospin_quark_mass_split_restart.log 2>&1
```

The single start runs in the driver process, so `--workers` has no effect in restart mode.

**Cap choice and run time (estimate).** In the first run, $5000$ evaluations took $4911$–$4996$ s of refit per run, about $1.0$ s per evaluation with four runs in parallel. Almost every step needed a Jacobian (`njev` $4766$–$4856$). The four endpoints lie within $3.1$ scaled units of each other and differ by $0.014$ in $\chi^2$, so the optimizer moves slowly along a shallow direction. When it will stop cannot be predicted. With `--max-nfev 20000` the refit takes at most about $5.5$ h. The $(4,128,128)$ evaluation and local errors take about $5$ min (first run: $300$–$350$ s). The quadrature ladder, run only after optimizer success, took $250$ s in the 3.2 restart and up to $47$ min in the alp-uzh.6 refits. Total: at most about $6.5$ h. The checkpoint is written at every iteration, and the command resumes after an interruption. If the cap is reached again, the restart ledger can itself be given to `--restart-from`.

**Restart dry run** (no optimizer), 2026-11-17, $3.7$ s wall time. The command is the one above with `--dry-run`, printing to the terminal. The source-hash gate passed (42 reference files). The restart ledger gate passed: 12 input files and 39 sources checked, and the only changed source is the exempt driver. The recomputed fit-order $\chi^2$ is $255.43638365338168$, equal to the stored value (relative difference $0$). The residual and Jacobian ($75\times32$) are finite. $\chi^2$ per block at $(2,16,16)$, 43 dof:

| block (rows) | $\chi^2$ |
|---|---|
| odd (12) | 38.965 |
| masses and leptonic widths (7) | 21.000 |
| shared widths (7) | 120.724 |
| $\phi\to K\bar K$ (2) | 18.913 |
| BaBar (45) | 55.704 |
| normalization constraints (2) | 0.130 |
| total | 255.436 |

At the restart start, $\mathcal B(\eta'\to\omega\gamma)$ is predicted as $0.02440$ against $0.0250\pm0.0007$ (pull $-0.86$). The largest odd pulls are $\Gamma(\eta'\to\gamma\gamma)$ $+3.00$, $\mathcal B(K^{*0}\to K^0\gamma)$ $+2.80$, $\mathcal B(\rho^0\to\eta\gamma)$ $-2.18$ and $\Gamma(\eta\to\gamma\gamma)$ $-2.18$.

## Second restart (prepared 2026-11-18; not run)

The restart above also stopped at its cap ($20000$ evaluations), not accepted. Its ledger is `data/vector_sector/joint_vector_isospin_quark_mass_split_restart.json`.

**Start.** The best (only) run of the restart ledger, run 0 `restart_from_basin_probes__babar`: $\chi^2(4,128,128)=252.876$, fit-order $\chi^2=252.8889$, optimality $26.5$, ledger SHA-256 `2b2d57d6…`. The driver reads the endpoint from the ledger with the same rules as the first restart (`--restart-from` accepts a restart ledger; study, model options, names, bounds and scales are the same, so the same refusal rules apply). With the restart ledger as input, the default output would be the input ledger itself, so it is refused and `--output` must be given.

**Diagnosis of the slow progress** (from the two ledgers and the scipy 1.18.1 trf code; no new evaluation):

1. In trf, a Jacobian is computed only after an accepted step (a step that lowers $\chi^2$); a rejected trial point costs one residual evaluation and no Jacobian. Hence `nfev` $-$ `njev` counts rejected trial points: $20000-19595=405$, i.e. $98\%$ of the trial steps were accepted. The near equality of `nfev` and `njev` means that **steps are almost never rejected**, not that the Jacobian is recomputed for rejected steps. The first run shows the same pattern (`njev` $4766$–$4856$ of $5000$), as does the 3.2 tight restart ($4905$ of $5000$).
2. The accepted steps are short and the decrease per step is small: the fit-order $\chi^2$ fell from $255.436$ to $252.889$, i.e. $1.3\times10^{-4}$ per accepted step on average, while the endpoint moved by $59.5$ in units of the fixed optimizer scales (at least $3\times10^{-3}$ per step). Most of the displacement lies in the odd-sector couplings: $g_1+2g_2-g_3$ ($-40.5$ scale units), $g_2$ ($-28.9$), $d_1$ ($+13.7$), $g_TD_T$ ($-13.4$), $g_TC_T$ ($+12.5$). Each of the four first-run endpoints had also moved by about $61$ scale units from its start, with $\chi^2$ within $0.013$ of one another. The direction of motion changed between the first run and the restart (cosine $0.46$).
3. The optimizer therefore follows a long, curved and nearly flat valley of $\chi^2$, along a correlated combination of the odd couplings. At the restart endpoint the $(4,128,128)$ local errors of these couplings are $12$–$155$ times their fixed scales (for example $0.61$ against $0.0041$ for $g_1+2g_2-g_3$). The optimality grew from $1.1$ to $26.5$ while $\chi^2$ decreased. The $\chi^2$ is large ($253$ for 75 rows), so the Gauss–Newton model $J^TJ$ of trf omits a sizeable second-derivative term; the trf method then converges slowly along such a valley. No bound is active, no near-singular direction is found (smallest relative singular value $6.9\times10^{-4}$).
4. Tolerances are not the cause. The ftol test needs a single step with a decrease below $10^{-8}$ of the cost ($\Delta\chi^2<2.5\times10^{-6}$) and a ratio of actual to predicted decrease above $0.25$; the gtol test (absolute, $10^{-7}$) is not reachable with the forward-difference columns of the model Jacobian. Loosening ftol would stop the optimizer on one short step in the middle of the valley, and the result would not be a minimum. Tightening (3.2: $10^{-12}/10^{-10}$) only lengthens the run.
5. Not established: the per-iteration history. The checkpoint keeps only the last point, so the ledgers cannot show whether the steps are limited by the trust region or are full Gauss–Newton steps. The driver now writes a per-iteration trace (below), which will answer this.

**Driver options added** (restart and first-run modes; defaults unchanged):
- `--x-scale {fixed,jac}`: `fixed` (default) passes the 32 fixed optimizer scales as `x_scale`; `jac` uses scipy's scaling by the Jacobian column norms, updated after every accepted step.
- `--jacobian {model,2-point,3-point}`: `model` (default) is the model Jacobian (exact odd and BaBar derivatives, forward differences otherwise); `2-point`/`3-point` are scipy finite differences of the residual.
- `--diff-step H`: scipy `diff_step`, allowed only with `--jacobian 2-point` or `3-point`. With the model Jacobian scipy would ignore it, so the driver refuses it.
- `--ftol`, `--xtol`, `--gtol`, `--max-nfev` as before.
- All eight settings (`method`, `max_nfev`, `ftol`, `xtol`, `gtol`, `x_scale`, `jacobian`, `diff_step`) are written to the ledger (`optimizer_settings`) and to every run. A finished part written before this change, without the three new keys, counts as having the default values.
- The optimizer call moved from `refit_joint_vector_sensitivity.refit` into the driver (`refit`), with the same record keys. With the default settings it passes the same arguments to `least_squares` (tested), so the default fit and the first restart are unchanged. The likelihood sources are not touched, so the restart ledger gate still passes, with the driver as the only (exempt) changed source.
- Logging only: every run appends one line per optimizer iteration to `OUTPUT.parts/NAME.trace.jsonl` (cumulative `nfev`, trial points of the iteration, fit-order $\chi^2$, step length in the fixed scales, seconds). It changes no residual and no step.

**Settings chosen.** `--x-scale jac`; tolerances and Jacobian unchanged ($10^{-8}$, $10^{-9}$, $10^{-7}$; model Jacobian); `--max-nfev 20000`. Reasons:
- The only least_squares setting that changes the steps along the valley without changing the problem is the shape of the trust region (`x_scale`). The fixed scales were set at the alp-uzh.6 endpoints, far from this point (59.5 scale units). With `jac` the shape follows the local column norms.
- The Jacobian is not suspected: $98\%$ of the trial steps lower $\chi^2$, so the linear model predicts the sign of the change reliably. `3-point` would cost about $64$ residual evaluations per Jacobian and is not supported by the evidence.
- Tolerances: see item 4 of the diagnosis.

**Expected effect (an assumption, not a result).** At the start the condition number of the Jacobian is $1453$ with the fixed scales and $1195$ with column-norm scaling, and the column norms in the fixed scales span a factor $18.8$ (restart dry run). So `jac` changes the trust-region shape only moderately, and no diagonal scaling can align the trust region with a valley along a correlated combination of couplings. If the trace shows full Gauss–Newton steps (trust region inactive), the scaling has no effect at all. **Convergence within the cap is therefore not expected with confidence.** The trace allows the user to compare, after about one hour, the $\chi^2$ decrease per iteration with the $1.3\times10^{-4}$ of the first restart and to stop the run early; the checkpoint allows the run to resume. If no improvement is seen, a change of optimizer (one that uses second-derivative information of $\chi^2$ beyond $J^TJ$) is a decision for the lead agent, not a setting.

**Expected run time.** The restart took $15736$ s for $20000$ evaluations in one process, $0.79$ s per evaluation (a residual, plus a Jacobian after each accepted step). `x_scale` does not change the cost of an evaluation, so the cap is reached after about $4.4$ h. The $(4,128,128)$ evaluation and local errors took $110$ s in the restart. The quadrature ladder runs only after optimizer success: $250$ s in the 3.2 restart, up to $47$ min in alp-uzh.6. Total at most about $5.3$ h.

```bash
.venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --restart-from data/vector_sector/joint_vector_isospin_quark_mass_split_restart.json --output data/vector_sector/joint_vector_isospin_quark_mass_split_restart_2.json --x-scale jac --max-nfev 20000 > data/vector_sector/joint_vector_isospin_quark_mass_split_restart_2.log 2>&1
```

Trace during the run: `data/vector_sector/joint_vector_isospin_quark_mass_split_restart_2.json.parts/restart_restart_from_basin_probes__babar.trace.jsonl`.

**Second-restart dry run** (no optimizer), 2026-11-18, $2.5$ s wall time; the command above with `--dry-run`. Settings recorded: trf, `max_nfev` $20000$, `ftol` $10^{-8}$, `xtol` $10^{-9}$, `gtol` $10^{-7}$, `x_scale` `jac`, `jacobian` `model`, `diff_step` none. Source-hash gate passed (42 reference files). Restart ledger gate passed: 12 input files and 39 sources checked; the only changed source is the exempt driver. The recomputed fit-order $\chi^2$ is $252.8889356459834$, equal to the stored value (relative difference $0$). Residual and Jacobian ($75\times32$) finite; the output file does not exist yet. $\chi^2$ per block at $(2,16,16)$, 43 dof:

| block (rows) | $\chi^2$ |
|---|---|
| odd (12) | 30.289 |
| masses and leptonic widths (7) | 20.364 |
| shared widths (7) | 116.646 |
| $\phi\to K\bar K$ (2) | 18.870 |
| BaBar (45) | 66.459 |
| normalization constraints (2) | 0.261 |
| total | 252.889 |

The largest odd pulls are $\Gamma(\eta'\to\gamma\gamma)$ $+2.67$, $\mathcal B(K^{*0}\to K^0\gamma)$ $+2.55$, $\Gamma(\eta\to\gamma\gamma)$ $-1.79$ and $\mathcal B(\rho^0\to\eta\gamma)$ $-1.66$. Even a converged endpoint is unlikely to change the adequacy verdict: the shared-width block ($116.6$ for 7 rows) did not improve along the valley.

## Expected outcome (stated before the run)

- **$\phi\to K\bar K$**: no improvement expected. First-order isospin breaking moves only the charged/neutral ratio, by $+0.5\%$ against the preferred $-4$ to $-6\%$, and raises the block from $17.88$ to $19.62$ at fixed coordinates ([5.1 record](joint-vector-rho-omega-mixing-and-phi-channel-split.md), Steps 4–5). The residual lies mainly in the channel sum, which the option cannot change.
- **Shared widths**: the seven rows do not depend on the option at fixed coordinates (bitwise unchanged), so the worst baseline block ($\chi^2=106.8$, $p\sim10^{-19}$) can move only through readjustment of the other coordinates. In task 4.2 such readjustment moved it by $2$.
- **Odd block**: the $\rho^0\to\eta\gamma$ tension (pull $-3.27$) is not addressed by the mixing (5.1 Step 6).
- Hence the criterion is **not expected to be met**. The refit tests whether the residue shifts and mixing, absorbed by the existing coordinates, change the total $\chi^2$ at all; with no added coordinate, any $\Delta\chi^2$ is a model change at fixed dof.

## Verification

Driver tests, `scripts.test_fit_joint_vector_isospin_quark_mass_split`: 6 tests, run 2026-11-17, pass (orders $(1,3,4)$; optimizer replaced by a function that fails the test): four starts on the four accepted endpoints, best first; model check and 43 dof, option off refused; selection rule; prepared-ledger schema, baseline bounds and scales, JSON round trip; a failed refit is kept as not accepted; the dry run never calls the optimizer and its block $\chi^2$ sum to the total.

Restart mode (13 more tests, 19 in total, run 2026-11-17, all pass; the optimizer is never called):
- Default mode unchanged: without options, the output is the first-run ledger, and the optimizer settings equal the plan settings (same keys and order). A default run passes the accepted endpoint and these settings to the refit.
- Option parsing: `--max-nfev 0` and non-integers are refused. The default restart output is used, and an output equal to the input ledger is refused (relative and absolute paths).
- Restart run selection: lowest valid high-order $\chi^2$, accepted or not. Error runs and invalid evaluations are skipped.
- The restart start equals the endpoint of the best run of the real ledger: index, name and $\chi^2$ recorded.
- Refusal when the hash gate fails: a changed input hash, a changed likelihood-source hash, or a changed reference-ledger hash. A changed driver hash is only reported.
- Refusal of another study and of an endpoint outside the bounds. Check of the stored $\chi^2$: equal values pass, a relative difference of $10^{-5}$ is refused, and other orders are not compared.
- The restart dry run calls neither the optimizer nor `run_start`. Its block $\chi^2$ sum to the total, and it gives 12 odd rows, row 4 being $\eta'\to\omega\gamma$.
- `main --restart-from --max-nfev 12000` with a mocked run: one run; the cap is passed to it and written to the ledger; the checkpoint lies in the restart output's parts directory; the start and the stored-$\chi^2$ comparison are written.
- The odd-row record reproduces the residual rows (difference below $10^{-9}$) and leaves the residual unchanged.

Second-restart options (9 more tests, 28 in total, run 2026-11-18, all pass; the optimizer is never run):
- Default settings: the eight settings equal the plan values plus `x_scale` `fixed`, `jacobian` `model`, no `diff_step`. With them the driver passes to `least_squares` the same start, bounds, `x_scale`, tolerances and Jacobian values as `refit_joint_vector_sensitivity.refit`, and no `diff_step`.
- Option parsing: `--x-scale jac --jacobian 3-point --diff-step 1e-6 --ftol 1e-9` gives the expected settings. Refused: unknown choices, `--diff-step` with the model Jacobian, nonpositive values.
- Mapping: `jac` and `3-point` reach `least_squares` as strings, together with `diff_step`.
- Trace and record: with a stand-in optimizer that reports two iterations, the trace has two lines with the right trial points, $\chi^2=2\,\mathrm{cost}$ and step lengths; the checkpoint and `nfev`, `njev` are written. `run_start` records the settings in the run and passes them to `refit`.
- Restart ledger as input: the start is its run 0 endpoint ($\chi^2$, index and settings of the source recorded), and the ledger gate passes. Refused: an output equal to the input (default output, relative and absolute paths), another study, other model options, a changed input hash. `main` with `--x-scale jac --max-nfev 20000` writes these settings at top level and in the run. An older part without the new keys is reused under the default settings and refused under `--x-scale jac`.

```bash
.venv/bin/python -m unittest scripts.test_fit_joint_vector_isospin_quark_mass_split
```

Not checked by the dry runs: the restart fit itself, and the quadrature ladder with the option on.
