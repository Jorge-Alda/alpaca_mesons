"""Joint vector fit with the light-quark mass split x_u != x_d switched on (no new coordinate).

Dry run (no optimizer; builds and checks the model, checks the source hashes,
evaluates the residual at every start and the Jacobian at the best one, prints
the chi2 per block):
  .venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --dry-run
Fit (writes the ledger with bounds, starts and scales before any optimizer call):
  .venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --output data/vector_sector/joint_vector_isospin_quark_mass_split_fit.json --workers 4
Restart from the lowest-(4,128,128)-chi2 run of an existing ledger (single
start; dry run shown, drop --dry-run to fit):
  .venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --dry-run --restart-from data/vector_sector/joint_vector_isospin_quark_mass_split_fit.json
Option --max-nfev N (default 5000) sets the optimizer evaluation limit; options
--ftol, --xtol, --gtol (defaults 1e-8, 1e-9, 1e-7) set the least_squares
tolerances. Options for the trust-region steps:
  --x-scale {fixed,jac}  least_squares x_scale: 'fixed' (default) = the 32
      fixed optimizer scales of the endpoint comparison; 'jac' = scipy's
      scaling by the Jacobian column norms, updated at every accepted step.
  --jacobian {model,2-point,3-point}  'model' (default) = model.jacobian
      (exact odd and BaBar derivatives, forward differences for the other
      coordinates); '2-point'/'3-point' = scipy finite differences of the
      residual (2*32 residual evaluations per Jacobian for '3-point').
  --diff-step H  least_squares diff_step, relative step of the scipy finite
      differences; only allowed with --jacobian 2-point or 3-point (default:
      scipy's choice).
All settings are recorded in the ledger's optimizer_settings and in every run.
Without any option the driver runs exactly the four-start fit below (the
least_squares call is the one of refit_joint_vector_sensitivity.refit).
Every run also writes a per-iteration trace (logging only) next to its
checkpoint: OUTPUT.parts/NAME.trace.jsonl, one line per optimizer iteration
with the cumulative nfev, the trial points of the iteration (1 = first trial
step accepted), the fit-order chi2 and the step length in the fixed scales.

Model: IsospinQuarkMassSplitLikelihood of joint_vector_isospin_quark_mass_split_option.py
with isospin_quark_mass_split=True: the 32 baseline coordinates with the
baseline bounds, 75 residual rows, 75 - 32 = 43 nominal degrees of freedom.

Starts (stated in memory/rcht/odd-parity/joint-vector-isospin-quark-mass-split-fit-plan.md
before any refit): the four accepted endpoints of alp-uzh.6
(data/vector_sector/joint_vector_endpoint_comparison.json), one refit each.
No other start is used.

Gates (same as refit_joint_vector_sensitivity.py and the alp-uzh.6 ledgers):
  * scipy least_squares, DEFAULT_SETTINGS (trf, max_nfev=5000, ftol=1e-8,
    xtol=1e-9, gtol=1e-7, x_scale = the 32 fixed optimizer scales of the
    endpoint comparison, Jacobian of the model), quadrature (2,16,16) with four-bin blocks; status, message,
    nfev, njev, optimality, active bounds and near-singular directions
    recorded; failures kept; per-run checkpoints.
  * Re-evaluation at (4,128,128): chi2, dof, nominal p, block chi2.
  * Local errors sqrt(diag((J^T J)^-1)) from the (4,128,128) Jacobian
    (linearized, not profile intervals).
  * Quadrature ladder of the endpoint comparison from (2,64,64); accepted =
    optimizer success and certified ladder.
  * Selected run: lowest (4,128,128) chi2 among accepted runs.
  * Source-hash gate of fit_joint_vector_isospin_breaking_vpp.source_hash_gate.
  * Adequacy criterion: total nominal p > 0.01 and no block with nominal
    p < 1e-3 (row count as block dof), at (4,128,128).
  * Logging only: every run with a valid (4,128,128) evaluation records the
    12 odd rows (label, unit, observed value, uncertainty, prediction, pull)
    at its endpoint; computed after all gates, it changes no residual.

Restart (--restart-from PATH): the run of the ledger PATH with the lowest
(4,128,128) chi2 among finished runs with a valid high-order evaluation,
accepted or not, gives the single start: its 32-coordinate endpoint, read from
the ledger. Bounds, quadrature, gates, acceptance and selection rules and the
adequacy criterion are the ones above. The driver refuses to start if
  * the ledger is not a ledger of this study (study, model options, names,
    bounds or optimizer scales differ);
  * the restart ledger gate fails: the source-hash gate above must pass with
    the same reference-ledger hash as recorded in PATH, every input file hashed
    in PATH must be unchanged, and every Python source hashed in PATH must be
    unchanged except the files in RESTART_GATE_EXEMPT_SOURCES (this driver,
    which gained the restart mode; it orchestrates the fit and does not enter
    the residual);
  * the endpoint is outside the bounds or gives a nonfinite or penalty residual;
  * at the ledger's fit quadrature, the recomputed chi2 at the endpoint differs
    from the stored fit_order_chi2 by more than RESTART_CHI2_RELATIVE_TOLERANCE
    (relative), i.e. the likelihood is not the one that produced the ledger.
The restart starts with a fresh evaluation budget (--max-nfev) and its own
checkpoint in OUTPUT.parts/ of the restart output; the capped checkpoints of
the source ledger are never read. PATH may itself be a restart ledger (written
by this mode): the same rules apply, and its best run is taken. Default output
in restart mode: RESTART_OUTPUT; an output equal to PATH is refused. A finished
restart part is reused only if its start and optimizer settings are the
current ones (settings missing in an older part count as the defaults).

Second restart (from the restart ledger, scipy Jacobian scaling; dry run shown):
  .venv/bin/python scripts/fit_joint_vector_isospin_quark_mass_split.py --dry-run --restart-from data/vector_sector/joint_vector_isospin_quark_mass_split_restart.json --output data/vector_sector/joint_vector_isospin_quark_mass_split_restart_2.json --x-scale jac --max-nfev 20000

Units: GeV, nb; residuals, chi2 and scaled distances dimensionless.
Conventions of Alda:2026nrd.
"""
import argparse
import hashlib
import json
import os
import shlex
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import assess_joint_vector_fit_adequacy as adequacy  # noqa: E402
import compare_joint_vector_endpoints as comparison_module  # noqa: E402
import fit_babar_kkpi_global_vector_sector as joint_fit  # noqa: E402
import fit_joint_vector_isospin_breaking_vpp as vpp_driver  # noqa: E402
import fit_joint_vector_multistart as multi  # noqa: E402
import joint_vector_isospin_quark_mass_split_option as option  # noqa: E402
import refit_joint_vector_sensitivity as sensitivity  # noqa: E402

ROOT = joint_fit.ROOT
OUTPUT = 'data/vector_sector/joint_vector_isospin_quark_mass_split_fit.json'
RESTART_OUTPUT = 'data/vector_sector/joint_vector_isospin_quark_mass_split_restart.json'
STUDY = 'isospin_quark_mass_split'
RESTART_GATE_EXEMPT_SOURCES = ('scripts/fit_joint_vector_isospin_quark_mass_split.py',)
RESTART_CHI2_RELATIVE_TOLERANCE = 1e-9
BEST = sensitivity.BEST
FIT_ORDERS = sensitivity.FIT_ORDERS
HIGH_ORDERS = sensitivity.HIGH_ORDERS
REFINEMENT_ORDERS = sensitivity.REFINEMENT_ORDERS
BLOCK_SIZE = sensitivity.BLOCK_SIZE
OPTIMIZER_SETTINGS = sensitivity.OPTIMIZER_SETTINGS
SCALING_CHOICES = ('fixed', 'jac')
JACOBIAN_CHOICES = ('model', '2-point', '3-point')
DEFAULT_STEP_SETTINGS = dict(x_scale='fixed', jacobian='model', diff_step=None)
DEFAULT_SETTINGS = dict(OPTIMIZER_SETTINGS, **DEFAULT_STEP_SETTINGS)
MODEL_OPTIONS = dict(isospin_quark_mass_split=True)
COORDINATE_COUNT = 32
RESIDUAL_COUNT = 75


def slug(identifier):
    """Endpoint identifier as a file-name fragment."""
    return identifier.replace('/', '__')


def start_definitions(context):
    """One start per accepted endpoint of alp-uzh.6, best endpoint first."""
    accepted = [item['id'] for item in context['accepted']]
    if accepted[0] != BEST:
        raise ValueError('best accepted endpoint changed')
    return [dict(name=f'from_{slug(identifier)}', start_endpoint=identifier,
                 definition=f'all 32 coordinates at the accepted endpoint {identifier}; option on.')
            for identifier in accepted]


def make_models(orders_list):
    """Option likelihoods (option on) at each order, four-bin blocks."""
    return [option.IsospinQuarkMassSplitLikelihood(*orders, bin_block_size=BLOCK_SIZE, **MODEL_OPTIONS)
            for orders in orders_list]


def check_model(model):
    """Option on, 32 baseline coordinates and baseline bounds; return a summary."""
    if not model.isospin_quark_mass_split or tuple(model.parameter_names) != joint_fit.PARAMETER_NAMES:
        raise ValueError('isospin_quark_mass_split option with the 32 baseline coordinates is required')
    lower, upper = model.parameter_bounds()
    baseline_lower, baseline_upper = joint_fit.parameter_bounds(model)
    if not (np.array_equal(lower, baseline_lower) and np.array_equal(upper, baseline_upper)):
        raise ValueError('bounds differ from the baseline bounds')
    return dict(isospin_quark_mass_split=True, coordinate_count=COORDINATE_COUNT, residual_count=RESIDUAL_COUNT,
                nominal_degrees_of_freedom=RESIDUAL_COUNT-COORDINATE_COUNT,
                spurion_gev2=model.spurion_diagonal.tolist())


def endpoint_by_identifier(context, identifier):
    """32 coordinates of an accepted endpoint."""
    return np.asarray(next(item['endpoint'] for item in context['accepted'] if item['id'] == identifier), dtype=float)


def start_values(context, definition):
    """32 start coordinates: stored in a restart definition, else the named accepted endpoint."""
    if 'restart_source' in definition:
        return np.asarray(definition['start'], dtype=float)
    return endpoint_by_identifier(context, definition['start_endpoint'])


def odd_row_record(model, run):
    """The 12 odd rows at a run endpoint: label, unit, observed, uncertainty, prediction, pull (logging only).

    Observed values and uncertainties are in the likelihood units (branching
    fractions dimensionless, partial widths in GeV). The pull is
    (prediction - observed)/uncertainty; high_order_pull is the stored residual
    row of run['high_order'], and their largest difference is recorded as a check.
    """
    try:
        values = np.asarray(run['endpoint'], dtype=float)
        _, _, details = model.old_blocks(values, model.unpack(values))
    except (ValueError, FloatingPointError, np.linalg.LinAlgError) as error:
        return dict(valid=False, error_type=type(error).__name__, message=str(error))
    stored = run['high_order']['full_residuals']
    rows = []
    for index, (row, prediction) in enumerate(zip(model.observations, details['odd_predictions'])):
        observed, uncertainty = float(model.odd_target[index]), float(model.odd_sigma[index])
        rows.append(dict(index=index, label=f'{row["channel"]} {row["observable"]}', channel=row['channel'],
                         observable=row['observable'],
                         unit='GeV' if row['observable'] == 'partial_width' else 'dimensionless',
                         observed=observed, uncertainty=uncertainty, predicted=float(prediction),
                         pull=(float(prediction)-observed)/uncertainty, high_order_pull=float(stored[index])))
    return dict(valid=True, rows=rows,
                maximum_pull_difference_from_high_order=max(abs(row['pull']-row['high_order_pull'])
                                                            for row in rows))


def least_squares_arguments(model, settings, scales, full, free):
    """Keyword arguments of least_squares (besides fun, x0, bounds, callback) for the driver settings.

    With the default step settings these are the arguments of
    refit_joint_vector_sensitivity.refit: jac = model Jacobian, x_scale = the
    fixed scales of the free coordinates, and the five OPTIMIZER_SETTINGS keys.
    Settings dictionaries without the step keys count as the defaults.
    """
    step = dict(DEFAULT_STEP_SETTINGS, **{key: settings[key] for key in DEFAULT_STEP_SETTINGS if key in settings})
    arguments = {key: settings[key] for key in OPTIMIZER_SETTINGS}
    arguments['jac'] = ((lambda x: model.jacobian(full(x))[:, free]) if step['jacobian'] == 'model'
                        else step['jacobian'])
    arguments['x_scale'] = np.asarray(scales)[free] if step['x_scale'] == 'fixed' else 'jac'
    if step['jacobian'] != 'model':
        arguments['diff_step'] = step['diff_step']
    return arguments


def trace_path(checkpoint_path):
    """Per-iteration trace file next to a checkpoint NAME.progress.json: NAME.trace.jsonl."""
    return str(checkpoint_path).removesuffix('.progress.json')+'.trace.jsonl'


def refit(model, start, scales, settings, checkpoint_path=None):
    """Minimize over all 32 coordinates; same record keys as refit_joint_vector_sensitivity.refit.

    Differences: the least_squares arguments come from least_squares_arguments
    (x_scale and Jacobian choices), and with checkpoint_path every iteration
    also appends one line to trace_path(checkpoint_path) (logging only):
    iteration, cumulative nfev, trial points of the iteration, fit-order chi2
    and the step length in the fixed scales. A later call with the same start
    resumes from the checkpoint with the remaining evaluation budget.
    """
    lower, upper = joint_fit.parameter_bounds(model)
    free = np.arange(COORDINATE_COUNT)
    start = np.asarray(start, dtype=float)
    record = dict(start=start.tolist(), fixed_coordinates={}, free_coordinate_count=COORDINATE_COUNT,
                  prior_nfev=0, prior_seconds=0.)
    started = time.perf_counter()
    initial = start.copy()
    settings = dict(settings)
    checkpoint = Path(checkpoint_path) if checkpoint_path else None
    if checkpoint and checkpoint.exists():
        saved = json.loads(checkpoint.read_text())
        if saved['start'] == record['start']:
            initial = np.asarray(saved['parameter_values'])
            record.update(prior_nfev=saved['cumulative_nfev'], prior_seconds=saved['cumulative_seconds'],
                          resumed_from_checkpoint=True)
            settings['max_nfev'] = max(1, settings['max_nfev']-saved['cumulative_nfev'])
    if checkpoint:
        record['trace'] = trace_path(checkpoint)
    previous = dict(x=initial.copy(), nfev=0)
    try:
        multi.validate_start(model, start, lower, upper)
        multi.validate_start(model, initial, lower, upper)

        def full(free_values):
            values = start.copy()
            values[free] = free_values
            return values

        def callback(intermediate_result):
            if not checkpoint:
                return
            values = full(intermediate_result.x)
            cumulative_nfev = record['prior_nfev']+int(intermediate_result.nfev)
            state = dict(start=record['start'], parameter_values=values.tolist(), cumulative_nfev=cumulative_nfev,
                         cumulative_seconds=record['prior_seconds']+time.perf_counter()-started)
            temporary = checkpoint.with_name(checkpoint.name+'.tmp')
            temporary.write_text(json.dumps(state))
            temporary.replace(checkpoint)
            line = dict(iteration=int(intermediate_result.nit), cumulative_nfev=cumulative_nfev,
                        trial_points=int(intermediate_result.nfev)-previous['nfev'],
                        chi2=2*float(intermediate_result.cost),
                        scaled_step=float(np.linalg.norm((values-previous['x'])/np.asarray(scales))),
                        seconds=round(state['cumulative_seconds'], 3))
            with open(trace_path(checkpoint), 'a') as trace:
                trace.write(json.dumps(line)+'\n')
            previous.update(x=values, nfev=int(intermediate_result.nfev))
        result = least_squares(lambda x: model.residual(full(x)), initial[free],
                               bounds=(lower[free], upper[free]), callback=callback,
                               **least_squares_arguments(model, settings, scales, full, free))
        endpoint = full(result.x)
        record.update(state='finished', endpoint=endpoint.tolist(),
                      fit_order_chi2=float(result.fun @ result.fun), success=bool(result.success),
                      status=int(result.status), message=str(result.message), nfev=int(result.nfev),
                      cumulative_nfev=record['prior_nfev']+int(result.nfev),
                      njev=None if result.njev is None else int(result.njev),
                      optimality=float(result.optimality),
                      active_bounds={joint_fit.PARAMETER_NAMES[free[i]]: int(v)
                                     for i, v in enumerate(result.active_mask) if v},
                      penalty_endpoint=bool(np.all(result.fun == 1e8+np.linalg.norm(endpoint))))
        record['jacobian_conditioning'] = sensitivity.near_singular_columns(result.jac, scales, free)
    except (ValueError, FloatingPointError, np.linalg.LinAlgError) as error:
        record.update(state='error', success=False, error_type=type(error).__name__, message=str(error))
    record['refit_seconds'] = record['prior_seconds']+time.perf_counter()-started
    return record


def run_start(definition, context, settings=DEFAULT_SETTINGS, models=None, checkpoint_path=None):
    """One refit of a start with all gates; failures are kept."""
    started = time.perf_counter()
    low, high, refinement = models or make_models((FIT_ORDERS, HIGH_ORDERS, REFINEMENT_ORDERS))
    run = dict(definition, run_kind='refit', optimizer_settings=dict(settings))
    run.update(refit(low, start_values(context, definition), context['scales'], settings, checkpoint_path))
    if run['state'] != 'finished':
        run.update(accepted=False, elapsed_seconds=time.perf_counter()-started)
        return run
    run['high_order'] = sensitivity.high_order_evaluation(high, run, run['free_coordinate_count'],
                                                          adequacy.row_labels(high))
    sensitivity.add_constrained_degrees_of_freedom(run, run['high_order'])
    run['local_errors'] = vpp_driver.local_error_record(high, run)
    run.update(sensitivity.shifts(low, run['endpoint'], context))
    run['mixing_at_endpoint'] = option.endpoint_summary(low, run['endpoint'])
    audit_started = time.perf_counter()
    run['quadrature_refinement'], run['accepted'] = sensitivity.audit(refinement, run)
    run['audit_seconds'] = time.perf_counter()-audit_started
    run['adequacy'] = vpp_driver.adequacy_verdict(run['high_order'])
    if run['high_order'].get('valid'):
        run['odd_rows'] = odd_row_record(high, run)
    run['elapsed_seconds'] = time.perf_counter()-started
    return run


def selected_run(runs):
    """Index of the lowest (4,128,128) chi2 among accepted runs (None if there is none)."""
    pool = [(index, run) for index, run in enumerate(runs)
            if run.get('accepted') and run.get('high_order', {}).get('valid')]
    if not pool:
        return None
    return min(pool, key=lambda item: item[1]['high_order']['chi2'])[0]


def restart_run(ledger):
    """(index, run) with the lowest valid (4,128,128) chi2 among finished runs, accepted or not."""
    candidates = [(index, run) for index, run in enumerate(ledger['runs'])
                  if run.get('state') == 'finished' and run.get('high_order', {}).get('valid') and 'endpoint' in run]
    if not candidates:
        raise ValueError('no finished run with a valid high-order chi2 in the restart ledger')
    return min(candidates, key=lambda item: item[1]['high_order']['chi2'])


def restart_ledger_gate(ledger, gate, exempt=RESTART_GATE_EXEMPT_SOURCES):
    """Raise ValueError unless the restart ledger was produced from the current inputs and sources.

    gate is the current source_hash_gate result (it raises itself if it fails).
    Checks: same reference-ledger hash and file count as recorded in the
    ledger; every input_sha256 entry unchanged; every source_sha256 entry
    unchanged except the exempt files, which are listed if they changed.
    """
    recorded = ledger['source_hash_gate']
    if not recorded.get('passed') or any(recorded[key] != gate[key] for key in
                                         ('reference_ledger', 'reference_ledger_sha256', 'reference_files_checked')):
        raise ValueError('source-hash gate of the restart ledger differs from the current one')

    def changed(hashes):
        return sorted(path for path, value in hashes.items()
                      if not (ROOT/path).exists() or vpp_driver.file_hash(path) != value)
    inputs = changed(ledger['input_sha256'])
    if inputs:
        raise ValueError(f'input files changed since the restart ledger: {inputs}')
    sources = changed(ledger['source_sha256'])
    if set(sources)-set(exempt):
        raise ValueError(f'source files changed since the restart ledger: {sorted(set(sources)-set(exempt))}')
    return dict(passed=True, input_files_checked=len(ledger['input_sha256']),
                source_files_checked=len(ledger['source_sha256']), exempt_sources=list(exempt),
                changed_exempt_sources=sources, reference_ledger_sha256=gate['reference_ledger_sha256'])


def restart_definition(model, context, ledger_path, gate):
    """Single restart start read from a ledger of this study; refuses as stated in the module docstring.

    Returns the start definition: name, identifier, the 32 start coordinates
    (the selected run's endpoint), the source description and the restart
    ledger gate result. The stored fit-order chi2 is compared separately
    (restart_chi2_check), since it needs the ledger's fit quadrature.
    """
    path = ROOT/ledger_path
    content = path.read_bytes()
    ledger = json.loads(content)
    lower, upper = model.parameter_bounds()
    if (ledger.get('study') != STUDY or ledger.get('model_options') != MODEL_OPTIONS
            or ledger.get('parameter_names') != list(model.parameter_names)
            or ledger.get('bounds') != dict(lower=multi.json_bounds(lower), upper=multi.json_bounds(upper))
            or ledger.get('optimizer_coordinate_scales') != list(map(float, context['scales']))):
        raise ValueError('restart ledger is not a ledger of this study with the same model, bounds and scales')
    ledger_gate = restart_ledger_gate(ledger, gate)
    index, run = restart_run(ledger)
    endpoint = multi.validate_start(model, run['endpoint'], lower, upper)
    residual = model.residual(endpoint)
    if not np.all(np.isfinite(residual)) or np.all(residual == 1e8+np.linalg.norm(endpoint)):
        raise ValueError('nonfinite or penalty residual at the restart endpoint')
    return dict(
        name=f'restart_{run["name"]}', start_endpoint=f'restart:{ledger_path}#run{index}',
        definition=(f'restart from run {index} ({run["name"]}) of {ledger_path} (lowest (4,128,128) chi2, '
                    'accepted or not): its 32-coordinate endpoint; option on; single start, fresh evaluation '
                    'budget.'),
        start=endpoint.tolist(),
        restart_source=dict(ledger=str(ledger_path), ledger_sha256=hashlib.sha256(content).hexdigest(),
                            fit_quadrature=ledger['fit_quadrature'], run_index=index, run_name=run['name'],
                            run_start_endpoint=run.get('start_endpoint'),
                            run_high_order_chi2=run['high_order']['chi2'],
                            run_fit_order_chi2=run.get('fit_order_chi2'), run_accepted=run.get('accepted'),
                            run_success=run.get('success'), run_message=run.get('message'),
                            run_cumulative_nfev=run.get('cumulative_nfev'), run_optimality=run.get('optimality'),
                            run_optimizer_settings=ledger['optimizer_settings']),
        restart_ledger_gate=ledger_gate)


def restart_chi2_check(definition, chi2, orders):
    """Compare chi2 at the restart start with the stored fit-order chi2 (only at the ledger's fit quadrature).

    Raises ValueError if the relative difference exceeds
    RESTART_CHI2_RELATIVE_TOLERANCE; returns the comparison record.
    """
    source = definition['restart_source']
    quadrature = source['fit_quadrature']
    if tuple(orders) != (quadrature['energy'], quadrature['pair_per_segment'], quadrature['angle_per_segment']):
        return dict(compared=False, reason='orders differ from the ledger fit quadrature')
    stored = source['run_fit_order_chi2']
    difference = abs(chi2-stored)/stored
    if difference > RESTART_CHI2_RELATIVE_TOLERANCE:
        raise ValueError(f'chi2 at the restart start {chi2} differs from the stored fit-order chi2 {stored}')
    return dict(compared=True, chi2=chi2, stored_fit_order_chi2=stored, relative_difference=difference,
                tolerance=RESTART_CHI2_RELATIVE_TOLERANCE)


def prepare_ledger(model, context, starts, gate, settings=DEFAULT_SETTINGS):
    """Ledger written before any optimizer call: model, bounds, starts, scales and gates."""
    lower, upper = model.parameter_bounds()
    quadrature = dict(zip(('energy', 'pair_per_segment', 'angle_per_segment'), FIT_ORDERS), bin_block_size=BLOCK_SIZE)
    return dict(
        study=STUDY, state='prepared', model_options=MODEL_OPTIONS,
        spurion_gev2=model.spurion_diagonal.tolist(),
        best_accepted_endpoint=BEST, accepted_endpoints=[item['id'] for item in context['accepted']],
        baseline_chi2_high_order=context['baseline_chi2'], baseline_blocks=context['baseline_blocks'],
        parameter_names=list(model.parameter_names),
        bounds=dict(lower=multi.json_bounds(lower), upper=multi.json_bounds(upper)),
        starts=starts, residual_count=RESIDUAL_COUNT, nominal_degrees_of_freedom=RESIDUAL_COUNT-COORDINATE_COUNT,
        fit_quadrature=quadrature, evaluation_quadrature=dict(zip(quadrature, HIGH_ORDERS), bin_block_size=BLOCK_SIZE),
        refinement_quadrature=dict(zip(quadrature, REFINEMENT_ORDERS), bin_block_size=BLOCK_SIZE,
                                   certification_orders=multi.CERTIFICATION_ORDERS),
        optimizer_settings=dict(settings), optimizer_coordinate_scales=list(map(float, context['scales'])),
        degrees_of_freedom_counting='retained residual rows minus free coordinates; per-block p-values use the '
                                    'row count (assumption)',
        shift_definition='(coordinates - best endpoint) / baseline (4,128,128) local errors',
        near_singular_definition=('SVD of the fit-order Jacobian times optimizer scales; relative singular value '
                                  f'below {sensitivity.SINGULAR_RELATIVE_THRESHOLD}; run then labelled conditional'),
        acceptance_rule=('optimizer success and certified quadrature ladder '
                         f'{multi.CERTIFICATION_ORDERS} with tolerances {joint_fit.QUADRATURE_TOLERANCES}'),
        selection_rule='lowest (4,128,128) chi2 among accepted runs',
        adequacy_criterion=(f'total nominal p > {vpp_driver.ADEQUACY_TOTAL_P_VALUE} and no block with nominal p < '
                            f'{vpp_driver.ADEQUACY_BLOCK_P_VALUE} (row count as block dof), at (4,128,128)'),
        source_hash_gate=gate, runs=[],
        input_sha256={path: adequacy.file_hash(path) for path in
                      (adequacy.COMPARISON, sensitivity.ADEQUACY, vpp_driver.REFERENCE_LEDGER, *multi.INPUTS)},
        source_sha256=multi.source_hashes())


def block_chi2(residual):
    """chi2 and row count per block."""
    return {name: dict(chi2=block['chi2'], rows=block['count']) for name, block in adequacy.block_summary(residual).items()}


def scaling_comparison(jacobian, scales):
    """Singular values of the Jacobian in the two x_scale choices at one point (no optimizer).

    'fixed': J times the fixed optimizer scales; 'jac': J with every column
    divided by its norm (scipy's x_scale='jac' at the first iteration).
    Returns the relative singular values, the condition number of each and the
    ratio largest/smallest column norm of J times the fixed scales.
    """
    fixed = jacobian*np.asarray(scales)
    column_norms = np.linalg.norm(fixed, axis=0)
    record = {}
    for name, matrix in (('fixed', fixed), ('jac', jacobian/np.linalg.norm(jacobian, axis=0))):
        singular = np.linalg.svd(matrix, compute_uv=False)
        record[name] = dict(relative_singular_values=(singular/singular[0]).tolist(),
                            condition_number=float(singular[0]/singular[-1]))
    record['fixed_column_norm_ratio'] = float(column_norms.max()/column_norms.min())
    return record


def restart_dry_run(model, context, restart_from, gate, orders, summary):
    """Restart part of the dry run: residual, Jacobian and odd rows once at the restart start."""
    definition = restart_definition(model, context, restart_from, gate)
    values = np.asarray(definition['start'])
    residual = model.residual(values)
    jacobian = model.jacobian(values)
    if not (np.all(np.isfinite(residual)) and np.all(np.isfinite(jacobian))):
        raise ValueError('nonfinite residual or Jacobian at the restart start')
    chi2 = float(residual@residual)
    run = dict(endpoint=definition['start'], high_order=dict(full_residuals=residual.tolist()))
    summary.update(
        restart_source=definition['restart_source'], restart_ledger_gate=definition['restart_ledger_gate'],
        restart_start=dict(name=definition['name'], start_endpoint=definition['start_endpoint'],
                           coordinates=dict(zip(model.parameter_names, definition['start'])),
                           chi2=chi2, blocks=block_chi2(residual),
                           degrees_of_freedom=int(residual.size)-COORDINATE_COUNT,
                           jacobian=dict(shape=list(jacobian.shape), finite=True),
                           scaling_comparison=scaling_comparison(jacobian, context['scales']),
                           stored_chi2_check=restart_chi2_check(definition, chi2, orders),
                           odd_rows=odd_row_record(model, run)['rows']))
    return summary


def dry_run(orders=FIT_ORDERS, restart_from=None, settings=DEFAULT_SETTINGS, output=None):
    """Everything up to the optimizer; returns the summary (nothing is written, no optimizer).

    With restart_from, only the restart start is built and evaluated (residual,
    Jacobian and odd rows once, chi2 per block, comparison with the stored
    fit-order chi2) after the source-hash and restart ledger gates.
    """
    started = time.perf_counter()
    context = sensitivity.accepted_context()
    model = make_models((orders,))[0]
    baseline = joint_fit.GlobalLikelihood(*orders, bin_block_size=BLOCK_SIZE)
    summary = dict(dry_run=True, optimizer_called=False, orders=list(orders), bin_block_size=BLOCK_SIZE,
                   optimizer_settings=dict(settings), model=check_model(model),
                   source_hash_gate=vpp_driver.source_hash_gate(baseline))
    if restart_from:
        restart_dry_run(model, context, restart_from, summary['source_hash_gate'], orders, summary)
        summary.update(output=output, output_exists=output is not None and (ROOT/output).exists(),
                       seconds=time.perf_counter()-started)
        return summary
    switched_off = option.IsospinQuarkMassSplitLikelihood(*orders, bin_block_size=BLOCK_SIZE)
    summary['starts'] = {}
    best = endpoint_by_identifier(context, BEST)
    baseline_residual = baseline.residual(best)
    if not np.array_equal(switched_off.residual(best), baseline_residual):
        raise ValueError('option off does not reproduce the baseline residual')
    summary['option_off_equals_baseline_bitwise'] = True
    summary['baseline_at_best'] = dict(chi2=float(baseline_residual@baseline_residual),
                                       blocks=block_chi2(baseline_residual))
    for definition in start_definitions(context):
        values = endpoint_by_identifier(context, definition['start_endpoint'])
        multi.validate_start(model, values, *model.parameter_bounds())
        residual = model.residual(values)
        if np.all(residual == 1e8+np.linalg.norm(values)) or not np.all(np.isfinite(residual)):
            raise ValueError(f'nonfinite or penalty residual at {definition["name"]}')
        summary['starts'][definition['name']] = dict(start_endpoint=definition['start_endpoint'],
                                                     chi2=float(residual@residual), blocks=block_chi2(residual),
                                                     degrees_of_freedom=int(residual.size)-COORDINATE_COUNT)
    jacobian = model.jacobian(best)
    if jacobian.shape != (RESIDUAL_COUNT, COORDINATE_COUNT) or not np.all(np.isfinite(jacobian)):
        raise ValueError('nonfinite Jacobian at the best endpoint')
    summary.update(jacobian_at_best=dict(shape=list(jacobian.shape), finite=True),
                   mixing_at_best=option.endpoint_summary(model, best),
                   baseline_chi2_high_order=context['baseline_chi2'], seconds=time.perf_counter()-started)
    return summary


def run_named(arguments):
    """Worker entry: run one start and save its part."""
    name, part_path, settings = arguments
    context = sensitivity.accepted_context()
    definition = next(item for item in start_definitions(context) if item['name'] == name)
    result = run_start(definition, context, settings, checkpoint_path=part_path.removesuffix('.json')+'.progress.json')
    multi.write_ledger(part_path, result)
    return name


def parse_arguments(argv=None):
    """Command-line options (see the module docstring); default output OUTPUT, or RESTART_OUTPUT with --restart-from."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output', default=None)
    parser.add_argument('--dry-run', action='store_true', help='check model, starts and source hashes; no optimizer')
    parser.add_argument('--workers', type=vpp_driver.positive_integer, default=2,
                        help='processes for the four-start fit (a restart runs its single start in this process)')
    parser.add_argument('--restart-from', default=None, metavar='PATH',
                        help='ledger whose lowest high-order chi2 run gives the single start')
    parser.add_argument('--max-nfev', type=vpp_driver.positive_integer, default=OPTIMIZER_SETTINGS['max_nfev'],
                        help='optimizer max_nfev (default %(default)s)')
    for name in ('ftol', 'xtol', 'gtol'):
        parser.add_argument(f'--{name}', type=vpp_driver.positive_float, default=OPTIMIZER_SETTINGS[name],
                            help=f'least_squares {name} (default %(default)s)')
    parser.add_argument('--x-scale', choices=SCALING_CHOICES, default=DEFAULT_STEP_SETTINGS['x_scale'],
                        help="least_squares x_scale: fixed optimizer scales or scipy 'jac' (default %(default)s)")
    parser.add_argument('--jacobian', choices=JACOBIAN_CHOICES, default=DEFAULT_STEP_SETTINGS['jacobian'],
                        help='model Jacobian or scipy finite differences (default %(default)s)')
    parser.add_argument('--diff-step', type=vpp_driver.positive_float, default=DEFAULT_STEP_SETTINGS['diff_step'],
                        help='least_squares diff_step; only with --jacobian 2-point or 3-point')
    args = parser.parse_args(argv)
    if args.diff_step is not None and args.jacobian == 'model':
        parser.error('--diff-step needs --jacobian 2-point or 3-point (the model Jacobian has its own steps)')
    if args.output is None:
        args.output = RESTART_OUTPUT if args.restart_from else OUTPUT
    if args.restart_from and (ROOT/args.output).resolve() == (ROOT/args.restart_from).resolve():
        parser.error('--output must differ from the --restart-from ledger')
    return args


def optimizer_settings(args):
    """DEFAULT_SETTINGS with every setting from the options (key order kept)."""
    return dict(DEFAULT_SETTINGS, max_nfev=int(args.max_nfev), ftol=float(args.ftol), xtol=float(args.xtol),
                gtol=float(args.gtol), x_scale=args.x_scale, jacobian=args.jacobian,
                diff_step=None if args.diff_step is None else float(args.diff_step))


def main_restart(args, settings):
    """Restart fit: ledger with the single restart start, then one refit with all gates (in this process)."""
    started = time.perf_counter()
    context = sensitivity.accepted_context()
    low = make_models((FIT_ORDERS,))[0]
    check_model(low)
    gate = vpp_driver.source_hash_gate(joint_fit.GlobalLikelihood(*FIT_ORDERS, bin_block_size=BLOCK_SIZE))
    definition = restart_definition(low, context, args.restart_from, gate)
    residual = low.residual(np.asarray(definition['start']))
    chi2_check = restart_chi2_check(definition, float(residual@residual), FIT_ORDERS)
    ledger = prepare_ledger(low, context, [definition], gate, settings)
    ledger.update(command=shlex.join([sys.executable, *sys.argv]), mode='restart',
                  restart_source=definition['restart_source'], restart_ledger_gate=definition['restart_ledger_gate'],
                  restart_stored_chi2_check=chi2_check)
    multi.write_ledger(ROOT/args.output, ledger)
    parts = ROOT/(args.output+'.parts')
    parts.mkdir(parents=True, exist_ok=True)
    part = parts/f'{definition["name"]}.json'
    if part.exists():
        saved = json.loads(part.read_text())
        if (saved.get('start') != definition['start']
                or dict(DEFAULT_STEP_SETTINGS, **saved.get('optimizer_settings', {})) != settings):
            raise ValueError(f'{part} has a different start or optimizer settings; remove it or change --output')
    else:
        multi.write_ledger(part, run_start(definition, context, settings,
                                           checkpoint_path=str(part).removesuffix('.json')+'.progress.json'))
    runs = [json.loads(part.read_text())]
    selected = selected_run(runs)
    ledger.update(runs=runs, selected_run=selected,
                  selected_adequacy=None if selected is None else runs[selected]['adequacy'],
                  state='finished', driver_elapsed_seconds=time.perf_counter()-started)
    multi.write_ledger(ROOT/args.output, ledger)
    print(args.output)


def main(argv=None):
    args = parse_arguments(argv)
    settings = optimizer_settings(args)
    if args.dry_run:
        print(json.dumps(dry_run(restart_from=args.restart_from, settings=settings, output=args.output), indent=1))
        return
    if args.restart_from:
        main_restart(args, settings)
        return
    started = time.perf_counter()
    context = sensitivity.accepted_context()
    low = make_models((FIT_ORDERS,))[0]
    check_model(low)
    gate = vpp_driver.source_hash_gate(joint_fit.GlobalLikelihood(*FIT_ORDERS, bin_block_size=BLOCK_SIZE))
    definitions = start_definitions(context)
    ledger = prepare_ledger(low, context, definitions, gate, settings)
    ledger['command'] = shlex.join([sys.executable, *sys.argv])
    multi.write_ledger(ROOT/args.output, ledger)
    parts = ROOT/(args.output+'.parts')
    parts.mkdir(parents=True, exist_ok=True)
    pending = [(item['name'], str(parts/f'{item["name"]}.json'), settings)
               for item in definitions if not (parts/f'{item["name"]}.json').exists()]
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for name in executor.map(run_named, pending):
            print('finished', name, flush=True)
    runs = [json.loads((parts/f'{item["name"]}.json').read_text()) for item in definitions]
    selected = selected_run(runs)
    ledger.update(runs=runs, selected_run=selected,
                  selected_adequacy=None if selected is None else runs[selected]['adequacy'],
                  state='finished', driver_elapsed_seconds=time.perf_counter()-started)
    multi.write_ledger(ROOT/args.output, ledger)
    print(args.output)


if __name__ == '__main__':
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    main()
