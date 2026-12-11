"""Tests of the driver of the joint vector fit with the light-quark mass split (no optimizer is run).

Run: .venv/bin/python -m unittest scripts.test_fit_joint_vector_isospin_quark_mass_split
Cheap quadrature orders (1, 3, 4); the optimizer is replaced by a function that fails the test.
"""
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
from scipy.optimize import OptimizeResult

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fit_babar_kkpi_global_vector_sector as joint_fit  # noqa: E402
import fit_joint_vector_isospin_quark_mass_split as driver  # noqa: E402
import refit_joint_vector_sensitivity as sensitivity  # noqa: E402

ORDERS = (1, 3, 4)


def forbidden_optimizer(*arguments, **keywords):
    raise AssertionError('the optimizer must not be called')


class DriverDefinitions(unittest.TestCase):
    """Starts, model check, selection rule and ledger schema."""

    @classmethod
    def setUpClass(cls):
        cls.context = sensitivity.accepted_context()
        cls.model = driver.make_models((ORDERS,))[0]

    def test_starts_are_the_four_accepted_endpoints(self):
        starts = driver.start_definitions(self.context)
        self.assertEqual([item['start_endpoint'] for item in starts], [item['id'] for item in self.context['accepted']])
        self.assertEqual(len(starts), 4)
        self.assertEqual(starts[0]['start_endpoint'], driver.BEST)

    def test_model_check_and_degrees_of_freedom(self):
        summary = driver.check_model(self.model)
        self.assertEqual(summary['coordinate_count'], 32)
        self.assertEqual(summary['nominal_degrees_of_freedom'], 43)
        with self.assertRaises(ValueError):
            driver.check_model(driver.option.IsospinQuarkMassSplitLikelihood(*ORDERS, bin_block_size=4))

    def test_selection_rule(self):
        runs = [dict(accepted=True, high_order=dict(valid=True, chi2=5.)),
                dict(accepted=False, high_order=dict(valid=True, chi2=1.)),
                dict(accepted=True, high_order=dict(valid=True, chi2=3.)),
                dict(accepted=False, state='error')]
        self.assertEqual(driver.selected_run(runs), 2)
        self.assertIsNone(driver.selected_run(runs[1:2]+runs[3:]))

    def test_prepared_ledger_schema(self):
        gate = dict(passed=True)
        ledger = driver.prepare_ledger(self.model, self.context, driver.start_definitions(self.context), gate)
        self.assertEqual(ledger['state'], 'prepared')
        self.assertEqual(ledger['nominal_degrees_of_freedom'], 43)
        self.assertEqual(len(ledger['parameter_names']), 32)
        self.assertEqual(ledger['optimizer_coordinate_scales'], list(map(float, self.context['scales'])))
        lower, upper = joint_fit.parameter_bounds(self.model)
        self.assertEqual(ledger['bounds']['lower'], driver.multi.json_bounds(lower))
        self.assertEqual(ledger['bounds']['upper'], driver.multi.json_bounds(upper))
        self.assertEqual(json.loads(json.dumps(ledger, allow_nan=False)), ledger)

    def test_failed_refit_is_kept(self):
        failure = dict(state='error', success=False, message='test')
        with mock.patch.object(driver, 'refit', return_value=failure):
            run = driver.run_start(driver.start_definitions(self.context)[0], self.context,
                                   models=(self.model, self.model, self.model))
        self.assertFalse(run['accepted'])
        self.assertEqual(run['state'], 'error')


LEDGER = driver.OUTPUT


class DefaultModeUnchanged(unittest.TestCase):
    """Without options: OUTPUT, the baseline optimizer settings and the accepted endpoints as starts."""

    def test_default_arguments(self):
        args = driver.parse_arguments([])
        self.assertEqual(args.output, driver.OUTPUT)
        self.assertIsNone(args.restart_from)
        settings = driver.optimizer_settings(args)
        self.assertEqual(settings, driver.DEFAULT_SETTINGS)
        self.assertEqual(list(settings)[:5], list(driver.OPTIMIZER_SETTINGS))
        self.assertEqual({key: settings[key] for key in driver.OPTIMIZER_SETTINGS}, driver.OPTIMIZER_SETTINGS)
        self.assertEqual({key: settings[key] for key in driver.DEFAULT_STEP_SETTINGS},
                         dict(x_scale='fixed', jacobian='model', diff_step=None))

    def test_default_run_starts_at_the_accepted_endpoint(self):
        context = sensitivity.accepted_context()
        model = driver.make_models((ORDERS,))[0]
        definition = driver.start_definitions(context)[1]
        failure = dict(state='error', success=False, message='test')
        with mock.patch.object(driver, 'refit', return_value=failure) as refit:
            driver.run_start(definition, context, models=(model, model, model))
        np.testing.assert_array_equal(refit.call_args.args[1],
                                      driver.endpoint_by_identifier(context, definition['start_endpoint']))
        self.assertEqual(refit.call_args.args[3], driver.DEFAULT_SETTINGS)

    def test_options_and_restart_output(self):
        args = driver.parse_arguments(['--restart-from', LEDGER, '--max-nfev', '15000', '--gtol', '1e-8'])
        self.assertEqual(args.output, driver.RESTART_OUTPUT)
        self.assertEqual(driver.optimizer_settings(args),
                         dict(method='trf', max_nfev=15000, ftol=1e-8, xtol=1e-9, gtol=1e-8,
                              x_scale='fixed', jacobian='model', diff_step=None))
        args = driver.parse_arguments(['--restart-from', LEDGER, '--x-scale', 'jac', '--jacobian', '3-point',
                                       '--diff-step', '1e-6', '--ftol', '1e-9'])
        self.assertEqual(driver.optimizer_settings(args),
                         dict(method='trf', max_nfev=5000, ftol=1e-9, xtol=1e-9, gtol=1e-7,
                              x_scale='jac', jacobian='3-point', diff_step=1e-6))
        for bad in (['--max-nfev', '0'], ['--max-nfev', '1.5'], ['--x-scale', 'other'], ['--jacobian', 'cs'],
                    ['--diff-step', '1e-6'], ['--jacobian', '3-point', '--diff-step', '0'], ['--ftol', '-1']):
            with self.assertRaises(SystemExit), mock.patch('sys.stderr'):
                driver.parse_arguments(bad)


class Restart(unittest.TestCase):
    """Restart start from the ledger, its gates and refusals (cheap orders; no optimizer)."""

    @classmethod
    def setUpClass(cls):
        cls.context = sensitivity.accepted_context()
        cls.model = driver.make_models((ORDERS,))[0]
        cls.gate = driver.vpp_driver.source_hash_gate(joint_fit.GlobalLikelihood(*ORDERS, bin_block_size=4))
        cls.ledger = json.loads((driver.ROOT/LEDGER).read_text())

    def write(self, ledger):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        path = Path(directory.name)/'ledger.json'
        path.write_text(json.dumps(ledger))
        return str(path)

    def test_refuses_to_overwrite_the_input_ledger(self):
        for argv in (['--restart-from', LEDGER, '--output', LEDGER],
                     ['--restart-from', str(driver.ROOT/LEDGER), '--output', LEDGER]):
            with self.assertRaises(SystemExit), mock.patch('sys.stderr'):
                driver.parse_arguments(argv)

    def test_restart_run_selection(self):
        runs = [dict(state='finished', endpoint=[0.], high_order=dict(valid=True, chi2=5.)),
                dict(state='error'),
                dict(state='finished', endpoint=[1.], high_order=dict(valid=True, chi2=3.), accepted=False),
                dict(state='finished', endpoint=[2.], high_order=dict(valid=False, chi2=1.))]
        self.assertEqual(driver.restart_run(dict(runs=runs))[0], 2)
        with self.assertRaises(ValueError):
            driver.restart_run(dict(runs=runs[1:2]))

    def test_restart_start_is_the_best_ledger_endpoint(self):
        definition = driver.restart_definition(self.model, self.context, LEDGER, self.gate)
        best = min(range(len(self.ledger['runs'])), key=lambda index: self.ledger['runs'][index]['high_order']['chi2'])
        self.assertEqual(definition['start'], self.ledger['runs'][best]['endpoint'])
        self.assertEqual(definition['restart_source']['run_index'], best)
        self.assertEqual(definition['restart_source']['run_name'], self.ledger['runs'][best]['name'])
        self.assertEqual(definition['restart_source']['run_high_order_chi2'],
                         min(run['high_order']['chi2'] for run in self.ledger['runs']))
        np.testing.assert_array_equal(driver.start_values(self.context, definition), self.ledger['runs'][best]['endpoint'])
        self.assertTrue(definition['restart_ledger_gate']['passed'])

    def test_refusal_when_the_ledger_hash_gate_fails(self):
        changes = [('input_sha256', 'data/vector_sector/pdg2024.json'),
                   ('source_sha256', 'scripts/fit_babar_kkpi_global_vector_sector.py'),
                   ('source_hash_gate', 'reference_ledger_sha256')]
        for key, entry in changes:
            ledger = json.loads(json.dumps(self.ledger))
            ledger[key][entry] = '0'*64
            with self.subTest(key=key), self.assertRaises(ValueError):
                driver.restart_definition(self.model, self.context, self.write(ledger), self.gate)

    def test_exempt_driver_hash_is_reported(self):
        ledger = json.loads(json.dumps(self.ledger))
        ledger['source_sha256'][driver.RESTART_GATE_EXEMPT_SOURCES[0]] = '0'*64
        result = driver.restart_ledger_gate(ledger, self.gate)
        self.assertEqual(result['changed_exempt_sources'], list(driver.RESTART_GATE_EXEMPT_SOURCES))

    def test_refusal_of_another_study_or_bad_endpoint(self):
        other = json.loads(json.dumps(self.ledger))
        other['study'] = 'other'
        outside = json.loads(json.dumps(self.ledger))
        for run in outside['runs']:
            run['endpoint'][6] = -1.  # G_V below its lower bound
        for ledger in (other, outside):
            with self.assertRaises(ValueError):
                driver.restart_definition(self.model, self.context, self.write(ledger), self.gate)

    def test_stored_chi2_check(self):
        definition = dict(restart_source=dict(fit_quadrature=dict(energy=2, pair_per_segment=16, angle_per_segment=16),
                                              run_fit_order_chi2=100.))
        self.assertTrue(driver.restart_chi2_check(definition, 100., (2, 16, 16))['compared'])
        self.assertFalse(driver.restart_chi2_check(definition, 50., ORDERS)['compared'])
        with self.assertRaises(ValueError):
            driver.restart_chi2_check(definition, 100.001, (2, 16, 16))

    def test_restart_dry_run_without_optimizer(self):
        with mock.patch.object(sensitivity, 'least_squares', forbidden_optimizer), \
                mock.patch.object(joint_fit, 'least_squares', forbidden_optimizer), \
                mock.patch.object(driver, 'run_start', forbidden_optimizer):
            summary = driver.dry_run(ORDERS, restart_from=LEDGER, output=driver.RESTART_OUTPUT)
        start = summary['restart_start']
        self.assertFalse(summary['optimizer_called'])
        self.assertEqual(start['degrees_of_freedom'], 43)
        self.assertAlmostEqual(sum(block['chi2'] for block in start['blocks'].values()), start['chi2'], places=8)
        self.assertEqual(len(start['odd_rows']), 12)
        self.assertEqual(start['odd_rows'][4]['label'], 'etap_omega_gamma branching_fraction')

    def test_main_restart_records_cap_and_fresh_checkpoint(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        output = str(Path(directory.name)/'restart.json')
        calls = []

        def fake_run(definition, context, settings, checkpoint_path=None):
            calls.append((definition, settings, checkpoint_path))
            return dict(definition, optimizer_settings=dict(settings), state='error', accepted=False)
        with mock.patch.object(driver, 'run_start', fake_run), mock.patch('builtins.print'):
            driver.main(['--restart-from', LEDGER, '--max-nfev', '12000', '--output', output])
        definition, settings, checkpoint = calls[0]
        self.assertEqual(len(calls), 1)
        self.assertEqual(settings['max_nfev'], 12000)
        self.assertTrue(checkpoint.startswith(output+'.parts/'))
        written = json.loads(Path(output).read_text())
        self.assertEqual(written['optimizer_settings']['max_nfev'], 12000)
        self.assertEqual(written['mode'], 'restart')
        self.assertTrue(written['restart_stored_chi2_check']['compared'])
        self.assertEqual(written['starts'][0]['start'], definition['start'])
        self.assertIsNone(written['selected_run'])


class StepSettings(unittest.TestCase):
    """x_scale and Jacobian choices, their mapping to least_squares, the trace and the recorded settings."""

    @classmethod
    def setUpClass(cls):
        cls.context = sensitivity.accepted_context()
        cls.model = driver.make_models((ORDERS,))[0]
        cls.start = driver.endpoint_by_identifier(cls.context, driver.BEST)

    def recorded_call(self, module, function, *arguments):
        calls = []

        def recorder(fun, x0, **keywords):
            calls.append((fun, x0, keywords))
            raise ValueError('stop')
        with mock.patch.object(module, 'least_squares', recorder):
            record = function(*arguments)
        self.assertEqual(record['state'], 'error')
        return calls[0]

    def test_default_call_equals_the_sensitivity_refit(self):
        scales = self.context['scales']
        _, x0, mine = self.recorded_call(driver, driver.refit, self.model, self.start, scales,
                                          driver.DEFAULT_SETTINGS)
        _, x0_reference, reference = self.recorded_call(sensitivity, sensitivity.refit, self.model, self.start, {},
                                                        scales, driver.OPTIMIZER_SETTINGS)
        self.assertEqual(set(mine), set(reference))
        np.testing.assert_array_equal(x0, x0_reference)
        np.testing.assert_array_equal(mine['x_scale'], reference['x_scale'])
        np.testing.assert_array_equal(mine['bounds'], reference['bounds'])
        np.testing.assert_array_equal(mine['jac'](x0), reference['jac'](x0))
        for key in driver.OPTIMIZER_SETTINGS:
            self.assertEqual(mine[key], reference[key])
        self.assertNotIn('diff_step', mine)

    def test_scipy_choices(self):
        def full(values):
            return values
        free = np.arange(32)
        settings = dict(driver.DEFAULT_SETTINGS, x_scale='jac', jacobian='3-point', diff_step=1e-6)
        arguments = driver.least_squares_arguments(self.model, settings, self.context['scales'], full, free)
        self.assertEqual((arguments['x_scale'], arguments['jac'], arguments['diff_step']), ('jac', '3-point', 1e-6))
        arguments = driver.least_squares_arguments(self.model, driver.OPTIMIZER_SETTINGS, self.context['scales'],
                                                   full, free)
        np.testing.assert_array_equal(arguments['x_scale'], self.context['scales'])
        self.assertTrue(callable(arguments['jac']))

    def test_trace_and_record(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        checkpoint = Path(directory.name)/'run.progress.json'
        scales = np.asarray(self.context['scales'])
        moved = self.start+1e-3*scales
        jacobian = self.model.jacobian(self.start)

        def fake(fun, x0, callback, **keywords):
            self.assertEqual(keywords['x_scale'], 'jac')
            callback(_result(x=self.start, nit=1, nfev=1, cost=10.))
            callback(_result(x=moved, nit=2, nfev=4, cost=9.))
            return _result(x=moved, fun=fun(moved), success=False, status=0, message='cap', nfev=4, njev=2,
                           optimality=1., active_mask=np.zeros(32, dtype=int), jac=jacobian)
        settings = dict(driver.DEFAULT_SETTINGS, x_scale='jac')
        with mock.patch.object(driver, 'least_squares', fake):
            record = driver.refit(self.model, self.start, scales, settings, str(checkpoint))
        self.assertEqual(record['state'], 'finished')
        self.assertEqual((record['nfev'], record['njev']), (4, 2))
        self.assertEqual(record['trace'], str(Path(directory.name)/'run.trace.jsonl'))
        lines = [json.loads(line) for line in Path(record['trace']).read_text().splitlines()]
        self.assertEqual([line['trial_points'] for line in lines], [1, 3])
        self.assertEqual([line['chi2'] for line in lines], [20., 18.])
        self.assertEqual(lines[0]['scaled_step'], 0.)
        self.assertAlmostEqual(lines[1]['scaled_step'], 1e-3*np.sqrt(32), places=12)
        self.assertEqual(json.loads(checkpoint.read_text())['cumulative_nfev'], 4)

    def test_run_records_the_settings(self):
        settings = dict(driver.DEFAULT_SETTINGS, x_scale='jac', max_nfev=20000)
        with mock.patch.object(driver, 'refit', return_value=dict(state='error', success=False)) as refit:
            run = driver.run_start(driver.start_definitions(self.context)[0], self.context, settings,
                                   models=(self.model, self.model, self.model))
        self.assertEqual(run['optimizer_settings'], settings)
        self.assertEqual(refit.call_args.args[3], settings)


def _result(**fields):
    """Stand-in of the scipy result objects passed to the callback and returned by least_squares."""
    return OptimizeResult(**fields)


SECOND_INPUT = driver.RESTART_OUTPUT


class RestartFromRestartLedger(unittest.TestCase):
    """The restart ledger as --restart-from input: same rules, its best run as start, settings recorded."""

    @classmethod
    def setUpClass(cls):
        cls.context = sensitivity.accepted_context()
        cls.model = driver.make_models((ORDERS,))[0]
        cls.gate = driver.vpp_driver.source_hash_gate(joint_fit.GlobalLikelihood(*ORDERS, bin_block_size=4))
        cls.ledger = json.loads((driver.ROOT/SECOND_INPUT).read_text())

    def write(self, ledger):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        path = Path(directory.name)/'ledger.json'
        path.write_text(json.dumps(ledger))
        return str(path)

    def test_start_is_the_restart_endpoint(self):
        definition = driver.restart_definition(self.model, self.context, SECOND_INPUT, self.gate)
        self.assertEqual(definition['start'], self.ledger['runs'][0]['endpoint'])
        self.assertEqual(definition['restart_source']['run_index'], 0)
        self.assertEqual(definition['restart_source']['run_high_order_chi2'], self.ledger['runs'][0]['high_order']['chi2'])
        self.assertEqual(definition['restart_source']['run_optimizer_settings'], self.ledger['optimizer_settings'])
        self.assertTrue(definition['restart_ledger_gate']['passed'])

    def test_refuses_to_overwrite_the_restart_ledger(self):
        for argv in (['--restart-from', SECOND_INPUT], ['--restart-from', SECOND_INPUT, '--output', SECOND_INPUT],
                     ['--restart-from', str(driver.ROOT/SECOND_INPUT), '--output', SECOND_INPUT, '--x-scale', 'jac']):
            with self.assertRaises(SystemExit), mock.patch('sys.stderr'):
                driver.parse_arguments(argv)

    def test_refusals_hold(self):
        changes = [('study', 'other'), ('model_options', dict(isospin_quark_mass_split=False))]
        for key, value in changes:
            ledger = json.loads(json.dumps(self.ledger))
            ledger[key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                driver.restart_definition(self.model, self.context, self.write(ledger), self.gate)
        ledger = json.loads(json.dumps(self.ledger))
        ledger['input_sha256']['data/vector_sector/pdg2024.json'] = '0'*64
        with self.assertRaises(ValueError):
            driver.restart_definition(self.model, self.context, self.write(ledger), self.gate)

    def test_main_records_the_settings(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        output = str(Path(directory.name)/'restart_2.json')
        calls = []

        def fake_run(definition, context, settings, checkpoint_path=None):
            calls.append(settings)
            return dict(definition, optimizer_settings=dict(settings), state='error', accepted=False)
        argv = ['--restart-from', SECOND_INPUT, '--output', output, '--x-scale', 'jac', '--max-nfev', '20000']
        with mock.patch.object(driver, 'run_start', fake_run), mock.patch('builtins.print'):
            driver.main(argv)
        expected = dict(driver.DEFAULT_SETTINGS, x_scale='jac', max_nfev=20000)
        written = json.loads(Path(output).read_text())
        self.assertEqual(calls, [expected])
        self.assertEqual(written['optimizer_settings'], expected)
        self.assertEqual(written['runs'][0]['optimizer_settings'], expected)
        self.assertEqual(written['restart_source']['ledger'], SECOND_INPUT)
        self.assertTrue(written['restart_stored_chi2_check']['compared'])

    def test_older_part_counts_as_default_settings(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        output = str(Path(directory.name)/'restart_2.json')
        model = driver.make_models((driver.FIT_ORDERS,))[0]
        gate = driver.vpp_driver.source_hash_gate(joint_fit.GlobalLikelihood(*driver.FIT_ORDERS, bin_block_size=4))
        definition = driver.restart_definition(model, self.context, SECOND_INPUT, gate)
        parts = Path(output+'.parts')
        parts.mkdir()
        part = dict(definition, state='error', accepted=False, optimizer_settings=dict(driver.OPTIMIZER_SETTINGS))
        (parts/f'{definition["name"]}.json').write_text(json.dumps(part))
        with mock.patch.object(driver, 'run_start', forbidden_optimizer), mock.patch('builtins.print'):
            driver.main(['--restart-from', SECOND_INPUT, '--output', output])
        with self.assertRaises(ValueError), mock.patch('builtins.print'):
            driver.main(['--restart-from', SECOND_INPUT, '--output', output, '--x-scale', 'jac'])


class OddRows(unittest.TestCase):
    """Odd-row logging reproduces the residual rows (logging only)."""

    def test_odd_rows_match_the_residual(self):
        context = sensitivity.accepted_context()
        model = driver.make_models((ORDERS,))[0]
        values = driver.endpoint_by_identifier(context, driver.BEST)
        residual = model.residual(values)
        record = driver.odd_row_record(model, dict(endpoint=values.tolist(),
                                                   high_order=dict(full_residuals=residual.tolist())))
        self.assertTrue(record['valid'])
        self.assertLess(record['maximum_pull_difference_from_high_order'], 1e-9)
        np.testing.assert_array_equal(model.residual(values), residual)
        etap = record['rows'][4]
        self.assertEqual((etap['channel'], etap['unit'], etap['observed']), ('etap_omega_gamma', 'dimensionless', 0.025))


class DryRun(unittest.TestCase):
    """The dry run evaluates residuals and one Jacobian, and never calls the optimizer."""

    def test_dry_run_without_optimizer(self):
        with mock.patch.object(sensitivity, 'least_squares', forbidden_optimizer), \
                mock.patch.object(joint_fit, 'least_squares', forbidden_optimizer):
            summary = driver.dry_run(ORDERS)
        self.assertFalse(summary['optimizer_called'])
        self.assertTrue(summary['option_off_equals_baseline_bitwise'])
        self.assertEqual(len(summary['starts']), 4)
        for start in summary['starts'].values():
            self.assertEqual(start['degrees_of_freedom'], 43)
            self.assertAlmostEqual(sum(block['chi2'] for block in start['blocks'].values()), start['chi2'], places=8)
        self.assertEqual(summary['jacobian_at_best']['shape'], [75, 32])
        self.assertTrue(np.isfinite(summary['mixing_at_best']['mass_splitting_coefficient']))


if __name__ == '__main__':
    unittest.main()
