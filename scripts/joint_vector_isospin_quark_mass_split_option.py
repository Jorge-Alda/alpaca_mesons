"""Switchable light-quark mass split x_u != x_d in the joint vector likelihood (no new coordinate).

Run: .venv/bin/python scripts/joint_vector_isospin_quark_mass_split_option.py
(prints, at the best accepted endpoint, the rho0-omega_I and rho0-phi_I mass
entries, the rho0 components of the physical omega and phi, the photon pole
residues and the BaBar source factors; no fit is run).

Task 5.2 of extend-joint-vector-model-diagnostics. Physics input: the task-5.1
record memory/rcht/odd-parity/joint-vector-rho-omega-mixing-and-phi-channel-split.md
and its script derive_rho_omega_mixing_and_phi_channel_split.py, whose SymPy
expressions are imported and turned into numerical functions here (nothing is
retyped). The baseline likelihood (fit_babar_kkpi_global_vector_sector.py), the
variations (joint_vector_likelihood_options.py) and implementation/vector_sector.py
are not modified; their SHA-256 values are checked by the earlier ledgers.

Option isospin_quark_mass_split (default False). When True, the vacuum spurion
is chi_+ = diag(x_u, x_d, x_s) with x_u != x_d (Alda:2026nrd arXiv-v1 central
values x_q = 4 B_0 m_q) instead of diag(x_l, x_l, x_s), in
  * the mass terms -e_m^V <V V chi_+> + kappa_V/4 <V><V chi_+>: they add the
    entries (M_V^2)_{rho omega_I} = (x_u - x_d)(kappa_V/2 - 2 e_m^V) and
    (M_V^2)_{rho phi_I} = kappa_V (x_u - x_d)/(2 sqrt2); the diagonal entries,
    the omega, phi masses and theta_V are those of the baseline (exact for this
    Lagrangian, 5.1 Step 1). e_m^V is calibrated as in 5.1 from m_rho and the
    isospin-average K* mass: e_m^V = (m_rho^2 - m_K*^2)/(2 (x_s - x_l));
  * the photon source z_V <V {chi_+, f_+}> (y_V = 0, its baseline value): the
    residues are vector_sector.source_residues with diag(x_u, x_d, x_s),
    shifting R_rho by z_V (x_u - x_d)/(3 sqrt2) and R_omega_I by
    z_V (x_u - x_d)/sqrt2 (5.1 Step 3).
Order: tree level, first order in x_u - x_d, masses at order e^0, photon
couplings at order e. The rho0 mixing is applied at first order as pole
components (5.1 Step 2), with constant on-shell widths m^2 - i m Gamma:
  c_omega = (M^2)_{rho omega}/(mt_omega^2 - mt_rho^2),
  c_phi   = (M^2)_{rho phi}/(mt_phi^2 - mt_rho^2),
physical states omega + c_omega rho0, phi + c_phi rho0,
rho0 - c_omega omega - c_phi phi.

Rows changed when the option is on (other rows are the inherited ones):
  * rho, omega, phi leptonic widths: |pole residue|^2 with complex residues;
  * the 12 odd rows: the external neutral vector is the mixed state (complex
    amplitude, rate |A|^2), and the photon-vector response at s = 0 contains
    the shifted residues and the first-order off-diagonal propagator
    -delta/(m_rho^2 m_V^2) (zero width at s = 0, as in the baseline response);
  * phi -> K+K- and K0 K0bar: flavor traces of phi + c_phi rho0, squared modulus;
  * the 45 BaBar rows: isovector insertion factor sqrt2 R_rho, isoscalar
    factors 3 sqrt2 R_omega_I and -3 R_phi_I. Implemented without a copy of the
    baseline amplitude: the baseline method receives a state whose F_V, z_V
    give light = 3 sqrt2 R_omega_I and strange = -3 R_phi_I, and the rho
    propagator at the e+e- invariant (used only in source_rho) is multiplied
    by sqrt2 R_rho / (3 sqrt2 R_omega_I).
Coordinates, bounds and degrees of freedom are unchanged: 32 coordinates,
75 rows, 43 nominal degrees of freedom.

Approximations and choices (labelled):
  * First order in x_u - x_d; order-e^2 photon exchange between vectors, the
    direct gamma* -> K+K- term and Coulomb corrections omitted (5.1 assumption 4).
  * Constant on-shell widths in the mixing denominators (5.1 assumption 2).
  * The coordinate m_K* keeps its baseline meaning (isospin-average mass,
    compared with the K*+- PDG mass row and used in the K* widths and BaBar
    K* propagators); the predicted K*+ - K*0 split from x_u != x_d
    (-2.46 MeV at the endpoint, 5.1 Step 6) is not propagated to those rows.
  * rho0-omega and rho0-phi off-diagonal propagators are not added to the BaBar
    current (5.1 Step 6 estimate: 0.4% of the diagonal one at 1.37 GeV);
    only the residue shifts enter there.
  * Only the baseline source hypothesis, mass branch, regulator and fixed poles
    are supported with the option on.

Units: GeV for masses, widths, F_V; GeV^2 for invariants, x_q and mass-matrix
entries; GeV^-1 for z_V; residuals dimensionless. Conventions of Alda:2026nrd.
"""
import functools
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import calibrate_odd_low_energy as calibration  # noqa: E402
import derive_rho_omega_mixing_and_phi_channel_split as mixing_derivation  # noqa: E402
import fit_babar_kkpi_global_vector_sector as joint_fit  # noqa: E402
import joint_vector_likelihood_options as options_module  # noqa: E402
from fit_babar_kkpi_g_coefficients import CHANNELS  # noqa: E402

RUNNING_PROPAGATOR = joint_fit.running_propagator
VECTOR_SECTOR = calibration.J.module('vector_sector')
IDEAL_BASIS = VECTOR_SECTOR.physical_generators(0.)


def first_order_offdiagonal_propagator():
    """Off-diagonal element of [[a - s, delta], [delta, b - s]]^-1 at first order in delta.

    Returns the SymPy expression -delta/((a - s)(b - s)) and its symbols (a, b, delta, s).
    """
    a, b, delta, s, small = sp.symbols('a b delta s small')
    propagator = sp.Matrix([[a-s, small*delta], [small*delta, b-s]]).inv()
    first_order = sp.simplify(sp.diff(propagator[0, 1], small).subs(small, 0))
    assert sp.simplify(first_order+delta/((a-s)*(b-s))) == 0
    return first_order, (a, b, delta, s)


@functools.lru_cache(maxsize=1)
def mixing_functions():
    """Numerical functions built from the task-5.1 SymPy results.

    Keys: 'rho_omega_ideal', 'rho_phi_ideal' (x_u, x_d, e_m^V, kappa_V);
    'rho_omega_physical', 'rho_phi_physical' (x_u, x_d, e_m^V, kappa_V, theta_V);
    'neutral_mass_matrix' (x_u, x_d, x_s, M_V^2, e_m^V, Delta_V, kappa_V), 3x3 in
    (rho0, omega_I, phi_I); 'mass_splitting_coefficient' (rho_minus_kstar_average,
    x_u, x_d, x_s), the isospin-average calibration of e_m^V from the 5.1 charged
    masses; 'pole_component' (a, b, delta) = delta/(b - a); 'offdiagonal_propagator'
    (a, b, delta, s).
    """
    result = mixing_derivation.derive()
    x_u, x_d, x_s = mixing_derivation.x_u, mixing_derivation.x_d, mixing_derivation.x_s
    splitting = mixing_derivation.mass_splitting_coefficient
    kappa = mixing_derivation.double_trace_mass_coefficient
    angle = mixing_derivation.mixing_angle
    entries = (x_u, x_d, splitting, kappa)
    charged = result['charged_mass_squared']
    difference = sp.Symbol('rho_minus_kstar_average')
    calibration_expression = sp.solve(sp.Eq(
        charged['rho_plus']-(charged['kstar_plus']+charged['kstar_zero'])/2, difference), splitting)[0]
    component, component_symbols = mixing_derivation.first_order_pole_component()
    propagator, propagator_symbols = first_order_offdiagonal_propagator()
    matrix_symbols = (x_u, x_d, x_s, mixing_derivation.vector_mass_squared, splitting,
                      mixing_derivation.singlet_shift, kappa)
    return dict(
        rho_omega_ideal=sp.lambdify(entries, result['rho_omega_ideal'], 'numpy'),
        rho_phi_ideal=sp.lambdify(entries, result['rho_phi_ideal'], 'numpy'),
        rho_omega_physical=sp.lambdify(entries+(angle,), result['rho_omega_physical'], 'numpy'),
        rho_phi_physical=sp.lambdify(entries+(angle,), result['rho_phi_physical'], 'numpy'),
        neutral_mass_matrix=sp.lambdify(matrix_symbols, result['neutral_mass_matrix'], 'numpy'),
        mass_splitting_coefficient=sp.lambdify((difference, x_u, x_d, x_s), calibration_expression, 'numpy'),
        pole_component=sp.lambdify(component_symbols, component, 'numpy'),
        offdiagonal_propagator=sp.lambdify(propagator_symbols, propagator, 'numpy'))


def mixed_neutral_row(features, components, mass, response):
    """Odd radiative row of a neutral vector with (possibly complex) flavor components.

    The contraction of calibrate_odd_low_energy.FastChannels.__call__ for one
    neutral label, linear in the vector's components on the ideal basis
    (rho0, omega_I, phi_I); features = FastChannels.features[label], mass in
    GeV, response = photon-vector response at s = 0 on the ideal basis (GeV^-1).
    """
    direct, exchange = features
    return (components@direct[:, 0]+mass**2*(components@direct[:, 1])
            + np.einsum('i,j,ijk->k', components, response, exchange[:, :, 0])
            + mass**2*np.einsum('i,j,ijk->k', components, response, exchange[:, :, 1]))/mass


class IsospinQuarkMassSplitLikelihood(options_module.VariedLikelihood):
    """VariedLikelihood with the switchable light-quark mass split x_u != x_d.

    See the module docstring for the terms, the order, the rows changed and
    the labelled approximations. No coordinate is added.
    """

    def __init__(self, energy_order=2, pair_order=16, angle_order=16, bin_block_size=None,
                 isospin_quark_mass_split=False, **variation_options):
        super().__init__(energy_order, pair_order, angle_order, bin_block_size, **variation_options)
        self.isospin_quark_mass_split = bool(isospin_quark_mass_split)
        if self.isospin_quark_mass_split and (
                self.custom_unpack or self.regulator_factor_exponent is not None
                or self.options['pole_shift'] is not None):
            raise ValueError('isospin_quark_mass_split is implemented for the baseline source hypothesis, '
                             'mass branch, regulator and fixed poles only')
        self.spurion_diagonal = np.r_[4*np.asarray(self.alda['B0mq_gev2'][:2]), self.assumptions['xs_gev2']]
        if self.isospin_quark_mass_split:
            self.functions = mixing_functions()

    @property
    def parameter_names(self):
        """The 32 baseline coordinate names (no coordinate is added)."""
        return joint_fit.PARAMETER_NAMES

    def parameter_bounds(self):
        """Baseline optimizer bounds."""
        return joint_fit.parameter_bounds(self)

    def mass_splitting_coefficient(self, point, mk):
        """e_m^V from m_rho and the isospin-average K* mass (5.1 calibration), dimensionless."""
        up, down, strange = self.spurion_diagonal
        return float(self.functions['mass_splitting_coefficient'](point[0]**2-mk**2, up, down, strange))

    def neutral_mass_matrix(self, point, mk, spurion_diagonal=None):
        """Order-e^0 neutral mass matrix in (rho0, omega_I, phi_I), GeV^2, from the 5.1 expression.

        M_V^2 = m_rho^2 + 4 e_m^V x_l, so that the rho0 entry is m_rho^2.
        """
        up, down, strange = self.spurion_diagonal if spurion_diagonal is None else spurion_diagonal
        splitting = self.mass_splitting_coefficient(point, mk)
        vector_mass_squared = point[0]**2+2*splitting*(up+down)
        return np.array(self.functions['neutral_mass_matrix'](
            up, down, strange, vector_mass_squared, splitting, point[2], point[3]), dtype=float)

    def isospin_split(self, state):
        """First-order mixing quantities at an unpacked state.

        Returns a dict with the mixing angle theta_V (rad), e_m^V, the ideal and
        physical rho0 off-diagonal mass entries (GeV^2), the complex rho0
        components of omega and phi, the 3x3 matrix of pole-state components on
        the isospin-limit physical basis (rows rho0, omega, phi), the shifted
        physical residues and the complex pole residues (GeV), and the state
        components on the ideal basis.
        """
        point, sector, mk, _, totals = state
        up, down, _ = self.spurion_diagonal
        generators = [np.real(np.asarray(generator)) for generator in sector.generators]
        theta = float(np.arctan2(generators[2][0, 0]*np.sqrt(2), generators[2][2, 2]))
        splitting = self.mass_splitting_coefficient(point, mk)
        arguments = (up, down, splitting, point[3])
        entries = dict(
            rho_omega_ideal=float(self.functions['rho_omega_ideal'](*arguments)),
            rho_phi_ideal=float(self.functions['rho_phi_ideal'](*arguments)),
            omega=float(self.functions['rho_omega_physical'](*arguments, theta)),
            phi=float(self.functions['rho_phi_physical'](*arguments, theta)))
        masses = dict(zip(('rho', 'omega', 'phi'), sector.masses))
        complex_mass = {name: masses[name]**2-1j*masses[name]*totals[key]
                        for name, key in (('rho', 'rho0'), ('omega', 'omega'), ('phi', 'phi'))}
        component = self.functions['pole_component']
        rho_in_omega = complex(component(complex_mass['rho'], complex_mass['omega'], entries['omega']))
        rho_in_phi = complex(component(complex_mass['rho'], complex_mass['phi'], entries['phi']))
        states = np.array([[1., -rho_in_omega, -rho_in_phi], [rho_in_omega, 1., 0.], [rho_in_phi, 0., 1.]])
        residues = np.array(VECTOR_SECTOR.source_residues(
            sector.generators, np.diag(self.spurion_diagonal), point[4], point[5]))
        on_basis = np.array([[np.trace(generator@basis).real for basis in IDEAL_BASIS] for generator in generators])
        return dict(theta=theta, mass_splitting_coefficient=splitting, entries=entries,
                    rho_in_omega=rho_in_omega, rho_in_phi=rho_in_phi, states=states,
                    residues=residues, pole_residues=states@residues, baseline_components=on_basis,
                    state_components=states@on_basis, masses=masses)

    def response(self, split):
        """Photon-vector response at s = 0 on the ideal basis, GeV^-1, first order in the mixing.

        sum_i R_i T_i / m_i^2 with the shifted residues, plus
        P_{rho V} (R_rho T_V + R_V T_rho) with P_{rho V} = -delta_V/(m_rho^2 m_V^2).
        """
        masses = np.array([split['masses'][name] for name in ('rho', 'omega', 'phi')])
        components, residues = split['baseline_components'], split['residues']
        response = (residues/masses**2)@components
        propagator = self.functions['offdiagonal_propagator']
        for index, name in ((1, 'omega'), (2, 'phi')):
            offdiagonal = float(propagator(masses[0]**2, masses[index]**2, split['entries'][name], 0.))
            response = response+offdiagonal*(residues[0]*components[index]+residues[index]*components[0])
        return response

    def channel_rows(self, state, split):
        """Odd-row channels (row, offset, phase factor) with the mixed external states."""
        _, sector, mk, _, _ = state
        response = self.response(split)
        # Inherited channels for the rows that depend on the response only: a sector whose
        # residues reproduce the response through sum_i R_i T_i / m_i^2.
        masses = np.array(sector.masses)
        effective = VECTOR_SECTOR.VectorSector(
            sector.masses, sector.generators,
            tuple(masses**2*(split['baseline_components']@response)), 'isospin_quark_mass_split_response')
        channels = self.fast(effective, mk)
        index = {'rho': 0, 'omega': 1, 'phi': 2}
        for label, _, _, vector, _ in self.fast.labels:
            row = mixed_neutral_row(self.fast.features[label], split['state_components'][index[vector]],
                                    split['masses'][vector], response)
            channels[label] = dict(channels[label], row=row)
        return channels

    def old_blocks(self, values, state):
        """Inherited 28 rows; with the option on, odd rows, leptonic widths and phi -> K Kbar replaced."""
        residual, odd_jacobian, details = super().old_blocks(values, state)
        if not self.isospin_quark_mass_split:
            return residual, odd_jacobian, details
        _, sector, mk, _, totals = state
        split = self.isospin_split(state)
        channels = self.channel_rows(state, split)
        original = joint_fit.odd_representative(values[joint_fit.ODD_START:joint_fit.ODD_START+12])
        coefficients = np.array([original[key] for key in [*(f'c{i}' for i in range(1, 8)),
                                                           *(f'd{i}' for i in range(1, 5))]])
        predictions, derivatives = [], []
        for row in self.observations:
            channel = channels[row['channel']]
            gradient = channel['row']@self.embedding
            amplitude = -channel['offset']+gradient@coefficients
            factor = channel['phase_factor']/(totals[row['total_width_key']]
                                              if row['observable'] == 'branching_fraction' else 1.)
            predictions.append(factor*abs(amplitude)**2)
            derivatives.append(2*factor*np.real(np.conj(amplitude)*(gradient@self.odd_original_map)))
        odd = (np.array(predictions)-self.odd_target)/self.odd_sigma
        odd_jacobian = np.array(derivatives)/self.odd_sigma[:, None]
        leptonic = VECTOR_SECTOR.VectorSector(sector.masses, sector.generators,
                                              tuple(np.abs(split['pole_residues'])), 'pole_residue_moduli')
        even = (calibration.J.even_observables(leptonic, mk, self.assumptions)-self.even_target)/self.even_sigma
        phi_state = np.tensordot(split['state_components'][2], np.array(IDEAL_BASIS), axes=1)
        baseline_phi = np.real(sector.generators[2])
        phi_factors = [abs(phi_state[index, index]-phi_state[2, 2])**2
                       / float(baseline_phi[index, index]-baseline_phi[2, 2])**2 for index in (0, 1)]
        phi_predictions = [prediction*factor for prediction, factor
                           in zip(details['phi_branching_predictions'], phi_factors)]
        phi_residual = np.linalg.solve(self.phi_cholesky, np.array(phi_predictions)-self.phi_target)
        return (np.r_[odd, even, residual[19:26], phi_residual], odd_jacobian,
                dict(details, odd_predictions=list(map(float, predictions)),
                     phi_branching_predictions=phi_predictions))

    def source_factors(self, point):
        """BaBar insertion factors (sqrt2 R_rho, 3 sqrt2 R_omega_I, -3 R_phi_I) in GeV with x_u != x_d."""
        rho, omega, phi = VECTOR_SECTOR.source_residues(IDEAL_BASIS, np.diag(self.spurion_diagonal),
                                                        point[4], point[5])
        return np.sqrt(2)*rho, 3*np.sqrt(2)*omega, -3*phi

    def _babar_blocks_full(self, values, state, derivatives=False, channels=CHANNELS):
        """Baseline BaBar current with the isovector and isoscalar factors of x_u != x_d.

        Option off: inherited. Option on: the baseline method receives a state
        whose (F_V, z_V) give light = 3 sqrt2 R_omega_I and strange = -3 R_phi_I,
        and the rho propagator at the e+e- invariant q, used only in source_rho,
        is multiplied by sqrt2 R_rho / (3 sqrt2 R_omega_I).
        """
        if not self.isospin_quark_mass_split:
            return super()._babar_blocks_full(values, state, derivatives, channels)
        point, sector, mk, gv, totals = state
        isovector, light, strange = self.source_factors(point)
        light_spurion, strange_spurion = self.assumptions['xl_gev2'], self.assumptions['xs_gev2']
        slope = (strange-light)/(2*(strange_spurion-light_spurion))
        shifted_point = np.array(point, dtype=float)
        shifted_point[4:6] = light-2*slope*light_spurion, slope
        ratio = isovector/light

        def isovector_scaled(name, invariant, beta, mass, shared_width, reference):
            propagator = RUNNING_PROPAGATOR(name, invariant, beta, mass, shared_width, reference)
            if name == 'rho' and any(invariant is self.phase[channel]['q'] for channel in CHANNELS):
                return ratio*propagator
            return propagator

        joint_fit.running_propagator = isovector_scaled
        try:
            return super()._babar_blocks_full(values, (shifted_point, sector, mk, gv, totals),
                                              derivatives, channels)
        finally:
            joint_fit.running_propagator = RUNNING_PROPAGATOR


def endpoint_summary(model, values):
    """Mixing quantities, residues and BaBar factors at a point (JSON-ready)."""
    state = model.unpack(np.asarray(values, dtype=float))
    split = model.isospin_split(state)
    point = state[0]
    light = point[4]+2*point[5]*model.assumptions['xl_gev2']
    strange = point[4]+2*point[5]*model.assumptions['xs_gev2']
    return dict(
        spurion_gev2=model.spurion_diagonal.tolist(), mixing_angle_rad=split['theta'],
        mass_splitting_coefficient=split['mass_splitting_coefficient'],
        offdiagonal_mass_entries_gev2=split['entries'],
        rho_in_omega=[split['rho_in_omega'].real, split['rho_in_omega'].imag],
        rho_in_phi=[split['rho_in_phi'].real, split['rho_in_phi'].imag],
        isospin_limit_residues_gev=list(state[1].residues), shifted_residues_gev=split['residues'].tolist(),
        pole_residue_moduli_gev=np.abs(split['pole_residues']).tolist(),
        babar_source_factors_gev=dict(zip(('isovector', 'light_isoscalar', 'strange'),
                                          map(float, model.source_factors(point)))),
        baseline_babar_source_factors_gev=dict(light=float(light), strange=float(strange)))


def main():
    import refit_joint_vector_sensitivity as sensitivity
    model = IsospinQuarkMassSplitLikelihood(1, 3, 4, bin_block_size=4, isospin_quark_mass_split=True)
    best = sensitivity.accepted_context()['accepted'][0]
    print(json.dumps(dict(coordinate_count=len(model.parameter_names),
                          nominal_degrees_of_freedom=75-len(model.parameter_names), endpoint=best['id'],
                          **endpoint_summary(model, best['endpoint'])), indent=1, default=float))


if __name__ == '__main__':
    main()
