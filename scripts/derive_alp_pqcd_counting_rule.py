"""Derive the dimensional counting rule for exclusive ALP decays with SymPy.

Run: .venv/bin/python scripts/derive_alp_pqcd_counting_rule.py

Units and conventions
---------------------
Natural units, every dimensionful quantity is a power of GeV; metric (+---).
States are normalized relativistically, <p'|p> = 2E (2 pi)^3 delta^3(p'-p),
the amplitude is defined by <f|iT|a> = (2 pi)^4 delta^4(p_a - sum p) i M, and

    Gamma = 1/(2 m_a S) int |M|^2 dPhi_n,
    dPhi_n = (2 pi)^4 delta^4(p_a - sum p) prod_i d^3p_i / ((2 pi)^3 2 E_i),

with S the symmetry factor for identical particles.  This reproduces the
repository normalization d^2Gamma/(ds dt) = |M|^2 / (S 256 pi^3 m_a^3) of the
three-body records.

Physical inputs
---------------
* One insertion of an ALP interaction with coefficient c/f_a, where c is one
  of the dimensionless invariant couplings c_GA, c_q^AP, c_q^VS of
  Alda:2026nrd; [c/f_a] = -1.
* Hadron H_i has N_i valence constituents and leading-twist decay constant
  f_{H_i}, defined by the vacuum-to-hadron matrix element of a local operator
  made of N_i quark fields without derivatives.
* A photon or lepton in the final state is an elementary external field with
  N_i = 1. Its wave function is a polarization vector or a spinor, and it has
  no decay constant (f = 1, dimensionless).  The couplings e and g_s are
  dimensionless and do not change the power counting.

Assumptions (stated, not derived here)
--------------------------------------
* Leading power: all hadron masses, quark masses and Lambda_QCD are set to
  zero in the hard scattering, so m_a is the only scale besides the f_{H_i}.
  Amplitudes proportional to a quark mass carry extra factors m_q/m_a and are
  not covered by the rule.
* All invariant masses s_ij scale as m_a^2 (fixed ratios s_ij/m_a^2); regions
  with small sub-system masses are excluded.
* Logarithms from alpha_s(m_a) and from the scale dependence of the
  distribution amplitudes are dropped.
* The rule gives the largest possible power of m_a. Helicity selection rules
  can remove the leading term (decided in task 2.2, not here).

The mass dimension of a monomial is computed as the exponent of lambda after
rescaling every dimensionful symbol X -> lambda^[X] X.
"""

import sympy as sp

# Dimensionful symbols shared by all steps.
alp_mass = sp.Symbol("m_a", positive=True)
alp_decay_constant = sp.Symbol("f_a", positive=True)
alp_coupling = sp.Symbol("c", real=True)
rescaling = sp.Symbol("lambda", positive=True)


def show(label: str, expression) -> None:
    """Print a labelled expression with the SymPy LaTeX printer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


def mass_dimension(expression: sp.Expr, dimensions: dict) -> sp.Expr:
    """Return the mass dimension of a monomial.

    Every symbol in ``dimensions`` is rescaled by ``lambda**dimension`` and the
    exponent of ``lambda`` in the ratio to the original expression is returned.
    """
    rescaled = expression.subs(
        {symbol: rescaling**power * symbol for symbol, power in dimensions.items()},
        simultaneous=True,
    )
    ratio = sp.powsimp(sp.simplify(rescaled / expression), force=True)
    exponent = sp.simplify(sp.expand_log(sp.log(ratio), force=True) / sp.log(rescaling))
    return exponent


def derive_amplitude_dimension() -> dict:
    """Derive [|p>] and [M] for n final particles from the state normalization."""
    number_of_final_particles = sp.Symbol("n", integer=True, positive=True)
    state_dimension, amplitude_dimension = sp.symbols("d_state d_M")
    # <p'|p> = 2E (2pi)^3 delta^3: 2 [|p>] = [E] + [delta^3] = 1 - 3.
    state_solution = sp.solve(sp.Eq(2 * state_dimension, 1 - 3), state_dimension)[0]
    # <f|iT|a> = (2pi)^4 delta^4 iM: (n+1)[|p>] = [delta^4] + [M] = -4 + [M].
    amplitude_solution = sp.solve(
        sp.Eq((number_of_final_particles + 1) * state_solution, -4 + amplitude_dimension),
        amplitude_dimension,
    )[0]
    return {
        "number_of_final_particles": number_of_final_particles,
        "state_dimension": state_solution,
        "amplitude_dimension": sp.expand(amplitude_solution),
    }


def derive_decay_constant_dimension() -> dict:
    """Derive [f_H] = N_i - 1 for a hadron made of N_i quark fields.

    <0|O|H(p)> = f_H x (kinematic structure).  O is a product of N_i quark
    fields, [O] = 3 N_i / 2.  Leading twist means twist = dimension - collinear
    spin = N_i (twist one per good quark component), so the kinematic
    structure carries collinear spin N_i/2: p^+ for a meson (N_i = 2), and
    p^+ times a nucleon spinor for a baryon (N_i = 3).
    """
    valence_number = sp.Symbol("N_i", integer=True, positive=True)
    decay_constant_dimension, structure_dimension = sp.symbols("d_f d_structure")
    quark_field_dimension = sp.Rational(3, 2)
    operator_dimension = valence_number * quark_field_dimension
    state_dimension = derive_amplitude_dimension()["state_dimension"]
    structure_solution = sp.solve(
        sp.Eq(operator_dimension - structure_dimension, valence_number), structure_dimension
    )[0]
    decay_constant_solution = sp.solve(
        sp.Eq(operator_dimension + state_dimension, decay_constant_dimension + structure_solution),
        decay_constant_dimension,
    )[0]
    return {
        "valence_number": valence_number,
        "structure_dimension": structure_solution,
        "decay_constant_dimension": sp.expand(decay_constant_solution),
        "meson_decay_constant_dimension": decay_constant_solution.subs(valence_number, 2),
        "baryon_decay_constant_dimension": decay_constant_solution.subs(valence_number, 3),
    }


def derive_massless_phase_space() -> dict:
    """Derive the massless n-body phase space Phi_n = K_n m_a^(2n-4).

    Step 1: dimension counting of dPhi_n.  Step 2: two-body phase space with
    one massless and one massive (q^2) particle from the Kallen function.
    Step 3: recursion Phi_n(s) = int_0^s dq^2/(2pi) Phi_2(s; q^2, 0) Phi_{n-1}(q^2)
    with a power-law Ansatz, which fixes the power of s and K_n.
    """
    number_of_final_particles = sp.Symbol("n", integer=True, positive=True)
    # Step 1: [d^3p/(2E)] = 2 for each particle, [delta^4] = -4.
    counting_dimension = 2 * number_of_final_particles - 4

    # Step 2: Phi_2 = |p|/(4 pi sqrt(s)), |p| = sqrt(lambda(s, q^2, 0))/(2 sqrt(s)).
    invariant_mass_squared, subsystem_mass_squared = sp.symbols("s q2", positive=True)
    kallen = (invariant_mass_squared**2 + subsystem_mass_squared**2
              - 2 * invariant_mass_squared * subsystem_mass_squared)
    momentum = sp.sqrt(sp.factor(kallen)) / (2 * sp.sqrt(invariant_mass_squared))
    two_body_massive = sp.simplify(momentum / (4 * sp.pi * sp.sqrt(invariant_mass_squared)))
    two_body_massless = two_body_massive.subs(subsystem_mass_squared, 0)
    # Massless subsystem limit is approached from q2 <= s, where sqrt((s-q2)^2) = s-q2.
    two_body_kernel = sp.simplify(two_body_massive.subs(
        sp.sqrt(sp.factor(kallen)), invariant_mass_squared - subsystem_mass_squared))

    # Step 3: Ansatz Phi_{n-1}(q2) = K_{n-1} q2^k with k = n-3 >= 0.
    power_previous = sp.Symbol("k", integer=True, nonnegative=True)
    previous_constant, index = sp.symbols("K_previous j", positive=True)
    recursion_integral = sp.simplify(sp.integrate(
        two_body_kernel / (2 * sp.pi) * previous_constant * subsystem_mass_squared**power_previous,
        (subsystem_mass_squared, 0, invariant_mass_squared),
    ))
    _, s_dependence = sp.powsimp(recursion_integral).as_independent(invariant_mass_squared)
    power_of_s = sp.simplify(s_dependence.as_base_exp()[1])
    power_of_s_in_n = sp.expand(power_of_s.subs(power_previous, number_of_final_particles - 3))
    constant_ratio = sp.factor(sp.simplify(
        recursion_integral / (previous_constant * invariant_mass_squared**power_of_s)
    ).subs(power_previous, index - 3))
    phase_space_constant = sp.simplify(
        two_body_massless.subs(invariant_mass_squared, 1)
        * sp.product(constant_ratio, (index, 3, number_of_final_particles))
    )
    phase_space = phase_space_constant * alp_mass**(2 * power_of_s_in_n)
    mass_power = sp.expand(2 * power_of_s_in_n)

    # Massless Dalitz area, used to recover Phi_3 from the repository's
    # d^2 Gamma/(ds dt) = |M|^2/(256 pi^3 m_a^3) with Gamma = Phi_3 |M|^2/(2 m_a).
    first_invariant, second_invariant = sp.symbols("s_12 s_23", nonnegative=True)
    dalitz_area = sp.integrate(sp.integrate(1, (second_invariant, 0, alp_mass**2 - first_invariant)),
                               (first_invariant, 0, alp_mass**2))
    repository_three_body = sp.simplify(2 * alp_mass * dalitz_area / (256 * sp.pi**3 * alp_mass**3))
    return {
        "counting_dimension": counting_dimension,
        "two_body_massless": two_body_massless,
        "two_body_kernel": two_body_kernel,
        "recursion_integral": recursion_integral,
        "power_of_s": power_of_s_in_n,
        "phase_space_constant": phase_space_constant,
        "phase_space": phase_space,
        "mass_power": mass_power,
        "repository_three_body": repository_three_body,
        "number_of_final_particles": number_of_final_particles,
    }


def derive_general_rule() -> dict:
    """Derive M ~ (c/f_a) m_a^(4-N) prod f_{H_i} and Gamma ~ m_a^(3-2N+2n)."""
    amplitude = derive_amplitude_dimension()
    decay_constants = derive_decay_constant_dimension()
    phase_space = derive_massless_phase_space()
    number_of_final_particles = amplitude["number_of_final_particles"]
    total_valence_number = sp.Symbol("N", integer=True, positive=True)
    valence_numbers = sp.IndexedBase("N")
    particle_index = sp.Symbol("i", integer=True, positive=True)
    amplitude_mass_power = sp.Symbol("p")

    sum_of_decay_constant_dimensions = sp.Sum(
        decay_constants["decay_constant_dimension"].subs(
            decay_constants["valence_number"], valence_numbers[particle_index]),
        (particle_index, 1, number_of_final_particles),
    )
    expanded_sum = sp.expand(sum_of_decay_constant_dimensions.doit())
    sum_in_total = expanded_sum.subs(
        sp.Sum(valence_numbers[particle_index], (particle_index, 1, number_of_final_particles)),
        total_valence_number,
    ).doit()
    coupling_dimension = -1
    amplitude_power = sp.solve(
        sp.Eq(coupling_dimension + amplitude_mass_power + sum_in_total, amplitude["amplitude_dimension"]),
        amplitude_mass_power,
    )[0]
    # Gamma = |M|^2 Phi_n / (2 m_a S): powers of m_a at fixed decay constants.
    width_power = sp.expand(-1 + 2 * amplitude_power + phase_space["mass_power"].subs(
        phase_space["number_of_final_particles"], number_of_final_particles))
    width_dimension = sp.expand(-1 + 2 * amplitude["amplitude_dimension"] + phase_space["counting_dimension"].subs(
        phase_space["number_of_final_particles"], number_of_final_particles))
    width_dimension_from_monomial = sp.expand(
        2 * coupling_dimension + 2 * sum_in_total + width_power)
    return {
        "amplitude_dimension": amplitude["amplitude_dimension"],
        "state_dimension": amplitude["state_dimension"],
        "decay_constant_dimension": decay_constants["decay_constant_dimension"],
        "structure_dimension": decay_constants["structure_dimension"],
        "sum_of_decay_constant_dimensions": sum_in_total,
        "amplitude_power": amplitude_power,
        "width_power": width_power,
        "width_dimension": width_dimension,
        "width_dimension_from_monomial": width_dimension_from_monomial,
        "phase_space": phase_space,
        "symbols": {"n": number_of_final_particles, "N": total_valence_number},
    }


# Valence numbers of the final particles for each channel.  Photons and
# leptons are elementary external fields with N_i = 1 and no decay constant.
CHANNELS = {
    "a -> P P P": [("P_1", 2), ("P_2", 2), ("P_3", 2)],
    "a -> gamma P P": [("gamma", 1), ("P_1", 2), ("P_2", 2)],
    "a -> V P P": [("V", 2), ("P_1", 2), ("P_2", 2)],
    "a -> P P P P": [("P_1", 2), ("P_2", 2), ("P_3", 2), ("P_4", 2)],
    "a -> B Bbar": [("B", 3), ("Bbar", 3)],
    "a -> H_1 H_2 (two mesons)": [("H_1", 2), ("H_2", 2)],
    "a -> gamma gamma": [("gamma_1", 1), ("gamma_2", 1)],
    "a -> l+ l-": [("l^+", 1), ("l^-", 1)],
}


def channel_scaling(final_state: list, general: dict | None = None) -> dict:
    """Build the amplitude and width monomials of one channel and check [Gamma] = 1."""
    general = general if general is not None else derive_general_rule()
    symbols = general["symbols"]
    number_of_final_particles = len(final_state)
    total_valence_number = sum(valence for _, valence in final_state)
    substitutions = {symbols["n"]: number_of_final_particles, symbols["N"]: total_valence_number}

    dimensions = {alp_mass: 1, alp_decay_constant: 1}
    decay_constant_product = sp.Integer(1)
    for name, valence in final_state:
        if valence == 1:
            continue  # elementary photon or lepton: no decay constant
        decay_constant = sp.Symbol(f"f_{{{name}}}", positive=True)
        dimensions[decay_constant] = general["decay_constant_dimension"].subs(
            sp.Symbol("N_i", integer=True, positive=True), valence)
        decay_constant_product *= decay_constant

    amplitude_power = general["amplitude_power"].subs(substitutions)
    amplitude = alp_coupling / alp_decay_constant * alp_mass**amplitude_power * decay_constant_product
    symmetry_factor = sp.Symbol("S", positive=True)
    phase_space = general["phase_space"]["phase_space"].subs(
        general["phase_space"]["number_of_final_particles"], number_of_final_particles)
    width = sp.simplify(amplitude**2 * phase_space / (2 * alp_mass * symmetry_factor))
    width_power = general["width_power"].subs(substitutions)
    return {
        "n": number_of_final_particles,
        "N": total_valence_number,
        "amplitude": amplitude,
        "amplitude_dimension": mass_dimension(amplitude, dimensions),
        "expected_amplitude_dimension": 3 - number_of_final_particles,
        "width": width,
        "width_dimension": mass_dimension(width, dimensions),
        "width_power": width_power,
        "width_power_from_monomial": mass_dimension(width, {alp_mass: 1}),
    }


def derive() -> dict:
    """Run every step, print the derivation and return the results for the tests."""
    general = derive_general_rule()
    phase_space = general["phase_space"]
    print("Units: GeV. Relativistic state normalization; Gamma = int |M|^2 dPhi_n/(2 m_a S).\n")
    show("Mass dimension of a one-particle state [|p>]", general["state_dimension"])
    show("Mass dimension of the decay amplitude [M] for n final particles", general["amplitude_dimension"])
    show("Collinear spin of the leading-twist kinematic structure for N_i quark fields",
         general["structure_dimension"])
    show("Mass dimension of the decay constant [f_{H_i}]", general["decay_constant_dimension"])
    show("Sum over final particles of [f_{H_i}], with N = sum_i N_i",
         general["sum_of_decay_constant_dimensions"])
    show("Mass dimension of dPhi_n by counting", phase_space["counting_dimension"])
    show("Two-body phase space for massless particles", phase_space["two_body_massless"])
    show("Two-body phase space with one particle of mass^2 q2 (recursion factor)",
         phase_space["two_body_kernel"])
    show("Recursion integral with Phi_{n-1} = K_{previous} q2^k", phase_space["recursion_integral"])
    show("Power of s in Phi_n", phase_space["power_of_s"])
    show("Massless n-body phase space Phi_n", phase_space["phase_space"])
    show("Phi_3 from the repository Dalitz normalization", phase_space["repository_three_body"])
    show("Power p in M = (c/f_a) m_a^p prod_i f_{H_i}", general["amplitude_power"])
    show("Power of m_a in Gamma at fixed decay constants", general["width_power"])
    show("Mass dimension of Gamma from [M] and [dPhi_n]", general["width_dimension"])
    show("Mass dimension of Gamma from the monomial", general["width_dimension_from_monomial"])

    channels = {}
    for channel_name, final_state in CHANNELS.items():
        result = channel_scaling(final_state, general)
        channels[channel_name] = result
        print(f"Channel {channel_name}: n = {result['n']}, N = {result['N']}")
        show("  amplitude M", result["amplitude"])
        show("  Gamma for |M|^2 equal to the squared monomial everywhere in phase space",
             result["width"])
        show("  power of m_a in Gamma", result["width_power"])
        show("  mass dimension of Gamma", result["width_dimension"])
    general["channels"] = channels
    return general


if __name__ == "__main__":
    derive()
