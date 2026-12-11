---
title: Light-quark mass split x_u != x_d as a switchable option of the joint vector likelihood (no new coordinate)
status: mixed
created: 2026-11-17
updated: 2026-11-17
bibtex_keys: [Alda:2026nrd, Ecker:1988te, BaBar:2007ceh, ParticleDataGroup:2024cfk]
provenance: analytical-derivation
---

# Light-quark mass split $x_u\ne x_d$ as a likelihood option

This record describes how the unequal light-quark spurion entries $x_u\ne x_d$ enter the joint vector likelihood as a switchable option (task 5.2 of `extend-joint-vector-model-diagnostics`). The physics input is the [task-5.1 derivation](joint-vector-rho-omega-mixing-and-phi-channel-split.md). **The option adds no coordinate**: the likelihood keeps the 32 baseline coordinates, their bounds and $75-32=43$ nominal degrees of freedom. The baseline likelihood, its earlier variations and `scripts/implementation/vector_sector.py` are unchanged. Fit plan: [joint-vector-isospin-quark-mass-split-fit-plan.md](joint-vector-isospin-quark-mass-split-fit-plan.md); outcome: [joint-vector-isospin-quark-mass-split-fit-outcome.md](joint-vector-isospin-quark-mass-split-fit-outcome.md).

Script: [`scripts/joint_vector_isospin_quark_mass_split_option.py`](../../../scripts/joint_vector_isospin_quark_mass_split_option.py) (class `IsospinQuarkMassSplitLikelihood`, a subclass of `VariedLikelihood`); tests: [`scripts/test_joint_vector_isospin_quark_mass_split_option.py`](../../../scripts/test_joint_vector_isospin_quark_mass_split_option.py).

```bash
.venv/bin/python scripts/joint_vector_isospin_quark_mass_split_option.py
.venv/bin/python -m unittest scripts.test_joint_vector_isospin_quark_mass_split_option
```

Minimal use:

```python
model = IsospinQuarkMassSplitLikelihood(2, 16, 16, bin_block_size=4, isospin_quark_mass_split=True)
residual = model.residual(baseline_values)   # the 32 baseline coordinates
```

## Switch

`isospin_quark_mass_split` (default `False`). Off: every method is the inherited one, and residuals and Jacobians are bitwise equal to `GlobalLikelihood`. On: the vacuum spurion is $\chi_+=\mathrm{diag}(x_u,x_d,x_s)$ instead of $\mathrm{diag}(x_l,x_l,x_s)$ in the existing mass and photon source terms. The code name `isospin_quark_mass_split` and the prose name "light-quark mass split option" are labels of the option, not new physical notation.

## Conventions and units

Conventions of Alda:2026nrd [@Alda:2026nrd]; antisymmetric-tensor vector fields [@Ecker:1988te]. GeV for masses, widths and $F_V$; GeV$^2$ for invariants, $x_q=4B_0m_q$ and mass-matrix entries; GeV$^{-1}$ for $z_V$; $e_m^V,\kappa_V$ dimensionless; residuals dimensionless. Generators $T_\rho,T_{\omega_I},T_{\phi_I}$ and the physical $T_\omega,T_\phi$ with the angle $\theta_V$ as in the [5.1 record](joint-vector-rho-omega-mixing-and-phi-channel-split.md).

## Inputs

- Operators, order, mass entries, pole components, residue shifts and $\phi\to K\bar K$ traces: [5.1 record](joint-vector-rho-omega-mixing-and-phi-channel-split.md), script `scripts/derive_rho_omega_mixing_and_phi_channel_split.py`. Its SymPy expressions (`derive()`: `neutral_mass_matrix`, `rho_omega_ideal`, `rho_phi_ideal`, `rho_omega_physical`, `rho_phi_physical`, `charged_mass_squared`; `first_order_pole_component()`) are imported and converted to numerical functions; no formula is retyped.
- Spurion $x_u,x_d,x_s=(0.026272,\,0.046960,\,0.943684)$ GeV$^2$: $4\times$ `B0mq_gev2` of `data/vector_sector/alda_2026nrd_arxiv_v1.json` for $x_u,x_d$ and the baseline $x_s$ ([Alda:2026nrd inputs](alda-neutral-amplitude-inputs.md)); their mean equals the baseline $x_l$ to $10^{-12}$ (tested).
- Photon residues: `source_residues` of `scripts/implementation/vector_sector.py`, the function the baseline uses, called with $\mathrm{diag}(x_u,x_d,x_s)$.
- Baseline likelihood and BaBar amplitude: [babar-kkpi-global-vector-sector-fit-baseline.md](babar-kkpi-global-vector-sector-fit-baseline.md), [joint-vector-likelihood-variation-options.md](joint-vector-likelihood-variation-options.md); BaBar $KK\pi$ data [@BaBar:2007ceh]; PDG rows [@ParticleDataGroup:2024cfk].

## Order

Tree level; first order in $x_u-x_d$; the mass terms at order $e^0$ and linear in $\chi_+$; the photon couplings at order $e$; $y_V=0$ (its baseline value). This is the order of the 5.1 derivation.

## Method, step by step

1. **Mass entries.** From $-e_m^V\langle VV\chi_+\rangle+\frac{\kappa_V}{4}\langle V\rangle\langle V\chi_+\rangle$ (5.1 Step 1):
   $$(\mathcal M_V^2)_{\rho\omega_I}=(x_u-x_d)\Big(\frac{\kappa_V}{2}-2e_m^V\Big),\qquad(\mathcal M_V^2)_{\rho\phi_I}=\frac{\kappa_V(x_u-x_d)}{2\sqrt2},$$
   rotated to the physical $\omega,\phi$ with $\theta_V$. The diagonal entries, the $\omega,\phi$ masses and $\theta_V$ are those of the baseline (exact for this Lagrangian). $e_m^V$ is calibrated as in the 5.1 numbers, from $m_\rho$ and the isospin-average $K^*$ mass: $e_m^V=(m_\rho^2-m_{K^*}^2)/[2(x_s-x_l)]$, obtained by solving the 5.1 charged masses $m_{\rho^\pm}^2-(m_{K^{*+}}^2+m_{K^{*0}}^2)/2=m_\rho^2-m_{K^*}^2$ for $e_m^V$; $M_V^2=m_\rho^2+4e_m^Vx_l$.
2. **Pole components.** With $\tilde m_V^2=m_V^2-im_V\Gamma_V$ (constant widths from the shared total-width coordinates), the $\rho^0$ component of the physical $\omega$ is $(\mathcal M_V^2)_{\rho\omega}/(\tilde m_\omega^2-\tilde m_\rho^2)$ and that of $\phi$ is $(\mathcal M_V^2)_{\rho\phi}/(\tilde m_\phi^2-\tilde m_\rho^2)$ (5.1 Step 2). The physical $\rho^0$ carries the opposite $\omega$ and $\phi$ components (the same first-order residue with the two states exchanged; checked against an exact complex eigenvector in the tests). The 5.1 leptonic estimate kept only the $\omega$ component of $\rho^0$; the option also keeps the $\phi$ component (first order, about $0.2\%$ of $\Gamma(\rho\to e^+e^-)$).
3. **Residues.** The physical residues are `source_residues` with $\mathrm{diag}(x_u,x_d,x_s)$: $\delta R_\rho=z_V(x_u-x_d)/(3\sqrt2)$, $\delta R_{\omega_I}=z_V(x_u-x_d)/\sqrt2$, $\delta R_{\phi_I}=0$ at $y_V=0$ (5.1 Step 3). The pole residues are the residues of the mixed states (complex).
4. **Leptonic widths** ($\rho,\omega,\phi$ rows): the baseline formula with $|R|^2$ of the complex pole residues (5.1 assumption 6).
5. **Odd rows** (12 rows): the external neutral vector of each radiative row is the mixed state, so the amplitude is complex and the rate is $|A|^2$; the analytic odd-coefficient derivatives become $2\,\mathrm{Re}(A^*\partial A)$. The photon–vector response at $s=0$ contains the shifted residues and the first-order off-diagonal propagator $-(\mathcal M_V^2)_{\rho V}/(m_\rho^2m_V^2)$ (SymPy, function `first_order_offdiagonal_propagator`), without widths at $s=0$ as in the baseline response. The contraction of `FastChannels` is used with complex vector components (function `mixed_neutral_row`); rows that depend only on the response use `FastChannels` itself with a sector whose residues reproduce the response.
6. **$\phi\to K^+K^-,K^0\bar K^0$**: the baseline predictions times $|\langle T[K,\bar K]\rangle|^2$ of $T_\phi$ plus its $\rho^0$ component over the baseline trace squared (5.1 Step 4).
7. **BaBar current** (45 rows): isovector insertion factor $\sqrt2R_\rho=F_l+z_V(x_u-x_d)/3$, isoscalar factors $3\sqrt2R_{\omega_I}=F_l+3z_V(x_u-x_d)$ and $-3R_{\phi_I}=F_s$. **No copy of the baseline amplitude**: the baseline method receives a state whose $(F_V,z_V)$ give `light` $=3\sqrt2R_{\omega_I}$ and `strange` $=-3R_{\phi_I}$, and the $\rho$ propagator at the $e^+e^-$ invariant, used only in `source_rho` (also in the $a_2$ tensor term), is multiplied by $\sqrt2R_\rho/(3\sqrt2R_{\omega_I})$ through a temporary replacement of `running_propagator`, restored afterwards.
8. **Jacobian**: inherited, 32 columns; the analytic odd columns come from step 5 and the BaBar derivative block from step 7.

## Approximations and choices (labelled)

- **First order in $x_u-x_d$** (approximation, 5.1 assumption 1). Order-$e^2$ photon exchange between vectors, the direct $\gamma^*\to K^+K^-$ term, local electromagnetic terms and Coulomb corrections are omitted (5.1 assumption 4).
- **Constant on-shell widths in the mixing denominators** (approximation, 5.1 assumption 2).
- **Meaning of $m_{K^*}$ kept** (choice). The coordinate $m_{K^*}$ remains the isospin-average $K^*$ mass, compared with the $K^{*\pm}$ PDG mass row and used in the $K^*$ widths and the BaBar $K^*$ propagators, as in the baseline. The $K^{*+}-K^{*0}$ split predicted by $x_u\ne x_d$ ($-2.46$ MeV at the endpoint, 5.1 Step 6) is not propagated to these rows. Reading $m_{K^*}$ as the $K^{*+}$ mass instead would change $e_m^V$ by $1.15\%$ (5.1 Step 1) and, through it, the $\omega,\phi$ diagonal entries.
- **No mixing in the BaBar propagators** (approximation). The $\rho^0$–$\omega$ and $\rho^0$–$\phi$ off-diagonal propagators are not added to the BaBar current; the 5.1 estimate is $0.4\%$ of the diagonal one at $\sqrt s=1.37$ GeV. Only the residue shifts enter there.
- The pseudoscalar spurion of the odd rows (`tree['pi0']['chi']`) already has $x_u\ne x_d$ in the baseline; it is unchanged.
- Only the baseline source hypothesis, mass branch, regulator and fixed poles are supported with the option on; other combinations are refused.

## Rows affected and values at the best endpoint

At `basin_probes/even_shared_widths` (printed by the script): $e_m^V=-0.10603$; $(\mathcal M_V^2)_{\rho\omega_I}=-4.865\times10^{-3}$, $(\mathcal M_V^2)_{\rho\phi_I}=-3.38\times10^{-4}$, $(\mathcal M_V^2)_{\rho\omega}=-4.810\times10^{-3}$, $(\mathcal M_V^2)_{\rho\phi}=-7.99\times10^{-4}$ GeV$^2$; $\rho^0$ component of $\omega$ $-0.0047+0.0443i$, of $\phi$ $(-1.72+0.43i)\times10^{-3}$; residues $(R_\rho,R_\omega,R_\phi)$ from $(0.11062,0.03183,0.05452)$ to $(0.11145,0.03432,0.05476)$ GeV, pole-residue moduli $(0.11172,0.03416,0.05457)$ GeV; BaBar factors isovector $0.15762$, light isoscalar $0.16705$, strange $-0.15374$ GeV (baseline $0.15644$, $0.15644$, $-0.15374$).

Rows changed: the 12 odd rows, the three leptonic widths, the two $\phi\to K\bar K$ rows and the 45 BaBar rows. Bitwise unchanged: the four mass rows, the seven shared-width rows and the two normalization constraints (tested). The largest change at fixed coordinates is in $\eta'\to\omega\gamma$ (pull $-0.72\to-15.7$ at $(2,16,16)$); the response at $s=0$ (residue shifts and the off-diagonal propagator) causes it, not the external-state mixing. Dry-run numbers per block: [fit plan](joint-vector-isospin-quark-mass-split-fit-plan.md).

## Verification (run 2026-11-17)

`scripts.test_joint_vector_isospin_quark_mass_split_option`: 20 tests pass (orders $(1,3,4)$, best accepted endpoint).
- Option off: residual and Jacobian bitwise equal to `GlobalLikelihood` with four-bin blocks; residual and BaBar derivative block bitwise equal with full grids.
- No new coordinate: names and bounds equal to the baseline, 32 Jacobian columns, $75-32=43$; incompatible options refused.
- Symmetric limit $x_u=x_d=x_l$: the mass matrix has zero $\rho$ off-diagonal entries, $\rho$ entry $m_\rho^2$, and the $\omega_I,\phi_I$ block equal to the fit's `MASS_KERNEL` ($10^{-13}$), whose eigenvalues give the fit's $\omega,\phi$ masses ($10^{-12}$); the full residual equals the baseline to $10^{-10}$.
- With the split: diagonal entries unchanged; off-diagonal entries, $e_m^V$, $\theta_V$ and both pole components equal the 5.1 `evaluate()` numbers and the 5.1 closed forms ($10^{-12}$–$10^{-14}$).
- Residue shifts equal the 5.1 symbolic shifts; residues equal the 5.1 symbolic residues; ideal basis equals the 5.1 generators; BaBar factors equal $F_l+z_V(x_u-x_d)/3$, $F_l+3z_V(x_u-x_d)$, $F_s$.
- Each cached BaBar insertion equals propagator times shifted residue, assembled independently (helper of the 4.2 tests), and `running_propagator` is restored.
- $\Gamma(\omega\to e^+e^-)$ change equals the 5.1 value $+15.1\%$ within $2\times10^{-3}$; the $\phi$ prediction factors equal the 5.1 factors ($10^{-12}$) and the $\phi$ block $\chi^2=19.623$ equals the 5.1 value.
- Response at $s=0$: first order against the exact inverse of the $3\times3$ mass matrix, remainder below $2\%$ of the first-order change (expected about $|(\mathcal M_V^2)_{\rho\omega}|/m_\rho^2=0.8\%$); SymPy off-diagonal propagator.
- Only the expected rows change.

Also rerun and passing: `scripts.test_derive_rho_omega_mixing_and_phi_channel_split` (13 tests), `scripts.test_joint_vector_double_trace_singlet_source_option` (17 tests).

Not checked: any refit; mixing in the BaBar propagators; the $K^{*\pm}$/$K^{*0}$ mass split in the mass and width rows; order-$e^2$ isospin breaking.
