---
title: U(3) VVP coupling dependence of pole residues and dilepton widths
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Kampf:2011ty, Ruiz-Femenia:2003jdx, Messerli:2025rnv]
provenance: analytical-derivation
---

# U(3) VVP coupling dependence of pole residues and dilepton widths

## Inputs and assumptions

The operator definitions and the short-distance constraint on $d_1+8d_2$ are from [the VVP extract](../../extracts/Ruiz-Femenia:2003jdx/vvp-three-pseudoscalar.md) [@Ruiz-Femenia:2003jdx]. The octet dictionary $\kappa_2^{VV}=d_1/8+d_2$ is recorded in [the short-distance extract](../../extracts/Kampf:2011ty/short-distance-constraints-and-couplings.md) [@Kampf:2011ty]. The anomalous $U(3)$ equation of motion and the separate $\mathcal O_{14}^V$ and $\mathcal O_2^{VV}$ source differences are inputs from [the existing mapping](alp-kampf-tff-mapping.md).

Use the leading-order neutral-meson mass matrix and phase conventions of [the TFF library](alp-doubly-virtual-tff-library.md) [@Alda:2026nrd]. Take $N_c=3$, $f_\pi=0.093\,\mathrm{GeV}$, $M_V=0.77526\,\mathrm{GeV}$, $F_V=0.1463\,\mathrm{GeV}$, $\delta_{\rm BL}=\delta_A=0$ and vanishing OZI-suppressed couplings. For the real-photon pole exercise all vector masses are equal to $M_V$. The $U(3)$ extension leaves $d_2$ free while keeping $d_1+8d_2=8\kappa_2^{VV}$ fixed. This is a conditional tree-level sensitivity, not a probability distribution or an uncertainty interval. Other operators and coefficients are held fixed.

## Method

For the stated source convention $\bm{\chi_-}=-ia\bm{Y_a}$, the linearized $U(3)$ equation of motion is

$$
\nabla^\mu\bm{u_\mu}=\frac{i}{2}\bm{\chi_-}-aZ_a\bm{1}
=\frac{a}{2}(\bm{Y_a}-2Z_a\bm{1})=-am_a^2\bm{U_a}.
$$

Consequently $\bm{Y_a}+2m_a^2\bm{U_a}-2Z_a\bm{1}=0$. The coefficient of $aZ_a$ in the first equation has no extra factor of $i$. SymPy performs this substitution in the script.

The existing mapping gives $\Delta B_{ij}=64\kappa_2^{VV} Z_P\delta_{ij}$ for replacing the derivative source by the genuine $\chi_-$ source in the complete $\mathcal O_2^{VV}$ coefficient. With universal vector-photon residues, $\sum_i\langle T_i Q\rangle^2=\operatorname{tr}(Q^2)=2/3$. Thus the corresponding real-photon shift is

$$
\Delta F_{P\gamma\gamma}(0,0)=\frac{128 F_V^2 Z_P\kappa_2^{VV}}{3M_V^4}.
$$

Starting from $d_2=0$, keeping $d_1+8d_2$ fixed, and replacing only the genuine $d_2$ part gives

$$
F_{P\gamma\gamma}(0,0;d_2)-F_{P\gamma\gamma}(0,0;0)
=\frac{128 F_V^2 Z_P}{3M_V^4}d_2.
$$

The full bare-source difference in the earlier mapping includes the distinct single-vector contribution from $\mathcal O_{14}^V$. Its real-photon contribution is $N_cZ_P/(6\pi^2M_V^2)$ in the stated limit. Therefore its bare-source table cannot be read as varying only $d_2$.

## Results

The script evaluates the unrounded pole sources and the fixed combination $d_1+8d_2=0.0828556$. Form factors are in $\mathrm{GeV}^{-1}$.

| State | $d_2=0$ | $d_1=0$ at fixed $d_1+8d_2$ | Bare insertion in both operators | Coefficient of $d_2$ |
|---|---:|---:|---:|---:|
| $\pi^0$ | 0.277513 | 0.276058 | 0.271373 | -0.140526 |
| $\eta$ | 0.270349 | 0.218321 | 0.050832 | -5.023426 |
| $\eta'$ | 0.259339 | 0.114081 | -0.353542 | -14.025163 |

For illustration, matching the positive branch of the magnitude quoted in `Messerli:2025rnv` Eq. (3.2), $F_{\eta'\gamma\gamma}=0.3437\,\mathrm{GeV}^{-1}$ alone requires $d_2=-0.006015$ and $d_1=0.130975$ at the specified $F_V$. This is a linear extrapolation, with $d_2$ outside the interval between $d_2=0$ and $d_1=0$. It is not a simultaneous fit to the other pole residues or a determination of allowed couplings. Independent assumptions, singlet operators, low-energy matching and other observables can impose further constraints.

At $d_2=0$, the mass-dependent term reduces the WZW value by $0.574\%$, $7.692\%$, and $28.903\%$ for $\pi^0$, $\eta$ and $\eta'$ respectively. At $m_a=1\,\mathrm{GeV}$, the same term is $-31.51\%$ of the WZW contribution. Multiplying its coefficient by $1\pm0.2$ changes the real-photon amplitude by $\mp9.20\%$ relative to the baseline when the WZW trace is nonzero. This is a diagnostic variation, not an estimated uncertainty. Changes in that term or in $d_2$ are absent from the existing dilepton uncertainty tables. The following conditional loop calculations do not determine statistical uncertainties.

## Conditional dilepton sensitivity

The existing [loop implementation](alp-gluophilic-lepton-pair-loop.md) is evaluated for the gluophilic choice $c_G=1$, $f_a=1000\,\mathrm{GeV}$, Hypothesis 2, matching A, $s_m=1.5\,\mathrm{GeV}^2$, $\delta_{\rm BL}=\delta_A=0$ and zero OZI couplings. It uses split vector masses, dispersive $\rho$ and dressed $\omega,\phi$, with all other default inputs fixed. No change of the asymptotic term is assumed. The change to the double-vector coefficient at fixed $d_1+8d_2$ is $\Delta B_{ij}=64d_2Z_a\delta_{ij}$. The second diagnostic multiplies only the existing $f_\pi^2m_a^2\langle T_iT_jU_a\rangle/F_V^2$ term by $0.8$ or $1.2$. Both changes are separately applied to the spectral decomposition, including its real-photon normalization.

| $m_a$ [GeV] | Channel | Baseline $\Gamma$ [GeV] | $d_2=-0.006015$ | Mass term $\times0.8$ | Mass term $\times1.2$ |
|---:|:---:|---:|---:|---:|---:|
| 0.85 | $e^+e^-$ | $9.04041\times10^{-22}$ | $+40.42\%$ | $+8.95\%$ | $-8.57\%$ |
| 0.85 | $\mu^+\mu^-$ | $6.83990\times10^{-19}$ | $+38.60\%$ | $+8.67\%$ | $-8.31\%$ |
| 1.00 | $e^+e^-$ | $7.63109\times10^{-21}$ | $+75.26\%$ | $+15.03\%$ | $-13.98\%$ |
| 1.00 | $\mu^+\mu^-$ | $4.95663\times10^{-18}$ | $+73.01\%$ | $+14.72\%$ | $-13.69\%$ |

Percentages are changes relative to the baseline width. The illustrative $d_2$ value follows from the degenerate-vector pole exercise above and is not fitted in the split or dressed scheme. The $20\%$ coefficient variation is a diagnostic choice, not a measured uncertainty. The samples do not establish an allowed range or a combined uncertainty. The absolute predictions and their dependence on the matching model remain conditional on the assumptions documented in [the TFF library](alp-doubly-virtual-tff-library.md).

At the leading-order $\eta'$ pole, switching narrow to dressed $\omega,\phi$ with a dispersive $\rho$ leaves $F(0,0)=0.27391077\,\mathrm{GeV}^{-1}$ by the normalized propagator prescription. It changes $\operatorname{Re}\mathcal A_e$ from $46.11044$ to $46.05755$ and $\operatorname{Re}\mathcal A_\mu$ from $2.84650$ to $2.82434$. These are predictions in the retained model, not an independent validation of its spectral functions.

The [asymptotic form factor note](alp-axial-asymptotic-tff.md#singly-virtual-coefficient-and-asymptotic-branch-point) documents the separate high-energy comparisons in the same script.

## Verification

The [executable calculation](../../../scripts/derive_u3_vvp_coupling_sensitivity.py) uses the source conventions above.

Run

```text
.venv/bin/python scripts/derive_u3_vvp_coupling_sensitivity.py
.venv/bin/python scripts/derive_u3_vvp_coupling_sensitivity.py --test
.venv/bin/python scripts/derive_u3_vvp_coupling_sensitivity.py --loop
.venv/bin/python scripts/derive_u3_vvp_coupling_sensitivity.py --loop --refine
.venv/bin/python scripts/derive_u3_vvp_coupling_sensitivity.py --pole
```

SymPy checks the factors of $i$ and derives the separate single- and double-vector shifts and the $d_2$ coefficient. The tests verify their sum, the $d_2$ dependence, and the previously recorded $\eta'$ pole values. Doubling the vector spectral quadrature at $m_a=1\,\mathrm{GeV}$ changes the central dimuon width from $4.95663053$ to $4.95663075$ in units of $10^{-18}\,\mathrm{GeV}$ and leaves the listed percentage changes stable at the displayed precision. This is a local convergence check, not a complete numerical uncertainty estimate. This calculation uses the previous mapping as an input and does not independently rederive its operator contractions.
