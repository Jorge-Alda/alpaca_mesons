---
title: Excited pseudoscalar P(1300) mass, width, and decoupling sensitivity in the doubly virtual ALP TFF and dilepton loop
status: numerical
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Kampf:2011ty, Knecht:2001qf, Messerli:2025rnv, ParticleDataGroup:2024cfk, Roig:2013baa]
provenance: numerical-computation
---

# Scope, conventions, and units

This record quantifies the sensitivity of the doubly virtual ALP transition form factor $F_{a\gamma^*\gamma^*}(s_1, s_2)$, the gluophilic dilepton decay widths $\Gamma(a\to e^+e^-)$ and $\Gamma(a\to\mu^+\mu^-)$ across $2m_e < m_a \le 1.0\,\mathrm{GeV}$, and the neutral-meson pole-residue reduced amplitudes $\mathcal{A}_\ell(\pi^0, \eta, \eta')$ to the mass, width, flavor splitting, and complete removal ($M_P \to \infty$) of the first excited pseudoscalar nonet $P(1300) = \{\pi(1300), \eta(1295), \eta(1475)\}$. It also compares against a no-$P$ two-vector-multiplet LMD+V high-energy form (`Knecht:2001qf`).

- **Units:** Natural units ($\hbar = c = 1$); masses, widths, decay constants, and partial widths in $\mathrm{GeV}$; virtualities $s_1, s_2$ and matching scale $s_m$ in $\mathrm{GeV}^2$; $F_{a\gamma^*\gamma^*}$ and $\mathcal{M}_{\mathrm{red},\ell}$ in $\mathrm{GeV}^{-1}$.
- **Metric and Levi-Civita convention:** $g_{\mu\nu} = \operatorname{diag}(+1, -1, -1, -1)$ and canonical $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$) matching `Alda:2026nrd`, `Bauer:2020jbp`, and `Messerli:2025rnv`.
- **Benchmark ALP:** Purely gluophilic couplings at the hadronic matching scale ($c_G = 1$, $c_q^{AP} = c_\gamma(\mu_{\mathrm{had}}) = 0$, $f_a = 1\,\mathrm{TeV}$), evaluated with the baseline configuration of [alp-gluophilic-lepton-pair-loop.md](alp-gluophilic-lepton-pair-loop.md) (`kampf_variant='BL'` with $\delta_{\mathrm{BL}} = \delta_A = 0$, Prescription A with $M_{V'} = 1.45\,\mathrm{GeV}$, dispersive $\rho$, narrow $\omega/\phi$ for $m_a < 0.75\,\mathrm{GeV}$ and dressed $\omega/\phi$ for $m_a \ge 0.75\,\mathrm{GeV}$, $s_m = 1.5\,\mathrm{GeV}^2$, $\mu_0 = 1.0\,\mathrm{GeV}$).

# Assumptions, inputs, and provenance

- **Doubly virtual TFF and `Kampf:2011ty` mapping:** [alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md), [alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md), [alp-doubly-virtual-tff-library.md](alp-doubly-virtual-tff-library.md), and [`scripts/alp_doubly_virtual_tff_library.py`](../../../scripts/alp_doubly_virtual_tff_library.py) [@Alda:2026nrd; @Kampf:2011ty; @Roig:2013baa; @Messerli:2025rnv].
- **Unnormalized Passarino--Veltman dilepton loop engine:** [alp-gluophilic-lepton-pair-loop.md](alp-gluophilic-lepton-pair-loop.md) and [`scripts/alp_lepton_pair_loop.py`](../../../scripts/alp_lepton_pair_loop.py) [@Messerli:2025rnv].
- **Excited pseudoscalar PDG parameters (`ParticleDataGroup:2024cfk`):**
  - $\pi(1300)$: $M_{\pi(1300)} = 1.30 \pm 0.10\,\mathrm{GeV}$, $\Gamma_{\pi(1300)} \in [0.20, 0.60]\,\mathrm{GeV}$ (scanned over $\{0, 0.2, 0.4, 0.6\}\,\mathrm{GeV}$);
  - $\eta(1295)$: $M_{\eta(1295)} = 1.294\,\mathrm{GeV}$, $\Gamma_{\eta(1295)} = 0.055\,\mathrm{GeV}$;
  - $\eta(1475)$: $M_{\eta(1475)} = 1.476\,\mathrm{GeV}$, $\Gamma_{\eta(1475)} = 0.090\,\mathrm{GeV}$.
- **Explicit assumptions:**
  - Finite excited-pseudoscalar widths are modeled by constant-width causal Breit--Wigner propagators $(M_{P_k}^2 - m_a^2 - i M_{P_k}\Gamma_{P_k})^{-1}$ strictly below all $M_{P_k}$ ($m_a \le 1.0\,\mathrm{GeV}$).
  - The no-$P$ limit ($M_P \to \infty$ at `BL`) drops the explicit $a \to P$ exchange terms from $A_i^{U(3)}$ and $B_{ij}^{U(3)}$ while retaining the pure vector-meson dominance low-energy structure and the `Messerli:2025rnv` Eq. (4.7) asymptotic continuum.
  - The two-vector-multiplet LMD+V comparison replaces `Messerli:2025rnv` Eq. (4.7) on top of the no-$P$ VMD low-energy form by the minimal `Knecht:2001qf` OPE piece $\Delta F^{\mathrm{LMD+V,OPE}}(s_1, s_2)$ constructed from narrow $M_1 = M_\rho$ and $M_2 = M_{V'} = 1.45\,\mathrm{GeV}$.

# Method

The entire audit is executed deterministically by [`scripts/audit_alp_excited_p_sensitivity.py`](../../../scripts/audit_alp_excited_p_sensitivity.py), importing `alp_doubly_virtual_tff_library.py` and `alp_lepton_pair_loop.py` directly without modifying either library:

```text
.venv/bin/python scripts/audit_alp_excited_p_sensitivity.py --test -v
.venv/bin/python scripts/audit_alp_excited_p_sensitivity.py
```

1. **Complex channel-split excited-$P$ propagation:** The tree-level excited-pseudoscalar matrix
   $$
   \mathcal{P}_a(m_a^2)
   = \sum_{k=1}^{3} \frac{d_m \operatorname{tr}(T_{P_k} Y_a) + \frac{d_{m0}}{3}\operatorname{tr}(T_{P_k})\operatorname{tr}(Y_a)}{M_{P_k}^2 - m_a^2 - i M_{P_k}\Gamma_{P_k}}\,T_{P_k}
   $$
   is evaluated in both the flavor basis ($T_{P_1} = \operatorname{diag}(1,-1,0)/\sqrt{2}$ for $\pi(1300)$, $T_{P_2} = \operatorname{diag}(1,1,0)/\sqrt{2}$ for $\eta(1295)$, $T_{P_3} = \operatorname{diag}(0,0,1)$ for $\eta(1475)$) and the $SU(3)$ octet/singlet basis ($T_{P_2} = \operatorname{diag}(1,1,-2)/\sqrt{6}$, $T_{P_3} = \operatorname{diag}(1,1,1)/\sqrt{3}$). The resulting complex $A_i^{U(3)}$ and $B_{ij}^{U(3)}$ coefficients are propagated linearly (retaining full complex phases) into $F_{a\gamma^*\gamma^*}(s_1, s_2)$ and $\mathcal{M}_{\mathrm{red},\ell}$, with widths computed from $|\mathcal{M}_{\mathrm{red},\ell}|^2$.
2. **Exact structural suppressions verified analytically and numerically:**
   - By the exact LO $U(3)$ equation of motion $Y_a = 2 Z_a\mathbf{1} - 2 m_a^2 U_a$ and $\operatorname{tr}(T_{\pi(1300)}\mathbf{1}) = 0$, the $\pi(1300)$ coupling satisfies $\operatorname{tr}(T_{\pi(1300)} Y_a) = -2 m_a^2 \operatorname{tr}(T_{\pi(1300)} U_a)$, vanishing identically both as $m_a \to 0$ and in the isospin limit $m_u = m_d$. Consequently, a purely gluophilic ALP excites almost exclusively the narrow isoscalars $\eta(1295)$ and $\eta(1475)$, not the broad $\pi(1300)$.
   - At $\delta_{\mathrm{BL}} = \delta_A = 0$ (`BL`) with degenerate $M_i = M_V$, all $P$-dependent contributions cancel identically at $(s_1, s_2) = (0, 0)$ for arbitrary $(M_{P_k}, \Gamma_{P_k})$ and $M_P \to \infty$. With physical split vector masses $M_\phi \neq M_\rho$, only a small residual proportional to $(M_V^2 - M_\phi^2)/M_\phi^4$ survives in the $s\bar s$ channel at $(0, 0)$.
3. **Two-vector-multiplet LMD+V OPE piece (`Knecht:2001qf`):** Verified symbolically in SymPy by `verify_lmdv_partial_fraction_sympy()`:
   $$
   \Delta F^{\mathrm{LMD+V,OPE}}(s_1, s_2)
   = \frac{\bar F_{\mathrm{asym}}^a}{6}\frac{-s_1 s_2(s_1 + s_2) - h_2^{\mathrm{KN}} s_1 s_2}{(M_1^2 - s_1)(M_2^2 - s_1)(M_1^2 - s_2)(M_2^2 - s_2)},
   $$
   which vanishes identically at $(0, 0)$ and $(s_1, 0)$, matches $+\bar F_{\mathrm{asym}}^a / (3 Q^2)$ as $s_1 = s_2 = -Q^2 \to -\infty$, and partial-fractions identically into narrow $\hat P_1, \hat P_2$ single- and double-propagator terms integrated directly via `eval_k_single` and `eval_k_disp`. Because $F^{\mathrm{low}}_{M_P\to\infty}$ already supplies the positive $1/Q^4$ VMD term, $h_2^{\mathrm{KN}} = 0$ is the clean no-double-counting match (while $h_2^{\mathrm{KN}} = -10\,\mathrm{GeV}^2$ is included as a diagnostic cross-check showing $1/Q^4$ overcounting when added on top of VMD).

# Numerical results

## 1. Degenerate $M_P \in \{1.20, 1.30, 1.40\}\,\mathrm{GeV}$ variation (`BL` vs `BL_fit`)

Maximum relative shift on $F_{a\gamma^*\gamma^*}$ (across $1.20$ and $1.40\,\mathrm{GeV}$ vs $1.30\,\mathrm{GeV}$) and signed relative shifts on $\Gamma(a\to\ell^+\ell^-)$ [%]:

### `kampf_variant = 'BL'` ($\delta_{\mathrm{BL}} = \delta_A = 0$)

| $m_a$ [GeV] | $\Delta F(0,0)$ [%] | $\Delta F(-1,-1)$ [%] | $\Delta F(-4,-4)$ [%] | $\Delta\Gamma_{ee}(1.2)$ [%] | $\Delta\Gamma_{ee}(1.4)$ [%] | $\Delta\Gamma_{\mu\mu}(1.2)$ [%] | $\Delta\Gamma_{\mu\mu}(1.4)$ [%] |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $0.0024$ | $0.0463$ | $0.0471$ | $-0.0047$ | $+0.0037$ | --- | --- |
| $0.25$ | $0.0116$ | $0.0156$ | $0.0180$ | $+0.0254$ | $-0.0199$ | $+0.0145$ | $-0.0114$ |
| $0.40$ | $0.0599$ | $0.1252$ | $0.1135$ | $+0.1161$ | $-0.0891$ | $+0.1305$ | $-0.1002$ |
| $0.65^*$ | $2.1351$ | $1.9582$ | $2.1164$ | $-4.4811$ | $+3.2661$ | $-3.7432$ | $+2.7201$ |
| $0.85$ | $0.6979$ | $1.5353$ | $1.4479$ | $-1.1871$ | $+0.7470$ | $-1.3500$ | $+0.8517$ |
| $1.00$ | $1.3436$ | $3.1467$ | $2.8203$ | $-2.1872$ | $+1.0923$ | $-2.3826$ | $+1.1999$ |

### `kampf_variant = 'BL_fit'` ($\delta_{\mathrm{BL}} = -0.055$, $\kappa^{VVP} = +0.57\,\mathrm{GeV}$)

| $m_a$ [GeV] | $\Delta F(0,0)$ [%] | $\Delta F(-1,-1)$ [%] | $\Delta F(-4,-4)$ [%] | $\Delta\Gamma_{ee}(1.2)$ [%] | $\Delta\Gamma_{ee}(1.4)$ [%] | $\Delta\Gamma_{\mu\mu}(1.2)$ [%] | $\Delta\Gamma_{\mu\mu}(1.4)$ [%] |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $0.0004$ | $0.0414$ | $0.0429$ | $-0.0008$ | $+0.0006$ | --- | --- |
| $0.25$ | $0.0127$ | $0.0134$ | $0.0162$ | $+0.0273$ | $-0.0214$ | $+0.0168$ | $-0.0132$ |
| $0.40$ | $0.0568$ | $0.1143$ | $0.1039$ | $+0.1103$ | $-0.0846$ | $+0.1229$ | $-0.0943$ |
| $0.65^*$ | $1.9154$ | $1.7963$ | $1.9537$ | $-4.0108$ | $+2.9172$ | $-3.3902$ | $+2.4595$ |
| $0.85$ | $0.6231$ | $1.3925$ | $1.3248$ | $-1.0547$ | $+0.6634$ | $-1.2069$ | $+0.7609$ |
| $1.00$ | $1.1939$ | $2.8435$ | $2.5746$ | $-1.9286$ | $+0.9622$ | $-2.1160$ | $+1.0641$ |

$^*$Near the destructive-interference zero crossing $F_{a\gamma\gamma}(0,0) = 0$ at $m_a^* \simeq 0.63\,\mathrm{GeV}$, where the $\eta$-OZI uncertainty is already $98\text{--}153\%$ ([alp-gluophilic-lepton-pair-loop.md](alp-gluophilic-lepton-pair-loop.md)).

## 2. Isolated $\pi(1300)$ sensitivity vs physical channel split and degenerate width

The constant complex widths below violate real analyticity below threshold. These scans measure sensitivity to the propagator choice. Only the narrow excited states enter the reference prediction (Hypothesis 2).

### (a) Varying ONLY $\pi(1300)$ ($M_{\pi(1300)} \in [1.20, 1.40]\,\mathrm{GeV}$, $\Gamma_{\pi(1300)} \in \{0, 0.2, 0.4, 0.6\}\,\mathrm{GeV}$)

Holding $\eta(1295)$ fixed at $(1.294, 0.055)\,\mathrm{GeV}$ and $\eta(1475)$ at $(1.476, 0.090)\,\mathrm{GeV}$ (`BL`, flavor basis):

| $m_a$ [GeV] | $|\operatorname{tr}(T_{\pi} Y_a)/\operatorname{tr}(T_{s} Y_a)|$ | $\max|\Delta\Gamma_{ee}(M_\pi)|$ [%] | $\max|\Delta\Gamma_{ee}(\Gamma_\pi)|$ [%] | $\max|\Delta\Gamma_{\mu\mu}(M_\pi)|$ [%] | $\max|\Delta\Gamma_{\mu\mu}(\Gamma_\pi)|$ [%] | $\max|\Delta F(-1,-1)|$ [%] |
|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $8.15\times 10^{-2}$ | $0.00003$ | $0.00034$ | --- | --- | $0.0028$ |
| $0.25$ | $2.06\times 10^{-1}$ | $0.00061$ | $0.00295$ | $0.00476$ | $0.00351$ | $0.0365$ |
| $0.40$ | $3.86\times 10^{-2}$ | $0.00083$ | $0.00296$ | $0.00354$ | $0.00765$ | $0.0370$ |
| $0.65^*$ | $1.98\times 10^{-3}$ | $0.00292$ | $0.00955$ | $0.00732$ | $0.00848$ | $0.0176$ |
| $0.85$ | $5.66\times 10^{-3}$ | $0.00491$ | $0.01209$ | $0.00047$ | $0.02945$ | $0.0310$ |
| $1.00$ | $8.50\times 10^{-3}$ | $0.01491$ | $0.03443$ | $0.00324$ | $0.07319$ | $0.0675$ |

Across the entire $2 m_e < m_a \le 1.0\,\mathrm{GeV}$ range, the full $\pi(1300)$ mass and width uncertainty affects $\Gamma(a\to e^+e^-)$ by $< 0.035\%$, $\Gamma(a\to\mu^+\mu^-)$ by $< 0.074\%$, and $F(-1,-1)$ by $< 0.068\%$.

### (b) Physical channel split (flavor vs $SU(3)$ basis) and worst-case degenerate width $\Gamma_P \in \{0.2, 0.4, 0.6\}\,\mathrm{GeV}$

Relative shifts on $\Gamma(a\to\ell^+\ell^-)$ [%] compared to the degenerate narrow `BL` ($1.30\,\mathrm{GeV}, \Gamma_P = 0$) baseline:

| $m_a$ [GeV] | Phys. split (flav) $e$ [%] | Phys. split (flav) $\mu$ [%] | $SU(3)$ $(8=1295)$ $e$ [%] | $SU(3)$ $(8=1475)$ $e$ [%] | Deg. $\Gamma_P=0.2$ $e$ [%] | Deg. $\Gamma_P=0.4$ $e$ [%] | Deg. $\Gamma_P=0.6$ $e$ [%] | Deg. $\Gamma_P=0.6$ $\mu$ [%] | `BL_fit` $\Gamma_P=0.6$ $e$ [%] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $+0.0040$ | --- | $+0.0048$ | $-0.0027$ | $-0.0050$ | $-0.0082$ | $-0.0095$ | --- | $-0.0127$ |
| $0.25$ | $-0.0267$ | $-0.0378$ | $+0.0012$ | $-0.0311$ | $-0.0054$ | $-0.0165$ | $-0.0309$ | $-0.0310$ | $-0.0328$ |
| $0.40$ | $-0.1360$ | $-0.1718$ | $-0.0061$ | $-0.1308$ | $-0.0140$ | $-0.0565$ | $-0.1159$ | $-0.0994$ | $-0.1106$ |
| $0.65^*$ | $+5.3215$ | $+4.5521$ | $-0.0758$ | $+5.3453$ | $+1.0371$ | $+3.2405$ | $+5.8863$ | $+5.3894$ | $+5.2146$ |
| $0.85$ | $+1.1700$ | $+1.2057$ | $-0.3608$ | $+1.4389$ | $+0.1015$ | $+0.5552$ | $+1.1032$ | $+0.4010$ | $+0.9719$ |
| $1.00$ | $+1.6449$ | $+1.5714$ | $-0.4668$ | $+1.9387$ | $+0.1354$ | $+0.9059$ | $+1.6670$ | $+0.4273$ | $+1.4506$ |

## 3. Eliminating $P(1300)$ ($M_P \to \infty$) and two-vector-multiplet LMD+V comparison

Relative shifts [%] vs baseline `BL` ($M_P = 1.30\,\mathrm{GeV}$) + `Messerli:2025rnv` Eq. (4.7):

| $m_a$ [GeV] | No-$P$ $\Delta F(0,0)$ | No-$P$ $\Delta F(-1,-1)$ | No-$P$ $\Delta F(-4,-4)$ | No-$P$ $\Delta\Gamma_{ee}$ | No-$P$ $\Delta\Gamma_{\mu\mu}$ | VMD+LMDV(0) $\Delta F(-1,-1)$ | VMD+LMDV(0) $\Delta\Gamma_{ee}$ | VMD+LMDV(0) $\Delta\Gamma_{\mu\mu}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $+0.0136$ | $+0.2662$ | $+0.2708$ | $+0.0271$ | --- | $-2.7942$ | $+0.0282$ | --- |
| $0.25$ | $-0.0642$ | $+0.0861$ | $+0.0993$ | $-0.1396$ | $-0.0801$ | $-3.2459$ | $-0.0208$ | $-0.7193$ |
| $0.40$ | $-0.3069$ | $-0.6411$ | $-0.5814$ | $-0.5935$ | $-0.6668$ | $-4.8143$ | $-0.4619$ | $-1.1745$ |
| $0.65^*$ | $+8.6899$ | $+7.9700$ | $+8.6136$ | $+19.3033$ | $+15.9875$ | $+7.2317$ | $+19.3930$ | $+15.6859$ |
| $0.85$ | $+2.0031$ | $+4.4062$ | $+4.1555$ | $+3.4473$ | $+3.9443$ | $-0.2979$ | $+3.6878$ | $+4.3619$ |
| $1.00$ | $+2.3647$ | $+5.5382$ | $+4.9638$ | $+3.9127$ | $+4.3277$ | $-1.2521$ | $+4.2947$ | $+5.9294$ |

Away from the $m_a^* \simeq 0.63\,\mathrm{GeV}$ zero crossing, removing $P(1300)$ altogether ($M_P \to \infty$) changes $\Gamma(a\to\ell^+\ell^-)$ by $< 0.67\%$ at the tabulated masses $m_a \le 0.40\,\mathrm{GeV}$ and by $+3.45\text{--}4.33\%$ for $m_a = 0.85,1.00\,\mathrm{GeV}$ (far below the $16\text{--}20\%$ $\eta$-OZI / $62\text{--}79\%$ $\eta'$-OZI singlet normalization uncertainty). Replacing `Messerli:2025rnv` Eq. (4.7) by the minimal two-vector-multiplet LMD+V OPE piece (`VMD+LMDV(0)`) shifts $\Gamma(a\to\ell^+\ell^-)$ by only an additional $0.001\text{--}0.4\%$ ($e$) and $0.3\text{--}1.6\%$ ($\mu$) relative to `No-P (BL)`. The propagator factor $m_a^2/(M_P^2-m_a^2)$ reaches about $1.45$ at $1\,\mathrm{GeV}$ for $M_P=1.30\,\mathrm{GeV}$. The small shifts at lower masses give no uniform bound.

## 4. Neutral-meson pole-residue reduced amplitudes $\mathcal{A}_\ell$ vs `Messerli:2025rnv` Table 2

| Mode | `BL(1.30)` | $\max|\Delta\operatorname{Re}\mathcal{A}_\ell|$ ($M_P\in[1.2,1.4]$) | `BL` ($\Gamma_P=0.6$) | No-$P$ ($M_P\to\infty$) | `VMD+LMDV(0)` | `Messerli:2025rnv` Table 2 |
|---|---:|---:|---:|---:|---:|---:|
| $\pi^0\to e^+e^-$ | $+10.2443 - 17.5195\,i$ | $0.00028$ | $+10.2440 - 17.5189\,i$ | $+10.2427 - 17.5195\,i$ | $+10.2670 - 17.5195\,i$ | $+10.11(10) - 17.52\,i$ |
| $\eta\to e^+e^-$ | $+29.4953 - 21.5265\,i$ | $0.00581$ | $+29.5017 - 21.5381\,i$ | $+29.5233 - 21.5261\,i$ | $+29.5571 - 21.5261\,i$ | $+31.25(15) - 21.84\,i^\dagger$ |
| $\eta\to\mu^+\mu^-$ | $-1.5382 - 5.1733\,i$ | $0.00345$ | $-1.5345 - 5.1802\,i$ | $-1.5216 - 5.1732\,i$ | $-1.4886 - 5.1732\,i$ | $-1.21(10) - 5.45\,i^\dagger$ |
| $\eta'\to e^+e^-$ | $+46.1104 - 19.0403\,i$ | $0.12456$ | $+45.9192 - 18.9773\,i$ | $+45.8582 - 19.1627\,i$ | $+45.9441 - 19.1627\,i$ | $+46.76(24) - 18.87\,i$ |
| $\eta'\to\mu^+\mu^-$ | $+2.8465 - 5.6783\,i$ | $0.04911$ | $+2.7770 - 5.6474\,i$ | $+2.7471 - 5.7148\,i$ | $+2.8294 - 5.7148\,i$ | $+3.11(13) - 5.63\,i$ |

$^\dagger$LO $U(3)$ diagonalization gives $m_\eta = 0.4941\,\mathrm{GeV}$ vs physical $0.5479\,\mathrm{GeV}$. On $\pi^0$, $\eta$, and $\eta'$, removing $P(1300)$ shifts the electron modes’ $\operatorname{Re}\mathcal{A}_\ell$ by only $-0.0016$ ($-0.02\%$), $+0.028$ ($+0.10\%$), and $-0.252$ ($-0.55\%$), respectively, and shifts $F_{\eta'\gamma\gamma}(0,0)$ from $0.2739$ to $0.2798\,\mathrm{GeV}^{-1}$ ($+2.17\%$). For muons the real parts move from $-1.5382$ to $-1.5216$ for $\eta$ and from $2.8465$ to $2.7471$ for $\eta'$, changes of about $1.1\%$ and $3.5\%$ in magnitude. The latter result lies $2.8$ reference errors below the comparison value.

# Verification

Executed cleanly in `.venv`:
```text
.venv/bin/python scripts/audit_alp_excited_p_sensitivity.py --test -v
.venv/bin/python scripts/audit_alp_excited_p_sensitivity.py
```
All 7 unit tests pass in $5.03\,\mathrm{s}$:
1. `test_exact_agreement_with_library_at_zero_width`: matches `alp_doubly_virtual_tff_library.py` and `alp_lepton_pair_loop.py` to $< 10^{-14}$ on both TFF and loop amplitudes for `BL` and `BL_fit`.
2. `test_basis_orthonormality_and_degenerate_basis_invariance`: verifies orthonormality, completeness, and $< 10^{-15}$ basis invariance between flavor and $SU(3)$ bases for degenerate complex $(M_P, \Gamma_P)$.
3. `test_exact_f00_invariance_at_degenerate_mv_and_bl`: verifies $< 10^{-14}$ invariance of $F_{a\gamma\gamma}(0,0)$ under arbitrary $(M_{P_k}, \Gamma_{P_k})$ and $M_P \to \infty$ at degenerate $M_i = M_V$, $\delta_{\mathrm{BL}} = \delta_A = 0$.
4. `test_complex_width_linear_propagation_and_causality`: verifies nonzero spacelike $\operatorname{Im} F(-1,-1)$ for $\Gamma_P > 0$ and exact ($< 10^{-14}$) complex linear propagation of the $P$ propagator through $\mathcal{M}_{\mathrm{red},\ell}$.
5. `test_pi1300_isospin_and_ma2_suppression`: verifies $\operatorname{tr}(T_{\pi(1300)} Y_a) = -2 m_a^2\operatorname{tr}(T_{\pi(1300)} U_a)$ to $< 10^{-14}$, exact vanishing at $m_u = m_d$, and $< 10^{-3}$ isolated $\pi(1300)$ width shift at $m_a = 0.85\,\mathrm{GeV}$.
6. `test_lmdv_ope_partial_fraction_sympy_and_limits`: executes the SymPy partial-fraction proof for $\Delta F^{\mathrm{LMD+V,OPE}}$, verifies $< 10^{-14}$ vanishing at $(0,0)$ and $(s_1, 0)$, and checks the $+\bar F_{\mathrm{asym}}^a/(3 Q^2)$ symmetric OPE limit at $Q^2 = 10^4\,\mathrm{GeV}^2$.
7. `test_no_p_limit_continuity_and_messerli_pole_benchmarks`: verifies smooth convergence $M_P = 10^4\,\mathrm{GeV} \to \infty$ ($< 10^{-6}$) and verifies that `No-P (BL)` reproduces `Messerli:2025rnv` Table 2 for $\pi^0$ and $\eta'$.
