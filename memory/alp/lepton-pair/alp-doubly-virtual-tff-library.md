---
title: Deterministic source-linear doubly virtual ALP transition form factor library
status: numerical
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Messerli:2025rnv, Kampf:2011ty, Hoferichter:2018kwz, Bali:2021qem, Bauer:2020jbp, Ruiz-Femenia:2003jdx, Roig:2013baa, ParticleDataGroup:2024cfk]
provenance: numerical-computation
---

# Scope, conventions, and units

This record documents the deterministic numerical implementation of Step 5 of [alp-gluophilic-tff-branch-plan.md](alp-gluophilic-tff-branch-plan.md) in [`scripts/alp_doubly_virtual_tff_library.py`](../../../scripts/alp_doubly_virtual_tff_library.py). The module provides a source-linear doubly virtual axion-like particle (ALP) transition form factor $F_{a\gamma^*\gamma^*}(s_1, s_2)$ over the ChPT/RChT mass window $2 m_e < m_a \le 1.0\,\mathrm{GeV}$ (outside narrow pole-degeneracy neighborhoods around $m_{\pi^0}, m_\eta, m_{\eta'}$), along with exact neutral-meson pole-residue extraction and a spectral-decomposition export interface for Step 6's Passarino--Veltman dilepton loop integration.

- **Units:** Natural units ($\hbar = c = 1$); energies, masses, decay constants, and $\bar F_{\mathrm{asym}}^a$ in $\mathrm{GeV}$; squared virtualities $s_1, s_2, s_m$ in $\mathrm{GeV}^2$; scalar transition form factor $F_{a\gamma^*\gamma^*}$ in $\mathrm{GeV}^{-1}$.
- **Metric and Levi-Civita convention:** $g_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$ and canonical $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$) matching `Bauer:2020jbp` and `Messerli:2025rnv`.
- **Unnormalized TFF convention (`Messerli:2025rnv` Eq. (2.4)):**
  $$
  i\mathcal{M} = i e^2 R\, F_{a\gamma^*\gamma^*}(s_1, s_2), \qquad
  R = \epsilon_{\mu\nu\rho\sigma}\varepsilon_1^\mu \varepsilon_2^\nu q_1^\rho q_2^\sigma,
  $$
  with $F_{\pi^0\gamma\gamma}(0,0) > 0$ and $\lim_{Q^2\to\infty} Q^2 F_{a\gamma^*\gamma^*}(-Q^2, -Q^2) = +\frac{1}{3}\bar F_{\mathrm{asym}}^a(m_a; \mu)$ for $c_\gamma(\mu_{\mathrm{had}}) = 0$.

# Inputs and provenance

- Technical architecture and Step 5 specification: [alp-gluophilic-tff-branch-plan.md](alp-gluophilic-tff-branch-plan.md).
- No-mixing $U(3)$ ALP source formalism, LO mass matrix, and neutral-meson generators: [appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md), [neutral-meson-generators.md](../../extracts/Alda:2026nrd/neutral-meson-generators.md), and [alp-photon-invariant-from-mixing.md](../photon/alp-photon-invariant-from-mixing.md) [@Alda:2026nrd; @Bauer:2020jbp]. Default parameters: $B_0 m_u = 6568\times 10^{-6}\,\mathrm{GeV}^2$, $B_0 m_d = 11740\times 10^{-6}\,\mathrm{GeV}^2$, $B_0 m_s = 235921\times 10^{-6}\,\mathrm{GeV}^2$, $m_0^2 = 0.67124\,\mathrm{GeV}^2$, $f_\pi = 0.093\,\mathrm{GeV}$ (all configurable).
- $U(3)$ chiral-EOM patched `Kampf:2011ty` odd-parity mapping ($C_{\mathrm{UV}}$, $A_i^{U(3)}$, $B_{ij}^{U(3)}$) and `Kampf:2011ty` Eq. (55)/(57)/(75) resonance inputs ($M_V = 0.77526\,\mathrm{GeV}$, $F_V = 0.1463\,\mathrm{GeV}$, $d_m = 0.026\,\mathrm{GeV}$, $M_P = 1.3\,\mathrm{GeV}$, $\delta_{\mathrm{BL}} = -0.055$, $\kappa^{VVP,\mathrm{canon}} = +0.57\,\mathrm{GeV}$): [alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md) and [`scripts/derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py) [@Kampf:2011ty; @Ruiz-Femenia:2003jdx; @Roig:2013baa].
- LO $U(3)$ ChPT ALP axial-current matrix elements, 2-loop QCD singlet RG evolution ($N_f = 3 \to 4 \to 5$ at $m_c = 1.27\,\mathrm{GeV}$, $m_b = 4.18\,\mathrm{GeV}$, $\alpha_s^{(5)}(M_Z) = 0.1180$), and `Messerli:2025rnv` Eq. (4.7) massive asymptotic spectral TFF: [alp-axial-asymptotic-tff.md](alp-axial-asymptotic-tff.md) and [`scripts/derive_alp_axial_asymptotics.py`](../../../scripts/derive_alp_axial_asymptotics.py) [@Bali:2021qem; @Messerli:2025rnv; @ParticleDataGroup:2024cfk].
- Dispersively improved Breit--Wigner propagators, $\eta/\eta'$ normalization and asymptotic benchmarks: [doubly-virtual-tff-decomposition.md](../../extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md) and [loop-evaluation-and-contour-control.md](../../extracts/Messerli:2025rnv/loop-evaluation-and-contour-control.md) [@Messerli:2025rnv].
- Pion TFF benchmark normalization and dispersive/asymptotic structure: [pion-tff-dispersive-asymptotic-representation.md](../../extracts/Hoferichter:2018kwz/pion-tff-dispersive-asymptotic-representation.md) [@Hoferichter:2018kwz].

# Method and declared modeling choices

## 1. No-mixing $U(3)$ source solver and pole-residue extractor

For general diagonal hadronic-scale couplings $(c_G, c_q^{AP}, c_\gamma)$ (where $c_\gamma$ denotes the redefinition-invariant contact coupling $c_\gamma^{\mathrm{inv}}$ of [alp-photon-invariant-from-mixing.md](../photon/alp-photon-invariant-from-mixing.md), equal to $c_\gamma(\mu_{\mathrm{had}})$ in the $c_q^A = 0$ basis), `solve_nomixing_u3_sources` solves
$$
\left(\operatorname{diag}(\chi) + \frac{m_0^2}{3}\mathbf{1}\mathbf{1}^T - m_a^2 I_3\right) S = C, \qquad
C = -\frac{1}{2}\{\chi, c_q^{AP}\} - \frac{m_0^2}{3} c_G \mathbf{1},
$$
and forms $U_a = -2 S/f_a$, $Y_a = 2\{c_q^{AP}+S,\chi\}/f_a$, $Z_a = -\frac{2 m_0^2}{3 f_a}(c_G + \operatorname{tr} S)$, and $\widehat c_\gamma = c_\gamma + 2 N_C \operatorname{tr}(Q^2 S)$, obeying $Y_a + 2 m_a^2 U_a - 2 Z_a \mathbf{1} = 0$ identically. A configurable guard (`pole_guard_half_width = 5 MeV`, `pole_guard_mode in {'warn', 'raise', 'ignore'}`) flags narrow neighborhoods around the exact diagonalized $m_{\pi^0}, m_\eta, m_{\eta'}$ poles, while exact degeneracies ($|m_P^2 - m_a^2| < 10^{-12}\,\mathrm{GeV}^2$) always raise `ValueError`.

For any neutral meson eigenstate $P \in \{\pi^0, \eta, \eta'\}$ with orthonormal flavor vector $T_P$ ($\lambda_P = \sqrt{2} T_P$), `extract_meson_pole_residue` evaluates the exact normalized on-shell meson TFF $F_{P\gamma^*\gamma^*}(s_1, s_2)$ from $U_P = -(\sqrt{2}/f_\pi) T_P$, $Y_P = (2\sqrt{2}/f_\pi)\operatorname{diag}(T_P \odot \chi)$, $c_{\gamma,P}^{\mathrm{UV}} = 0$, and returns both $F_{P\gamma^*\gamma^*}$ and the raw pole residue $\lim_{m_a\to m_P}(m_P^2 - m_a^2) F_{a\gamma^*\gamma^*} = \left[\frac{f_\pi}{f_a}\operatorname{tr}(C\lambda_P)\right] F_{P\gamma^*\gamma^*}$.

## 2. Dispersively improved Breit--Wigner propagators (`Messerli:2025rnv` Eqs. (3.10)–(3.15))

For each dressed neutral vector $V \in \{\rho, \omega, \phi\}$, the raw Breit--Wigner imaginary part $\operatorname{Im} P_V^{\mathrm{BW}}(x) = \frac{\sqrt{x}\,\Gamma_V(x)}{(M_V^2 - x)^2 + x\,\Gamma_V(x)^2}$ ($x \ge s_{\mathrm{thr}, V}$) is normalized by $\mathcal{N}_V = \frac{1}{\pi}\int_{s_{\mathrm{thr},V}}^\infty \operatorname{Im} P_V^{\mathrm{BW}}(x)\,\mathrm{d}x$ so that $\sigma_V(x) \equiv \operatorname{Im} P_V^{\mathrm{disp}}(x)/\pi = \operatorname{Im} P_V^{\mathrm{BW}}(x)/(\pi \mathcal{N}_V)$ satisfies the exact unit spectral sum rule $\int_{s_{\mathrm{thr},V}}^\infty \sigma_V(x)\,\mathrm{d}x = 1$. The dispersive propagator and normalized factor are
$$
P_V^{\mathrm{disp}}(s) = \int_{s_{\mathrm{thr},V}}^\infty \frac{\sigma_V(x)}{x - s - i\epsilon}\,\mathrm{d}x,
\qquad
\hat P_V(s) \equiv \frac{P_V^{\mathrm{disp}}(s)}{P_V^{\mathrm{disp}}(0)},
\qquad
W_V^{\mathrm{disp}}(s) \equiv \frac{R_V}{M_V^2}\hat P_V(s).
$$
Note that $\mathcal{N}_V$ cancels identically in $\hat P_V(s)$, so $W_V^{\mathrm{disp}}(s)$ coincides identically with `Messerli:2025rnv` Eq. (3.10) while guaranteeing:
- exact preservation of $W_V^{\mathrm{disp}}(0) = R_V / M_V^2$ and hence exact preservation of $F_{a\gamma\gamma}(0,0)$;
- exact $C_{\mathrm{UV}} \equiv 0$ for $c_\gamma = 0$ (since $C_{\mathrm{UV}}$ is already factored out prior to dressing $W_i$);
- exact large-$Q^2$ residue $\lim_{s\to-\infty}(-s) W_V^{\mathrm{disp}}(s) = \frac{R_V}{M_V^2 P_V^{\mathrm{disp}}(0)} \equiv R_V^{\mathrm{eff}}$.

Declared energy-dependent width parameterizations:
- **$\rho$ ($s_{\mathrm{thr}} = 4 M_{\pi^+}^2$):** Relativistic $P$-wave width damped by the $L=1$ Blatt--Weisskopf barrier $B_1(q(x), p_R) = [1 + (q(M_\rho^2)/p_R)^2]/[1 + (q(x)/p_R)^2]$ with $q(x) = \frac{1}{2}\sqrt{x - 4 M_{\pi^+}^2}$ (default $p_R = M_\rho$, configurable over $[0.4, 1.2]\,\mathrm{GeV}$):
  $$
  \Gamma_\rho(x) = \Gamma_\rho \frac{M_\rho^2}{x}\left(\frac{q(x)}{q(M_\rho^2)}\right)^3 B_1(q(x), p_R),
  $$
  giving $\sqrt{x}\,\Gamma_\rho(x) \to \text{const}$ and $\operatorname{Im} P_\rho(x) \sim x^{-2}$ at large $x$.
- **$\omega$ ($s_{\mathrm{thr}} = 9 M_{\pi^+}^2$, or $M_{\pi^0}^2$ if `omega_include_pi0gamma=True`):** Smooth damped $P$-wave $3\pi$ phase-space model
  $$
  \Gamma_{\omega\to 3\pi}(x) = \Gamma_{\omega, 3\pi}^{\mathrm{norm}} \left(\frac{1 - s_{\mathrm{thr}}/x}{1 - s_{\mathrm{thr}}/M_\omega^2}\right)^4 \frac{M_\omega}{\sqrt{x}} \frac{1 + (M_\omega^2 - s_{\mathrm{thr}})/(2 p_{R,\omega}^2)}{1 + (x - s_{\mathrm{thr}})/(2 p_{R,\omega}^2)},
  $$
  normalized to $\Gamma_\omega^{\mathrm{tot}} = 8.68\,\mathrm{MeV}$ when $\pi^0\gamma$ is omitted (or $\Gamma_{\omega\to 3\pi} = 7.74\,\mathrm{MeV}$ plus damped $P$-wave $\Gamma_{\omega\to\pi^0\gamma} = 0.725\,\mathrm{MeV}$ when enabled).
- **$\phi$ ($s_{\mathrm{thr}} = (M_\rho + M_{\pi^+})^2$):** `Messerli:2025rnv` Sec. 3.2 channels $K^+ K^-$ ($2.12\,\mathrm{MeV}$), $K_S K_L$ ($1.43\,\mathrm{MeV}$) with $p_R = 202.4\,\mathrm{MeV}$ and $\rho\pi$ ($0.63\,\mathrm{MeV}$). **Declared high-energy damping modification:** in `Messerli:2025rnv` Eq. (3.13), an undamped $\gamma_{\phi\to\rho\pi}(x) = \lambda^{3/2}(x, M_\rho^2, M_\pi^2)/x^{3/2} \sim x^{3/2}$ generates a spurious secondary bump near $x \sim 50\text{--}100\,\mathrm{GeV}^2$ ($\mathcal{N}_\phi^{\mathrm{undamped}} \approx 1.57$). Multiplying $\Gamma_{\phi\to\rho\pi}$ by the squared $L=1$ Blatt--Weisskopf factor $B_1(q_{\rho\pi}(x), p_{R,\rho\pi})^2$ (default $p_{R,\rho\pi} = M_\phi$) and omitting the extra $\sqrt{x}/M_\phi$ factor in $\Gamma_{\phi\to\bar K K}$ keeps $\Gamma_\phi(M_\phi^2)$ identical while enforcing $\operatorname{Im} P_\phi(x) \sim x^{-2}$ with $\mathcal{N}_\phi = 1.0662$.

**Quadrature and timelike/complex continuation:** Spectral grids combine $t^2$-mapped Gauss--Legendre panels immediately above two-body square-root thresholds (eliminating $(x - s_{\mathrm{thr}})^{3/2}$ cusps), $\tan\theta$-mapped panels across $M_V^2 \pm 10 M_V \Gamma_V$, and an algebraic map $x = x_{\mathrm{tail}} + L(1+\xi)/(1-\xi)$ ($L = 1\,\mathrm{GeV}^2$) on the high-energy tail $[x_{\mathrm{tail}}, \infty)$ so narrow resonances ($\omega, \phi$) retain full tail resolution. On or near the timelike cut $[s_{\mathrm{thr}}, \infty)$, `eval_dispersive_propagator` uses symmetric principal-value subtraction on $[s_R - \delta, s_R + \delta]$ plus analytic logarithm / Sokhotski--Plemelj $+i\pi\sigma_V(s_R)$.

## 3. Low + effective + asymptotic assembly and spectral export API

Starting from the exact $U(3)$-EOM partial fractions $C_{\mathrm{UV}}$, $A_i^{U(3)}$, $B_{ij}^{U(3)}$ of [alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md) (`kampf_variant in {'BL', 'BL_fit', 'LMD'}`):

- **Prescription A (`matching='A'`, primary):** Soften $A_i^{U(3)}[W_i(s_1) + W_i(s_2)] \to A_i^{U(3)}[W_i(s_1)\hat P_{V'}(s_2) + \hat P_{V'}(s_1) W_i(s_2)]$ with $\hat P_{V'}(s) = M_{V'}^2/(M_{V'}^2 - s)$ ($M_{V'} = 1.45\,\mathrm{GeV}$), and add `Messerli:2025rnv` Eq. (4.7) $F_a^{\mathrm{asym}}(s_1, s_2; s_m, m_a)$ with the unshifted physical $\bar F_{\mathrm{asym}}^a(m_a; \mu)$.
- **Prescription B (`matching='B'`, systematic):** Retain $A_i^{U(3)}[W_i(s_1) + W_i(s_2)]$ unsoftened and shift the asymptotic weight to $\bar F_{\mathrm{asym}}^{\mathrm{match}} = \bar F_{\mathrm{asym}}^a(m_a; \mu) - 6\sum_i R_i^{\mathrm{eff}} A_i^{U(3)}$, accounting for the exact dispersive asymptotic factor $R_i^{\mathrm{eff}} = R_i / (M_i^2 P_i^{\mathrm{disp}}(0))$ so $\lim_{Q^2\to\infty} Q^2 F(-Q^2,-Q^2) = +\frac{1}{3}\bar F_{\mathrm{asym}}^a(m_a; \mu)$ holds identically for both narrow and dressed propagators.
- **Massive asymptotic TFF (`eval_asymptotic_tff`):** Implements `Messerli:2025rnv` Eq. (4.7) via the cancellation-free rationalized ratio $g_a(v, s) \equiv f_a^{\mathrm{asym}}(v, s)/m_a^4 = \frac{4s(v-s)}{\sqrt{R_{\mathrm{rad}}}[(a^2 - m_a^2 v) + a\sqrt{R_{\mathrm{rad}}}]}$ (smooth down to $m_a = 0$, reducing identically to Eq. (4.5)), the holomorphic factorization $\sqrt{R_{\mathrm{rad}}} = 2\sqrt{s_+(v)-s}\sqrt{s_-(v)-s}$ on $\mathbb{C}\setminus[s_{\mathrm{thr}}(s_m, m_a), \infty)$, the exact analytic derivative on the removable diagonal $s_1 = s_2$, and scale-adapted Gauss--Legendre quadrature over $v \in [2 s_m, \infty)$. A runtime analyticity guard asserts $s_m > 1.25\,m_a^2$ ($4 s_{\mathrm{thr}}(s_m, m_a) > m_a^2$, default $s_m = 1.5\,\mathrm{GeV}^2$).
- **Spectral export API (`spectral_decomposition(m_a, couplings, params, config)`):** Returns a frozen `SpectralDecomposition` object containing `c_uv`, `f_00`, `channels` (`PropagatorSpectralRep` with `x_grid`, `quad_weights`, `im_p_over_pi`, and `k_disp_weights` satisfying $\sum_k \tilde w_k = 1$ and $\hat P_i(s) = \sum_k \tilde w_k \frac{x_k}{x_k - s}$), `double_terms` (`coeff_phat` ready for direct contraction with `Messerli:2025rnv`'s integral kernel $K_\ell^{\mathrm{disp}}(x, y)$), `single_terms` (for Prescription B), and `asymptotic` (`AsymptoticSpec` carrying $(\bar F_{\mathrm{asym}}^{\mathrm{eff}}, s_m, m_a)$).

# Numerical benchmark results

All results below are produced deterministically by:
```text
.venv/bin/python scripts/alp_doubly_virtual_tff_library.py
```
using defaults $f_\pi = 0.093\,\mathrm{GeV}$, $M_V = 0.77526\,\mathrm{GeV}$, $M_P = 1.3\,\mathrm{GeV}$, $M_{V'} = 1.45\,\mathrm{GeV}$, $s_m = 1.5\,\mathrm{GeV}^2$, $\mu_0 = 1.0\,\mathrm{GeV}$ ($E_0(\infty; 1.0\,\mathrm{GeV}) = 0.8575$).

## 1. Dispersive Breit--Wigner propagator diagnostics

| Channel | $s_{\mathrm{thr}}$ [$\mathrm{GeV}^2$] | $\mathcal{N}_V^{\mathrm{raw}}$ | $\int \sigma_V(x)\,\mathrm{d}x$ | $M_V^2 P_V^{\mathrm{disp}}(0)$ | $R_V^{\mathrm{eff}}/R_V$ | Rel. error vs `scipy.quad` ($s=-0.5, -2.5$) |
|---|---:|---:|---:|---:|---:|---:|
| $\rho$ | $0.07792$ | $1.008914$ | $1.0000000000$ | $0.883456$ | $1.131918$ | $2.8\times 10^{-16},\, 5.6\times 10^{-16}$ |
| $\omega$ | $0.17532$ | $0.992140$ | $1.0000000000$ | $0.993837$ | $1.006201$ | $7.7\times 10^{-13},\, 4.7\times 10^{-13}$ |
| $\phi$ | $0.83691$ | $1.066174$ | $1.0000000000$ | $0.960591$ | $1.041025$ | $7.3\times 10^{-15},\, 7.4\times 10^{-15}$ |

## 2. Neutral-meson pole-residue benchmarks (Prescription A, `BL`, dispersive $\rho$, narrow $\omega/\phi$)

| Meson | $m_P$ [GeV] | $F(0,0)$ [$\mathrm{GeV}^{-1}$] | $\bar F_{\mathrm{asym}}^P$ [GeV] | $Q^2 F(-1,0)$ | $Q^2 F(-4,0)$ | $Q^2 F(-10,0)$ | $Q^2 F(-1,-1)$ | $Q^2 F(-4,-4)$ | $Q^2 F(-10,-10)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\pi^0$ | $0.1350$ | $0.27756$ | $0.19020$ | $0.10560$ | $0.15095$ | $0.16631$ | $0.04424$ | $0.04492$ | $0.05164$ |
| $\eta$ | $0.4941$ | $0.26890$ | $0.18541$ | $0.09090$ | $0.12163$ | $0.13105$ | $0.03289$ | $0.03526$ | $0.04557$ |
| $\eta'$ | $0.9578$ | $0.27391$ | $0.20835$ | $0.11797$ | $0.18307$ | $0.20824$ | $0.05871$ | $0.06200$ | $0.06429$ |

Literature comparison (`Hoferichter:2018kwz` and `Messerli:2025rnv` Eqs. (3.2), (4.2)):
- $\pi^0$: $F_{\pi^0\gamma\gamma} = 0.2744\,\mathrm{GeV}^{-1}$ ($F_\pi = 92.28\,\mathrm{MeV}$), $\bar F_{\mathrm{asym}}^{\pi^0} = 0.1846\,\mathrm{GeV}$; the $+1.1\%$ normalization offset matches $f_\pi = 93\,\mathrm{MeV}$ and LO isospin breaking.
- $\eta$: $F_{\eta\gamma\gamma}^{\mathrm{exp}} = 0.2736(48)\,\mathrm{GeV}^{-1}$ (within $1.0\sigma$), $\bar F_{\mathrm{asym}}^\eta = 0.186(13)\,\mathrm{GeV}$ (within $0.05\sigma$).
- $\eta'$: $F_{\eta'\gamma\gamma}^{\mathrm{exp}} = 0.3437(55)\,\mathrm{GeV}^{-1}$ ($\sim 20\%$ above the LO $F_0 = f_\pi$ baseline), $\bar F_{\mathrm{asym}}^{\eta'} = 0.264(13)\,\mathrm{GeV}$ (and `Bali:2021qem` Eq. (5.80) $0.2305(101)\,\mathrm{GeV}$).

## 3. Quantitative OZI-coupling bounds from $F_{\eta,\eta'\gamma\gamma}(0,0)$

At $(0,0)$, the OZI double-trace couplings enter as $\Delta F_P(0,0) = \operatorname{tr}(Y_P)\,[s_{13}\kappa_{13}^V + s_1 \kappa_1^{VV}]$ with $s_{13} = -3.4081\,\mathrm{GeV}^{-1}$, $s_1 = +0.5599\,\mathrm{GeV}^{-2}$, $\operatorname{tr}(Y_\eta) = -7.5861\,\mathrm{GeV}$, and $\operatorname{tr}(Y_{\eta'}) = +12.2043\,\mathrm{GeV}$. Comparing against `Messerli:2025rnv` Eq. (3.2) yields individual $2\sigma$ bounds (varying one coupling at a time):
- From $\eta$: $|\kappa_{13}^V| \le 0.00055\,\mathrm{GeV}^{-1}$, $|\kappa_1^{VV}| \le 0.00337$.
- From $\eta'$ (conservative envelope): $|\kappa_{13}^V| \le 0.00194\,\mathrm{GeV}^{-1}$, $|\kappa_1^{VV}| \le 0.01182$.

Relative to the leading $\mathcal{O}(N_C)$ single-trace couplings $|\kappa_{14}^V| \approx 0.0057\,\mathrm{GeV}^{-1}$ and $|\kappa_2^{VV}| \sim 0.05\text{--}0.10$, these bounds sit cleanly at the expected $1/N_C$ / OZI-suppressed scale. Because $\operatorname{tr}(Y_\eta)$ and $\operatorname{tr}(Y_{\eta'})$ have opposite signs, a single OZI parameter cannot simultaneously explain the $\eta'$ normalization deficit without shifting $\eta$ downward, confirming that part of the $\eta'$ deficit arises from NLO singlet decay-constant / kinetic mixing ($F_0 \neq f_\pi$).

## 4. Purely gluophilic ALP benchmarks and systematic sensitivities ($c_G = 1$, $c_q^{AP} = c_\gamma = 0$, $f_a = 1\,\mathrm{GeV}$)

(Uses narrow $\omega,\phi$ for $m_a < 0.75\,\mathrm{GeV}$ and dressed $\omega,\phi$ for $m_a \ge 0.75\,\mathrm{GeV}$.)

| $m_a$ [GeV] | $\widehat c_\gamma(m_a)$ | $F(0,0)$ [$\mathrm{GeV}^{-1}$] | $\bar F_{\mathrm{asym}}^a$ [GeV] | $F_A(-1,-1)$ | $F_B(-1,-1)$ | $F_A(-4,-4)$ | $F_B(-4,-4)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.01$ | $-1.8600$ | $-0.04710$ | $-0.02900$ | $-0.00746$ | $-0.00747$ | $-0.00183$ | $-0.00183$ |
| $0.05$ | $-1.9147$ | $-0.04845$ | $-0.02993$ | $-0.00767$ | $-0.00768$ | $-0.00188$ | $-0.00189$ |
| $0.25$ | $-1.7827$ | $-0.04428$ | $-0.02717$ | $-0.00683$ | $-0.00678$ | $-0.00168$ | $-0.00167$ |
| $0.40$ | $-3.2368$ | $-0.07783$ | $-0.05043$ | $-0.01119$ | $-0.01090$ | $-0.00284$ | $-0.00274$ |
| $0.65$ | $-0.2692$ | $-0.00684$ | $-0.00211$ | $-0.00339$ | $-0.00389$ | $-0.00074$ | $-0.00092$ |
| $0.85$ | $-3.1234$ | $-0.06419$ | $-0.04452$ | $-0.01431$ | $-0.01495$ | $-0.00365$ | $-0.00387$ |
| $1.00$ | $+8.6279$ | $+0.15857$ | $+0.12526$ | $+0.03412$ | $+0.03507$ | $+0.00917$ | $+0.00951$ |

Representative relative sensitivities of $F(-1,-1)$ at $m_a = 0.40\,\mathrm{GeV}$ and $m_a = 0.85\,\mathrm{GeV}$:
- Prescription A vs B: $2.6\%$ ($0.40\,\mathrm{GeV}$), $4.5\%$ ($0.85\,\mathrm{GeV}$); larger ($15\%$) near the $\widehat c_\gamma$ zero crossing around $0.65\,\mathrm{GeV}$.
- `BL` vs `BL_fit` ($\delta_{\mathrm{BL}} = -0.055$, $\kappa^{VVP} = +0.57\,\mathrm{GeV}$): $1.8\%$ ($0.40\,\mathrm{GeV}$), $1.4\%$ ($0.85\,\mathrm{GeV}$).
- $M_{V'} \in [1.3, 1.7]\,\mathrm{GeV}$: $\pm 0.9\%$ ($0.40\,\mathrm{GeV}$), $\pm 2.1\%$ ($0.85\,\mathrm{GeV}$).
- $s_m \in [1.3, 1.7]\,\mathrm{GeV}^2$: $\pm 2.9\%$ ($0.40\,\mathrm{GeV}$), $\pm 2.6\%$ ($0.85\,\mathrm{GeV}$).
- $p_{R,\rho} \in [0.4, 1.2]\,\mathrm{GeV}$: $+4.4\%/-2.3\%$ ($0.40\,\mathrm{GeV}$), $+1.6\%/-0.8\%$ ($0.85\,\mathrm{GeV}$).
- Narrow vs dressed $\omega,\phi$ (spacelike $(-1,-1)$): $0.3\%$ ($0.40\,\mathrm{GeV}$), $0.9\%$ ($0.85\,\mathrm{GeV}$).
- Vector-only `LMD` ($\kappa_3^{PV} = \kappa^{VVP} = 0$): shifts $F(-1,-1)$ by $23\text{--}32\%$ (matching A) or $41\text{--}51\%$ (matching B) because LMD forces the $1/Q^2$ OPE onset at $M_V^2 \approx 0.6\,\mathrm{GeV}^2$ and violates Brodsky--Lepage singly-virtual falloff.
- OZI coupling $\kappa_{13}^V = +0.00194\,\mathrm{GeV}^{-1}$ ($\eta'$ $2\sigma$ envelope): $12.2\%$ at $0.40\,\mathrm{GeV}$ and $40.5\%$ at $0.85\,\mathrm{GeV}$ (near the $\eta'$ pole); represents the dominant LO $U(3)$ singlet-channel systematic to propagate in Step 6.

# Verification

Executed cleanly in `.venv`:
```text
.venv/bin/python scripts/alp_doubly_virtual_tff_library.py
.venv/bin/python scripts/alp_doubly_virtual_tff_library.py --test -v
```
All 8 unit tests pass in $0.29\,\mathrm{s}$:
1. `test_dispersive_spectral_sum_rules_and_dispersion_consistency`: verifies $\int \sigma_V(x)\,\mathrm{d}x = 1$ and $\sum \tilde w_k = 1$ to $< 10^{-10}$, spacelike dispersion-relation consistency against `scipy.integrate.quad` ($< 10^{-12}$ relative error across $\rho, \omega, \phi$), Sokhotski--Plemelj imaginary part at $s = M_V^2 + i0^+$, Schwarz reflection at complex $s$, and $p_{R,\rho} \in [0.4, 1.2]\,\mathrm{GeV}$.
2. `test_exact_preservation_of_f_00_across_variants_and_modes`: verifies exact invariance of $F_{a\gamma\gamma}(0,0)$ across Prescription A vs B, `rho_mode`, `isoscalar_mode`, $s_m$, and `include_asymptotic`.
3. `test_exact_bose_symmetry_spacelike_timelike_complex`: verifies $F(s_1, s_2) = F(s_2, s_1)$ to $< 10^{-11}$ at spacelike, mixed, timelike ($+i0^+$), and complex virtualities for both Prescription A and B.
4. `test_c_uv_zero_deep_euclidean_ope_and_brodsky_lepage_falloff`: verifies $C_{\mathrm{UV}} = 0$, symmetric deep-Euclidean limit $\lim_{Q^2\to\infty} Q^2 F(-Q^2, -Q^2) = +\frac{1}{3}\bar F_{\mathrm{asym}}^a(m_a; \mu)$ across all combinations of (`BL`, `BL_fit`, `LMD`) $\times$ (Prescription A, B) $\times$ (`dispersive`, `narrow` $\rho$), and Brodsky--Lepage $1/Q^2$ singly-virtual falloff for Prescription A.
5. `test_source_linearity_and_guards`: verifies exact linearity in $(c_G, c_q^{AP}, c_\gamma, F_a^c, F_a^b)$, exact LO $U(3)$ EOM, runtime analyticity guard $s_m > 1.25\,m_a^2$, and pole-degeneracy guard.
6. `test_pole_residue_extractor_matches_numerical_limit`: verifies `extract_meson_pole_residue` against the direct two-sided numerical limit $(m_P^2 - m_a^2) F_{a\gamma^*\gamma^*}(s_1, s_2; m_a)$ as $m_a \to m_P$ for $\pi^0, \eta, \eta'$.
7. `test_meson_pole_benchmarks_and_ozi_bound`: verifies $\pi^0, \eta, \eta'$ benchmarks at $(0,0)$, $(-Q^2,0)$, and $(-Q^2,-Q^2)$ ($Q^2 = 1, 4, 10\,\mathrm{GeV}^2$) and the exact analytical OZI shift on $F_{\eta'\gamma\gamma}(0,0)$.
8. `test_spectral_decomposition_grid_reconstruction_consistency`: verifies direct reconstruction of $F^{\mathrm{low+eff}}(s_1, s_2)$ from the exported `SpectralDecomposition` quadrature grids (`k_disp_weights`) against `evaluate_tff_from_decomposition` to $< 10^{-12}$ for both Prescription A and B.
