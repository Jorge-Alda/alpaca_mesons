---
title: Unnormalized Passarino--Veltman two-photon loop for gluophilic ALP dilepton decays
status: numerical
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Messerli:2025rnv, Kampf:2011ty, Hoferichter:2018kwz, Bali:2021qem, Bauer:2020jbp, Ruiz-Femenia:2003jdx, Roig:2013baa, ParticleDataGroup:2024cfk]
provenance: numerical-computation
---

# Scope, conventions, and units

This record documents the deterministic implementation and validation of Step 6 of [alp-gluophilic-tff-branch-plan.md](alp-gluophilic-tff-branch-plan.md) in [`scripts/alp_lepton_pair_loop.py`](../../../scripts/alp_lepton_pair_loop.py). The module consumes the exported `SpectralDecomposition` of [`scripts/alp_doubly_virtual_tff_library.py`](../../../scripts/alp_doubly_virtual_tff_library.py) directly (without re-evaluating $F_{a\gamma^*\gamma^*}(s_1, s_2)$ inside nested integrals) to compute the leading-QED two-photon loop amplitude and partial width for $a \to \ell^+\ell^-$ ($\ell = e, \mu$) across $2 m_e < m_a \le 1.0\,\mathrm{GeV}$ (outside narrow pole-degeneracy neighborhoods around $m_{\pi^0}, m_\eta, m_{\eta'}$), specializing phenomenologically to a purely gluophilic ALP ($c_G = 1$, $c_q^{AP} = c_\gamma = c_\ell = 0$ at $\mu_{\mathrm{had}}$) while preserving full source linearity for $c_\gamma(\mu_{\mathrm{had}}) = 0$.

- **Units:** Natural units ($\hbar = c = 1$); masses, energies, decay constants, and decay widths in $\mathrm{GeV}$; squared momenta and virtualities in $\mathrm{GeV}^2$; unnormalized scalar TFF $F_{a\gamma^*\gamma^*}$ and unnormalized reduced amplitude $\mathcal{M}_{\mathrm{red},\ell}$ in $\mathrm{GeV}^{-1}$.
- **Metric and Levi-Civita orientation:** $g_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$ and canonical $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$) matching `Alda:2026nrd`, `Bauer:2020jbp`, and `Messerli:2025rnv`.
- **QED and lepton inputs (`ParticleDataGroup:2024cfk`):** $\alpha = 1/137.035999177$, $m_e = 0.51099895\,\mathrm{MeV}$, $m_\mu = 105.6583755\,\mathrm{MeV}$.
- **Unnormalized reduced loop amplitude and partial width (`Messerli:2025rnv` Eqs. (2.1)–(2.9) and [alp-unnormalized-lepton-loop.md](alp-unnormalized-lepton-loop.md)):**
  $$
  \mathcal{M}_{\mathrm{red},\ell}(m_a)
  \equiv F_{a\gamma\gamma}(0, 0)\,\mathcal{A}_\ell(m_a^2)
  = \frac{2i}{\pi^2 q^2}\int\mathrm{d}^4 k\,
    \frac{q^2 k^2 - (q\cdot k)^2}{k^2 (q-k)^2 [(p-k)^2 - m_\ell^2]}\,
    F_{a\gamma^*\gamma^*}\!\big(k^2, (q-k)^2\big),
  $$
  with $q^2 = m_a^2$, $p^2 = m_\ell^2$, and Feynman $+i0$ in every propagator. In terms of the dimensionless pseudoscalar loop coefficient $\left.g_\ell\right|_{\mathrm{TFF}} = 2\alpha^2 m_\ell\,\mathcal{M}_{\mathrm{red},\ell}(m_a)$,
  $$
  \Gamma(a \to \ell^+\ell^-)_{\mathrm{TFF}}
  = \frac{m_a\,\sigma_\ell}{8\pi}\left|\left.g_\ell\right|_{\mathrm{TFF}}\right|^2
  = \frac{\alpha^4 m_\ell^2 m_a\,\sigma_\ell}{2\pi}\left|\mathcal{M}_{\mathrm{red},\ell}(m_a)\right|^2,
  \qquad
  \sigma_\ell = \sqrt{1 - \frac{4 m_\ell^2}{m_a^2}}.
  $$
  Whenever $F_{a\gamma\gamma}(0,0) \neq 0$, the normalized amplitude $\mathcal{A}_\ell = \mathcal{M}_{\mathrm{red},\ell}/F_{a\gamma\gamma}$ and branching-ratio ratio $\Gamma(a\to\ell^+\ell^-)/\Gamma(a\to\gamma\gamma) = 2\sigma_\ell(\alpha/\pi)^2(m_\ell^2/m_a^2)|\mathcal{A}_\ell|^2$ are also reported. If a nonzero pointlike contact coupling $C_{\mathrm{UV}} = c_\gamma(\mu_{\mathrm{had}})/(4\pi^2 f_a) \neq 0$ is passed, the evaluator raises `ValueError`, because a constant TFF produces a $\ln\Lambda$ ultraviolet divergence requiring a matched local ALP--lepton counterterm ([alp-unnormalized-lepton-loop.md](alp-unnormalized-lepton-loop.md)).

# Inputs and provenance

- Staged technical plan and Step 6 specification: [alp-gluophilic-tff-branch-plan.md](alp-gluophilic-tff-branch-plan.md).
- Unnormalized two-photon loop definition, coherent width formula, and two-real-photon discontinuity: [alp-unnormalized-lepton-loop.md](alp-unnormalized-lepton-loop.md) and [alp-lepton-pair-normalization.md](alp-lepton-pair-normalization.md) [@Messerli:2025rnv; @Alda:2026nrd].
- Source-linear doubly virtual ALP TFF spectral export (`SpectralDecomposition`, dispersive $\rho, \omega, \phi$ propagators, Prescription A/B matching, OZI bounds, and `Messerli:2025rnv` Eq. (4.7) asymptotic specification): [alp-doubly-virtual-tff-library.md](alp-doubly-virtual-tff-library.md) and [`scripts/alp_doubly_virtual_tff_library.py`](../../../scripts/alp_doubly_virtual_tff_library.py) [@Alda:2026nrd; @Kampf:2011ty; @Messerli:2025rnv; @Bali:2021qem; @Hoferichter:2018kwz; @Ruiz-Femenia:2003jdx; @Roig:2013baa].
- Passarino--Veltman dispersive integral kernel, massive asymptotic loop representation, and Table 1 / Table 2 benchmarks: [loop-evaluation-and-contour-control.md](../../extracts/Messerli:2025rnv/loop-evaluation-and-contour-control.md), [dilepton-loop-formalism.md](../../extracts/Messerli:2025rnv/dilepton-loop-formalism.md), and [doubly-virtual-tff-decomposition.md](../../extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md) [@Messerli:2025rnv].

# Method and Passarino--Veltman formulas

## 1. Swappable Passarino--Veltman backend (`AnalyticPVBackend` and `PyCollierPVBackend`)

Scalar one-loop functions are accessed through the abstract `PassarinoVeltmanBackend` interface:
- **`AnalyticPVBackend` (default):**
  - Cancellation-free subtracted two-point integral (`Messerli:2025rnv` Eq. (2.14)): for $r = 4 m_\ell^2 / x < 1$, writing $\sigma = \sqrt{1 - r}$ and $\delta = r / (1 + \sigma)$ removes catastrophic small-$r$ cancellation down to $m_\ell = m_e$:
    $$
    \bar B_0(x, m_\ell)
    = \frac{2}{1 + \sigma}\ln\frac{m_\ell^2}{x} + \frac{4\sigma}{r}\ln\!\left(1 - \frac{\delta}{2}\right),
    $$
    matching $\bar B_0(4 m_\ell^2, m_\ell) = -4\ln 2$ and $\bar B_0(x, m_\ell) = \frac{x}{2 m_\ell^2}[\ln(m_\ell^2/x) - 2\sqrt{r-1}\arctan\sqrt{r-1}]$ for $r > 1$.
  - Scalar three-point integral $C_0(p_1^2, p_2^2, p_3^2; m_1^2 - i0, m_2^2 - i0, m_3^2 - i0)$ in the cyclic Package-X / COLLIER ordering ($\Delta = \alpha_1 m_1^2 + \alpha_2 m_2^2 + \alpha_3 m_3^2 - \alpha_1\alpha_2 p_1^2 - \alpha_2\alpha_3 p_2^2 - \alpha_3\alpha_1 p_3^2 - i0$): evaluated via the projective three-edge dilogarithm decomposition with exact analytic causal $-i0$ branch tracking on every real root ($w > 1$: $\operatorname{Li}_2(w + i s 0^+) = \frac{\pi^2}{3} - \frac{1}{2}\ln^2 w - \operatorname{Li}_2(1/w) + i s \pi \ln w$). For real $\lambda(p_1^2, p_2^2, p_3^2) > 0$ (which holds for every decay $m_a > 2 m_\ell$ and every auxiliary $C_0$ in `Messerli:2025rnv` Eq. (4.11)), Vieta stabilization $t_k - r_{\mathrm{hi}} = Q(y_0)/[A_k(t_k - r_{\mathrm{lo}})]$ using `scipy.special.spence` achieves $10^{-12}\text{--}10^{-16}$ accuracy in `hybrid` mode, with automatic `mpmath` fallback on degeneracies, below-threshold kinematics, and high-virtuality tails ($\max(x, y) > 5000\,q^2$, guaranteeing $< 3\times 10^{-8}$ relative accuracy everywhere). Full arbitrary-precision mode (`precision_mode='mpmath'`, 35–50 digits) is available for independent cross-checks.
- **`PyCollierPVBackend` (adapter hook):** Lazy-imports `pyCollier` (raising a descriptive `ImportError` if absent, since `pyCollier<=0.3.3` currently pins `numpy<2` and fetches COLLIER from HepForge) and maps directly onto the identical cyclic `b0_bar`/`c0` convention so switching to COLLIER requires only passing `backend=PyCollierPVBackend()`.

## 2. Double-propagator and SymPy-derived single-propagator integral kernels

- **Double-propagator integral kernel (`Messerli:2025rnv` Eq. (2.13)):**
  $$
  K_\ell^{\mathrm{disp}}(x, y)
  = \frac{1}{2 q^2}\big[x\,\bar B_0(y, m_\ell) + y\,\bar B_0(x, m_\ell)\big]
  + L(x, y) - L(x, 0) - L(0, y) + L(0, 0),
  \qquad
  L(x, y) = \frac{\lambda(x, y, q^2)}{2 q^2} C_0(m_\ell^2, m_\ell^2, q^2; x, m_\ell^2, y).
  $$
  Each `DoublePropagatorTerm` $c_{ij}^{\mathrm{phat}}\,\hat P_i(s_1)\hat P_j(s_2)$ in `SpectralDecomposition` contracts directly against $K_\ell^{\mathrm{disp}}(x_{i,k}, x_{j,l})$ using the exported unit-sum weights `k_disp_weights`, precomputing 1D $\bar B_0(x_k, m_\ell)$ and $L(x_k, 0)$ arrays and exploiting $x \leftrightarrow y$ symmetry on diagonal channels. Compact quadrature orders (`n_quad_rho=32`, `n_quad_omega=32`, `n_quad_phi_panel=12`) are verified converged to $< 10^{-5}$ against `n_quad_rho=128`.
- **Exact closed-form single-propagator integral kernel (Prescription B):** Derived in $d$ dimensions by `derive_single_propagator_kernel_sympy()` in `scripts/alp_lepton_pair_loop.py`, confirming exact cancellation of the constant term and the ultraviolet pole $\Delta_{\mathrm{UV}}$:
  $$
  K_\ell^{\mathrm{single}}(x)
  \equiv \lim_{y\to\infty} K_\ell^{\mathrm{disp}}(x, y)
  = L(0, 0) - L(x, 0)
  + \left(\frac{1}{2} + \frac{x}{2 q^2} + \frac{x}{4 m_\ell^2}\right)\bar B_0(x, m_\ell)
  + \frac{x}{4 m_\ell^2}\left(1 + \ln\frac{x}{m_\ell^2}\right).
  $$
  The cancellation-sensitive combination $\frac{x}{4 m_\ell^2}[\bar B_0(x, m_\ell) + 1 + \ln(x/m_\ell^2)] = \frac{1}{2}\ln(m_\ell^2/x) + \frac{1}{4} + \mathcal{O}(m_\ell^2/x)$ is evaluated in arbitrary-precision `mpmath` whenever $4 m_\ell^2/x < 10^{-2}$ (or via an exact series in $\delta = 1 - \sigma$), and verified against $\lim_{y\to\infty} K_\ell^{\mathrm{disp}}(x, y)$ in 50-digit `mpmath` in both Euclidean and open-cut timelike kinematics. By $k \leftrightarrow q - k$ symmetry, each `SinglePropagatorTerm` $c_i^{\mathrm{phat}}[\hat P_i(s_1) + \hat P_i(s_2)]$ contributes $2 c_i^{\mathrm{phat}}\sum_k \tilde w_{i,k} K_\ell^{\mathrm{single}}(x_{i,k})$.

## 3. Unnormalized massive asymptotic loop integral and small-$m_a^2/s_m$ handoff

Cancelling $F_{P\gamma\gamma}(0,0)$ analytically in `Messerli:2025rnv` Eqs. (4.11)–(4.13) renders $\mathcal{M}_{\mathrm{red},\ell}^{\mathrm{asym}} = \bar F_{\mathrm{asym}}^{\mathrm{eff}}\,I_{\mathrm{asym}}(m_a, m_\ell, s_m)$ strictly linear in $\bar F_{\mathrm{asym}}^{\mathrm{eff}}$ and nonsingular everywhere, including where $F_{a\gamma\gamma}(0,0) = 0$.
- For $m_a^2 / s_m \ge 0.02$: direct Gauss--Legendre quadrature over $x = \sin t \in [-1, 1]$ and $v = 2 s_m / u \in [2 s_m, v_{\max}]$ (`n_v = 9, n_t = 9`, cached per $(m_a, m_\ell, s_m, v_{\max})$), using 24-digit `mpmath` for $m_\ell < 0.01\,\mathrm{GeV}$ to eliminate $\mathcal{O}(m_\ell^2)$ cancellation in the $c(v)$ bracket (relative accuracy $< 2\times 10^{-5}$ at $\eta'$ and $< 2\times 10^{-7}$ at the handoff) and the fast Vieta-stabilized backend for $m_\ell \ge 0.01\,\mathrm{GeV}$.
- For $m_a^2 / s_m < 0.02$: smooth handoff to the massless asymptotic loop integral `Messerli:2025rnv` Eqs. (4.8)–(4.9) (preserving exact finite-$m_\ell$ dependence) plus the pure TFF-mass difference between `Messerli:2025rnv` Eq. (4.14) and the SymPy-derived $m_\ell = 0$ expansion of Eq. (2.16) (avoiding double counting the kinematic $\frac{11}{180}m_a^2/s_m$ shift already present in Eq. (4.8)):
  $$
  \Delta_{\mathrm{mass}}\!\left(\frac{m_a^2}{s_m}\right)
  = -\frac{1}{s_m}\left[\frac{3}{40}\frac{m_a^2}{s_m}
  + \frac{241}{3360}\frac{m_a^4}{s_m^2}
  + \frac{389}{8064}\frac{m_a^6}{s_m^3}
  + \frac{428833}{13305600}\frac{m_a^8}{s_m^4}\right].
  $$
  Continuity across $m_a^2/s_m = 0.02$ holds to $< 10^{-6}$ (well inside $10^{-4}$).

# Validation against `Messerli:2025rnv` Table 1 and Table 2

All validation tables below are produced deterministically by `.venv/bin/python scripts/alp_lepton_pair_loop.py`.

## 1. `Messerli:2025rnv` Table 1 (asymptotic reduced amplitudes, $x_{\max} = 10^3\,\mathrm{GeV}^2$, $v_{\max} = 2\times 10^3\,\mathrm{GeV}^2$)

Using `Messerli:2025rnv` Table 1 inputs ($s_m^{\pi^0} = 1.7\,\mathrm{GeV}^2$, $s_m^\eta = 1.4\,\mathrm{GeV}^2$, $s_m^{\eta'} = 1.5\,\mathrm{GeV}^2$; $\bar F_{\mathrm{asym}}^{\pi^0} = 2 F_\pi$, $\bar F_{\mathrm{asym}}^\eta = 0.186\,\mathrm{GeV}$, $\bar F_{\mathrm{asym}}^{\eta'} = 0.264\,\mathrm{GeV}$; $F_{\pi^0\gamma\gamma} = 0.2744$, $F_{\eta\gamma\gamma} = 0.2736$, $F_{\eta'\gamma\gamma} = 0.3437\,\mathrm{GeV}^{-1}$):

| Mode | Massless Eq. (4.8) | Ref. (`Messerli:2025rnv`) | Massive Eq. (4.11) | Ref. (`Messerli:2025rnv`) | $\mathcal{O}(M_P^8)$ Eq. (4.14) | Ref. (`Messerli:2025rnv`) |
|---|---:|---:|---:|---:|---:|---:|
| $\pi^0 \to e^+e^-$ | $-0.0990$ | $-0.0990$ | $-0.0994$ | $-0.0993$ | $-0.0994$ | $-0.0993$ |
| $\eta \to e^+e^-$ | $-0.1278$ | $-0.1278$ | $-0.1375$ | $-0.1374$ | $-0.1375$ | $-0.1374$ |
| $\eta \to \mu^+\mu^-$ | $-0.1264$ | $-0.1264$ | $-0.1358$ | $-0.1358$ | $-0.1375$ | $-0.1374$ |
| $\eta' \to e^+e^-$ | $-0.1487$ | $-0.1487$ | $-0.1957$ | $-0.1957$ | $-0.1939$ | $-0.1938$ |
| $\eta' \to \mu^+\mu^-$ | $-0.1467$ | $-0.1466$ | $-0.1914$ | $-0.1913$ | $-0.1939$ | $-0.1938$ |

Every entry reproduces `Messerli:2025rnv` Table 1 to $0.0000\text{--}0.0001$ ($< 10^{-3}$ relative accuracy).

## 2. Neutral-meson pole-residue reduced amplitudes $\mathcal{A}_\ell$ vs `Messerli:2025rnv` Table 2 and Sec. 5.2

Evaluated on the `Alda:2026nrd` LO $U(3)$ pole-residue profiles (Prescription A, `BL`, dispersive $\rho$, narrow $\omega/\phi$, $s_m = 1.5\,\mathrm{GeV}^2$, excluding the small $\pm 0.032$ SM $Z$-exchange term):

| Mode | $m_P$ [GeV] | $\operatorname{Re}\mathcal{A}_\ell$ | $\operatorname{Im}\mathcal{A}_\ell$ | $\operatorname{Im}_{\gamma\gamma}\mathcal{A}_\ell$ | $\mathcal{A}_\ell^{\mathrm{asym}}$ | Literature (`Messerli:2025rnv`) |
|---|---:|---:|---:|---:|---:|---:|
| $\pi^0 \to e^+e^-$ | $0.1350$ | $+10.2443$ | $-17.5195$ | $-17.5195$ | $-0.1150$ | $+10.11(10) - 17.52\,i$ |
| $\eta \to e^+e^-$ | $0.4941$ | $+29.4953$ | $-21.5265$ | $-21.5958$ | $-0.1262$ | $+31.25(15) - 21.84\,i^*$ |
| $\eta \to \mu^+\mu^-$ | $0.4941$ | $-1.5382$ | $-5.1733$ | $-5.1899$ | $-0.1249$ | $-1.21(10) - 5.45\,i^*$ |
| $\eta' \to e^+e^-$ | $0.9578$ | $+46.1104$ | $-19.0403$ | $-23.6751$ | $-0.1940$ | $+46.76(24) - 18.87\,i$ |
| $\eta' \to \mu^+\mu^-$ | $0.9578$ | $+2.8465$ | $-5.6783$ | $-7.0604$ | $-0.1897$ | $+3.11(13) - 5.63\,i$ |

$^*$The LO $\eta$ pole lies at $0.4941\,\mathrm{GeV}$, about $54\,\mathrm{MeV}$ below the physical mass. The real muon amplitude differs by $3.3$ quoted reference errors, but the comparison uses different kinematics and cannot isolate a mass effect. For $\eta'$ the electron and muon real parts lie respectively $2.7$ and $2.0$ reference errors low. Both imaginary parts agree to within $1\%$. These narrow-isoscalar comparisons do not test the dressed $\omega,\phi$ used at the upper ALP masses. A [separate run](u3-vvp-coupling-pole-sensitivity.md) at the $\eta'$ pole dresses both isoscalars. The real parts change from $46.1104$ to $46.0576$ for electrons and from $2.8465$ to $2.8243$ for muons. The normalized propagators leave $F(0,0)$ unchanged.

# Purely gluophilic ALP benchmarks and uncertainty budgets

Evaluated for $c_G = 1$, $c_q^{AP} = c_\gamma = c_\ell = 0$ at $\mu_{\mathrm{had}}$, $f_a = 1\,\mathrm{TeV}$ (Hypothesis 2 reference, $d_2=0$, `BL`, Prescription A with $M_{V'} = 1.45\,\mathrm{GeV}$, dispersive $\rho$ with $p_{R,\rho} = M_\rho$, narrow $\omega/\phi$ for $m_a < 0.75\,\mathrm{GeV}$ and dressed $\omega/\phi$ for $m_a \ge 0.75\,\mathrm{GeV}$, $s_m = 1.5\,\mathrm{GeV}^2$, $\mu_0 = 1.0\,\mathrm{GeV}$).

## 1. Central unnormalized amplitudes, partial widths, and ratios

### Channel $a \to e^+e^-$

| $m_a$ [GeV] | $F_{a\gamma\gamma}(0,0)$ [$\mathrm{GeV}^{-1}$] | $\operatorname{Re}\mathcal{M}_{\mathrm{red},e}$ [$\mathrm{GeV}^{-1}$] | $\operatorname{Im}\mathcal{M}_{\mathrm{red},e}$ [$\mathrm{GeV}^{-1}$] | $\operatorname{Im}_{\gamma\gamma}\mathcal{M}_{\mathrm{red},e}$ [$\mathrm{GeV}^{-1}$] | $\Gamma(a\to e^+e^-)$ [GeV] | $\Gamma_{ee}/\Gamma_{\gamma\gamma}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $-4.8455\times 10^{-5}$ | $-2.2533\times 10^{-6}$ | $+6.9784\times 10^{-4}$ | $+6.9784\times 10^{-4}$ | $2.8689\times 10^{-24}$ | $2.3373\times 10^{-7}$ |
| $0.25$ | $-4.4284\times 10^{-5}$ | $-7.9697\times 10^{-4}$ | $+8.6156\times 10^{-4}$ | $+8.6156\times 10^{-4}$ | $4.0582\times 10^{-23}$ | $3.1667\times 10^{-8}$ |
| $0.40$ | $-7.7829\times 10^{-5}$ | $-1.9620\times 10^{-3}$ | $+1.6286\times 10^{-3}$ | $+1.6291\times 10^{-3}$ | $3.0648\times 10^{-22}$ | $1.8903\times 10^{-8}$ |
| $0.65$ | $-6.8434\times 10^{-6}$ | $-1.7876\times 10^{-4}$ | $+1.5735\times 10^{-4}$ | $+1.5368\times 10^{-4}$ | $4.3444\times 10^{-24}$ | $8.0766\times 10^{-9}$ |
| $0.85$ | $-6.4187\times 10^{-5}$ | $-2.6713\times 10^{-3}$ | $+1.3744\times 10^{-3}$ | $+1.4956\times 10^{-3}$ | $9.0404\times 10^{-22}$ | $8.5431\times 10^{-9}$ |
| $1.00$ | $+1.5857\times 10^{-4}$ | $+7.5292\times 10^{-3}$ | $-2.8399\times 10^{-3}$ | $-3.7757\times 10^{-3}$ | $7.6311\times 10^{-21}$ | $7.2562\times 10^{-9}$ |

### Channel $a \to \mu^+\mu^-$

| $m_a$ [GeV] | $F_{a\gamma\gamma}(0,0)$ [$\mathrm{GeV}^{-1}$] | $\operatorname{Re}\mathcal{M}_{\mathrm{red},\mu}$ [$\mathrm{GeV}^{-1}$] | $\operatorname{Im}\mathcal{M}_{\mathrm{red},\mu}$ [$\mathrm{GeV}^{-1}$] | $\operatorname{Im}_{\gamma\gamma}\mathcal{M}_{\mathrm{red},\mu}$ [$\mathrm{GeV}^{-1}$] | $\Gamma(a\to \mu^+\mu^-)$ [GeV] | $\Gamma_{\mu\mu}/\Gamma_{\gamma\gamma}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $0.25$ | $-4.4284\times 10^{-5}$ | $+1.8235\times 10^{-4}$ | $+1.5523\times 10^{-4}$ | $+1.5523\times 10^{-4}$ | $3.8597\times 10^{-20}$ | $3.0118\times 10^{-5}$ |
| $0.40$ | $-7.7829\times 10^{-5}$ | $+2.0732\times 10^{-4}$ | $+3.6064\times 10^{-4}$ | $+3.6077\times 10^{-4}$ | $2.9610\times 10^{-19}$ | $1.8262\times 10^{-5}$ |
| $0.65$ | $-6.8434\times 10^{-6}$ | $+2.9395\times 10^{-5}$ | $+4.1647\times 10^{-5}$ | $+4.0676\times 10^{-5}$ | $8.0477\times 10^{-21}$ | $1.4961\times 10^{-5}$ |
| $0.85$ | $-6.4187\times 10^{-5}$ | $-9.0345\times 10^{-5}$ | $+3.9589\times 10^{-4}$ | $+4.3078\times 10^{-4}$ | $6.8399\times 10^{-19}$ | $6.4636\times 10^{-6}$ |
| $1.00$ | $+1.5857\times 10^{-4}$ | $+5.2112\times 10^{-4}$ | $-8.5729\times 10^{-4}$ | $-1.1397\times 10^{-3}$ | $4.9566\times 10^{-18}$ | $4.7132\times 10^{-6}$ |

### Exact $F_{a\gamma\gamma}(0,0) = 0$ zero crossing

In the baseline LO $U(3)$ model, $F_{a\gamma\gamma}(0,0)$ passes smoothly through zero at $m_a^* \simeq 0.63\,\mathrm{GeV}$ (between the $\eta$ and $\eta'$ poles). At $m_a = m_a^*$, the two-real-photon discontinuity vanishes identically ($\operatorname{Im}_{\gamma\gamma}\mathcal{M}_{\mathrm{red},\ell} = 0$), while the unnormalized off-shell dispersive loop and its open $\pi^+\pi^-\gamma$ absorptive part remain finite, smooth, and nonzero. The pole mass offset limits the physical precision of this location. The extra digits in the numerical test below identify its input.
- $a \to e^+e^-$: $\mathcal{M}_{\mathrm{red},e}(m_a^*) = (+6.0752 + 0.5260\,i)\times 10^{-5}\,\mathrm{GeV}^{-1}$, $\Gamma(a\to e^+e^-) = 2.7447\times 10^{-25}\,\mathrm{GeV}$.
- $a \to \mu^+\mu^-$: $\mathcal{M}_{\mathrm{red},\mu}(m_a^*) = (+2.8080 + 0.1375\,i)\times 10^{-5}\,\mathrm{GeV}^{-1}$, $\Gamma(a\to \mu^+\mu^-) = 2.3479\times 10^{-21}\,\mathrm{GeV}$.

The dispersive $\rho$ includes $\pi^+\pi^-\gamma$ above $2M_\pi$. Keeping the $\omega$ narrow omits the $3\pi\gamma$ continuum between its threshold and $0.75\,\mathrm{GeV}$. In both channels the magnitude of the imaginary part exceeds the two-photon contribution at $0.65\,\mathrm{GeV}$ and falls below it by $8.1\%$ at $0.85\,\mathrm{GeV}$ and $24.8\%$ at $1.00\,\mathrm{GeV}$.

## 2. Partial uncertainty budget on $\Gamma(a \to \ell^+\ell^-)$ [%]

Five separated systematic groups are evaluated at every benchmark mass:
- **(i) `sm+mu0`:** $s_m \in [1.3, 1.9]\,\mathrm{GeV}^2$ and singlet RG scale $\mu_0 \in [1.0, 2.0]\,\mathrm{GeV}$;
- **(ii) `MVp+AB`:** $M_{V'} \in [1.3, 1.7]\,\mathrm{GeV}$ and Prescription A vs Prescription B;
- **(iii) `BLfit` / `LMD*`:** `Kampf:2011ty` `BL` vs `BL_fit` ($\delta_{\mathrm{BL}} = -0.055$, $\kappa^{VVP} = +0.57\,\mathrm{GeV}$); vector-only `LMD` ($\kappa_3^{PV} = \kappa^{VVP} = 0$) is listed separately as an independent cross-check and excluded from the baseline quadrature sum `Tot`;
- **(iv) `OZI_eta` / `OZI_etap`:** double-trace OZI coupling $\kappa_{13}^V = \pm 0.00055\,\mathrm{GeV}^{-1}$ ($\eta$ $2\sigma$ bound) and $\pm 0.00194\,\mathrm{GeV}^{-1}$ ($\eta'$ $2\sigma$ conservative envelope from [alp-doubly-virtual-tff-library.md](alp-doubly-virtual-tff-library.md));
- **(v) `wid+pR`:** narrow vs dressed $\omega, \phi$ and $p_{R,\rho} \in [0.4, 1.2]\,\mathrm{GeV}$.

### Uncertainty budget for $\Gamma(a \to e^+e^-)$ [%]

| $m_a$ [GeV] | (i) `sm+mu0` | (ii) `MVp+AB` | (iii) `BLfit` | (iii) `LMD*` | (iv) `OZI_eta` | (iv) `OZI_etap` | (v) `wid+pR` | `Tot(eta)` | `Tot(etap)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $0.00$ | $0.00$ | $0.02$ | $0.06$ | $0.70$ | $2.49$ | $0.00$ | $0.70$ | $2.49$ |
| $0.25$ | $0.12$ | $0.03$ | $0.10$ | $2.07$ | $0.24$ | $0.85$ | $0.37$ | $0.47$ | $0.94$ |
| $0.40$ | $0.12$ | $0.13$ | $0.18$ | $3.24$ | $3.63$ | $13.11$ | $0.57$ | $3.69$ | $13.12$ |
| $0.65$ | $0.06$ | $3.48$ | $2.01$ | $23.44$ | $152.97$ | $853.28$ | $0.81$ | $153.03$ | $853.29$ |
| $0.85$ | $0.16$ | $0.65$ | $0.09$ | $1.77$ | $19.28$ | $75.59$ | $0.18$ | $19.30$ | $75.60$ |
| $1.00$ | $0.24$ | $0.55$ | $0.09$ | $2.63$ | $16.08$ | $62.09$ | $0.22$ | $16.09$ | $62.09$ |

### Uncertainty budget for $\Gamma(a \to \mu^+\mu^-)$ [%]

| $m_a$ [GeV] | (i) `sm+mu0` | (ii) `MVp+AB` | (iii) `BLfit` | (iii) `LMD*` | (iv) `OZI_eta` | (iv) `OZI_etap` | (v) `wid+pR` | `Tot(eta)` | `Tot(etap)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.25$ | $0.62$ | $0.15$ | $0.48$ | $8.67$ | $0.27$ | $0.97$ | $1.46$ | $1.68$ | $1.92$ |
| $0.40$ | $0.46$ | $0.38$ | $0.34$ | $6.67$ | $4.11$ | $14.86$ | $1.27$ | $4.35$ | $14.93$ |
| $0.65$ | $0.22$ | $7.81$ | $1.04$ | $9.31$ | $97.65$ | $507.05$ | $2.96$ | $98.01$ | $507.12$ |
| $0.85$ | $0.29$ | $0.54$ | $0.40$ | $4.80$ | $19.96$ | $78.61$ | $1.32$ | $20.02$ | $78.63$ |
| $1.00$ | $1.03$ | $0.91$ | $0.40$ | $5.51$ | $16.72$ | $65.01$ | $1.73$ | $16.87$ | $65.05$ |

The totals combine only the listed variations. At $0.85$ and $1.00\,\mathrm{GeV}$ the $\eta$ constraint gives roughly $16$–$20\%$ and the alternative $\eta'$ envelope $62$–$79\%$. Both assume fixed single-trace couplings. Near $0.65\,\mathrm{GeV}$ a shift of the cancellation can dominate the relative change.

In the [split-vector Hypothesis 2 calculation](u3-vvp-coupling-pole-sensitivity.md), transferring $d_2=-0.006015$ from the degenerate-vector $\eta'$ comparison changes the electron and muon widths by $+40.4\%$ and $+38.6\%$ at $0.85\,\mathrm{GeV}$, and by $+75.3\%$ and $+73.0\%$ at $1\,\mathrm{GeV}$. This is a sensitivity test. The input was chosen using a different vector spectrum and a single pole.

The totals omit the [choice of singlet couplings and vector masses](alp-kampf-tff-mapping.md), higher chiral orders and the mismatch of singly and doubly virtual normalizations. The [small-mass comparison](alp-tff-li-2026xhe-comparison.md) suggests a $7$–$11\%$ change in a rate if the entire amplitude rescales uniformly. This assumption is untested for the off-shell loop. Adding that estimate in quadrature would require a model of its correlations with the other variations.

# Verification

Executed cleanly in `.venv`:
```text
.venv/bin/python scripts/alp_lepton_pair_loop.py --test -v
.venv/bin/python scripts/alp_lepton_pair_loop.py
```
All 8 unit tests pass in $16.7\,\mathrm{s}$:
1. `test_b0_bar_and_single_propagator_kernel_sympy_and_large_y_limit`: checks cancellation-free $\bar B_0$ against `scipy.integrate.quad` across $r \ll 1$, $r = 1$, and $r > 1$; executes the SymPy $d$-dimensional derivation of $K_\ell^{\mathrm{single}}(x)$ (confirming zero constant and zero $\Delta_{\mathrm{UV}}$); verifies `eval_k_single` against $\lim_{y\to\infty} K_\ell^{\mathrm{disp}}(x, y)$ in 50-digit `mpmath` in Euclidean and open-cut kinematics.
2. `test_c0_and_k_disp_branch_cuts_vs_feynman_quadrature`: verifies exact causal $-i0$ branch-cut signs and values of $C_0$ (both `hybrid` and 50-digit `mpmath`) against independent adaptive Feynman-parameter quadrature below $2 M_\pi$, above a single hadronic cut, and above double hadronic cuts (including the $x = y$ diagonal), plus symmetry and continuity of $K_\ell^{\mathrm{disp}}(x, y)$.
3. `test_messerli_table1_asymptotic_benchmarks`: reproduces all 5 modes and all 3 columns (massless Eq. (4.8), massive Eq. (4.11), and $\mathcal{O}(M_P^8)$ Eq. (4.14)) of `Messerli:2025rnv` Table 1 to $< 10^{-3}$ relative accuracy.
4. `test_messerli_table2_and_pole_residue_benchmarks`: verifies $\operatorname{Im}_{\gamma\gamma}\mathcal{A}_\ell$ (`Messerli:2025rnv` Eq. (2.9)), narrow-pole $K_\ell^{\mathrm{disp}}(M_{\omega,\phi}^2, M_{\omega,\phi}^2)$, and neutral-meson pole-residue reduced amplitudes $\mathcal{A}_\ell$ against `Messerli:2025rnv` Table 2 and Sec. 5.2.
5. `test_two_photon_discontinuity_and_hadronic_cut_openings`: verifies exact $\operatorname{Im}[F_{a\gamma\gamma}\mathcal{A}_\ell] = F_{a\gamma\gamma}\operatorname{Im}_{\gamma\gamma}\mathcal{A}_\ell$ to $< 10^{-6}$ below $2 M_\pi$ (Prescription A and B, $e$ and $\mu$), smooth $\pi^+\pi^-\gamma$ cut opening above $2 M_\pi$ from dispersive $\rho$, and $3\pi\gamma$ cut opening near $M_\omega$ from dressed $\omega$.
6. `test_asymptotic_uv_convergence_handoff_helicity_and_grid_convergence`: verifies $\mathcal{O}(1/v_{\max})$ UV convergence as $v_{\max}\to\infty$, $< 10^{-4}$ handoff continuity at $m_a^2/s_m = 0.02$, $m_\ell \ln(m_\ell^2/m_a^2)$ helicity suppression scaling, and compact dispersive quadrature convergence (`n_quad_rho=32` vs `128` to $< 10^{-4}$).
7. `test_nonsingular_zero_crossing_of_c_gamma_hat`: locates the exact $F_{a\gamma\gamma}(0,0) = 0$ crossing ($m_a^* = 0.626328\,\mathrm{GeV}$) and verifies finite, smooth, nonzero $\mathcal{M}_{\mathrm{red},\ell}$ and $\Gamma(a\to\ell^+\ell^-)$ across $m_a^* \pm 2\,\mathrm{MeV}$ for both $e^+e^-$ and $\mu^+\mu^-$.
8. `test_swappable_pv_backend_interface`: verifies `PyCollierPVBackend` raises a clean `ImportError` when `pyCollier` is absent and verifies full routing through an injected custom `PassarinoVeltmanBackend` implementation.
