---
title: Strategies for extending the doubly virtual ALP TFF and dilepton loop above 1 GeV
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Messerli:2025rnv, Aloni:2018vki, Balkin:2025enj, Ovchynnikov:2025gpx, Bai:2025fvl, Bauer:2020jbp, Fujiwara:1984mp]
provenance: assumption
---

# Scope and provenance

This note records the physical obstructions that terminate the chiral and resonance-chiral doubly virtual ALP transition form factor $F_{a\gamma^*\gamma^*}(s_1, s_2)$ and two-photon decay $a \to \ell^+\ell^-$ at $m_a = 1.0\,\mathrm{GeV}$, and evaluates approximation strategies above $1\,\mathrm{GeV}$ in light of `Aloni:2018vki`, `Balkin:2025enj`, `Ovchynnikov:2025gpx`, `Bai:2025fvl`, `Bauer:2020jbp`, and `Messerli:2025rnv`. All notation follows `Alda:2026nrd` and [alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md) with canonical $\epsilon^{0123} = +1$.

Established algebraic and analyticity obstructions from our derived $m_a \le 1.0\,\mathrm{GeV}$ framework are separated explicitly from phenomenological continuation proposals and conjectures above $1\,\mathrm{GeV}$.

Inputs consulted:
- Low-energy TFF and loop framework: [alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md), [alp-excited-pseudoscalar-sensitivity.md](alp-excited-pseudoscalar-sensitivity.md), [alp-gluophilic-lepton-pair-loop.md](alp-gluophilic-lepton-pair-loop.md).
- Literature extracts: [Aloni:2018vki VMD extract](../../extracts/Aloni:2018vki/vector-meson-dominance.md), [Balkin:2025enj data-driven extract](../../extracts/Balkin:2025enj/vector-data-driven.md), [Ovchynnikov:2025gpx resonance extract](../../extracts/Ovchynnikov:2025gpx/vector-extension.md), [Bai:2025fvl matching extract](../../extracts/Bai:2025fvl/no-axial-vector-and-rcht-matching.md), [Bauer:2020jbp photon-normalization extract](../../extracts/Bauer:2020jbp/photon-operator-normalization.md), and [Messerli:2025rnv decomposition extract](../../extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md).

# 1. Established breakdowns above $m_a = 1.0\,\mathrm{GeV}$

Four quantitative failures occur when the low-energy construction is pushed beyond $m_a = 1.0\,\mathrm{GeV}$:

1. **Breakdown of LO $U(3)$ ChPT and spurious $m_a^2/M_V^4$ sign flip:**
   The following extrapolation uses degenerate vectors, $\delta_{\mathrm{BL}}=\delta_A=0$ and assumes the [reference derivative prescription](alp-kampf-tff-mapping.md) with $d_2=0$. For a hadronic-scale purely gluophilic ALP ($c_q^{AP} = 0$, $c_\gamma(\mu_{\mathrm{had}}) = 0$), the no-mixing quark coupling decouples above $m_{\eta'}$ as $\widehat c_q^A = -\mathbb{M}_a^{-1}(C) \to -\frac{m_0^2}{3 m_a^2} c_G \mathbf{1} + \mathcal{O}(m_0^4 / m_a^4)$, so the rotated Wess--Zumino--Witten coupling $\widehat c_\gamma(m_a) = -2 N_C \operatorname{tr}(Q^2 \widehat c_q^A)$ falls as $1/m_a^2$. By contrast, the $\mathcal{O}(p^6)$ resonance-chiral derivative piece $+\frac{2 f_\pi^2 m_a^2}{f_a F_V^2}\operatorname{tr}(T_i T_j \widehat c_q^A)$ in the two-vector coefficient grows as $m_a^2$ relative to the anomaly:
   $$
   F_{a\gamma\gamma}(0,0)\Big|_{M_i=M_V,\,\mathrm{OZI}=0}
   = \frac{1}{f_a}\operatorname{tr}\!\big(Q^2 \widehat c_q^A\big)\!\left(-\frac{N_C}{2\pi^2} + \frac{2 f_\pi^2 m_a^2}{M_V^4}\right).
   $$
   The $\mathcal{O}(p^6)$ term equals $100\%$ of the leading anomaly and flips the sign of $F_{a\gamma\gamma}(0,0)$ at
   $$
   m_a = \sqrt{\frac{N_C}{4\pi^2}}\frac{M_V^2}{f_\pi} \approx 1.78\,\mathrm{GeV},
   $$
   and approaches a spurious nonzero constant $-\frac{4 f_\pi^2 m_0^2}{9 f_a M_V^4} c_G$ as $m_a \to \infty$ instead of decoupling. Likewise, the LO ChPT axial matrix element $\langle 0 | \bar q_f \gamma_\sigma \gamma_5 q_f | a(p) \rangle = -2 i \frac{f_\pi^2}{f_a}(\widehat c_q^A)_{ff} p_\sigma$ fails once $m_a$ enters the excited pseudoscalar continuum.

2. **Analyticity ceiling of `Messerli:2025rnv` Eq. (4.7):**
   Finite-$m_a$ kinematics in `Messerli:2025rnv` Eq. (4.7) shifts the onset of the asymptotic branch cut down to $s_{\mathrm{thr}}^{\mathrm{asym}}(s_m, m_a) = s_m - \frac{m_a}{2}\sqrt{4 s_m - m_a^2}$. Avoiding a spurious asymptotic imaginary part in the two-photon dilepton loop requires $4 s_{\mathrm{thr}}^{\mathrm{asym}} > m_a^2$, equivalently
   $$
   s_m > \frac{5}{4} m_a^2.
   $$
   At $m_a=1\,\mathrm{GeV}$ the default branch point already lies below $M_\rho$ at about $0.62\,\mathrm{GeV}$. At $s_m = 1.5\,\mathrm{GeV}^2$, this bound fails at $m_a \approx 1.10\,\mathrm{GeV}$. Raising $s_m$ artificially opens an unmodeled gap $[1.5\,\mathrm{GeV}^2, \frac{5}{4}m_a^2]$; physically, Eq. (4.7) relies on a soft-meson light-cone distribution amplitude ($m_a^2 < s_m$) that does not apply once $m_a$ itself becomes a hard scale.

3. **New open single- and double-hadronic cuts inside $a \to \ell^+\ell^-$:**
   Above $1.0\,\mathrm{GeV}$, additional single-hadronic cuts ($\phi\gamma$, $K\bar K\gamma$, $\rho'\gamma$, $\omega'\gamma$, $\phi'\gamma$, $\eta\pi\pi\gamma$, $4\pi\gamma$) and double-hadronic cuts where $\sqrt{x} + \sqrt{y} < m_a$ ($\rho\rho, \rho\omega, \omega\omega$ above $\sim 1.55\,\mathrm{GeV}$; $K^*\bar K^*, \phi\omega$ above $\sim 1.8\,\mathrm{GeV}$; $\phi\phi$ above $2.04\,\mathrm{GeV}$) open inside the two-photon loop, followed by narrow charmonium ($\eta_c(1S), \eta_c(2S), J/\psi, \psi(2S)$) near $3.0\text{--}3.7\,\mathrm{GeV}$.

4. **Onset of perturbative gluonic transitions:**
   For $m_a \gtrsim 2\text{--}3\,\mathrm{GeV}$, a gluophilic ALP couples to $\gamma^*\gamma^*$ perturbatively via two-loop $a \to g^* g^* \to q\bar q \to \gamma^*\gamma^*$ ($\mathcal{O}(\alpha_s^2/\pi^2)$) and via RG-induced quark couplings $c_q^A(m_a)$ followed by one-loop quark triangles (`Bauer:2020jbp`), neither of which is captured by light-meson mixing.

# 2. Assessment of literature continuation strategies for $F_{a\gamma^*\gamma^*}(s_1, s_2)$ and $a \to \ell^+\ell^-$

## Strategy A: Phenomenological $m_a$-dependent damping (`Aloni:2018vki`)

`Aloni:2018vki` uses hidden-local-symmetry vector-meson dominance (`Fujiwara:1984mp`) with pseudoscalar--ALP mixing and multiplies hadronic amplitudes by a real smooth suppression function $\mathcal{F}(m_a)$ ($\mathcal{F}=1$ at low mass, turning off hadronic mixing across $\sim 1.4\text{--}2\,\mathrm{GeV}$ to transition to pQCD) [@Aloni:2018vki].

- **Advantages:** Because $\mathcal{F}(m_a)$ depends only on the fixed external mass $m_a$, multiplying our `Alda:2026nrd` no-mixing TFF by $\mathcal{F}(m_a)$ preserves full analyticity in $(s_1, s_2)$, ultraviolet convergence ($F^{\mathrm{contact}} = 0$ for $c_\gamma(\mu_{\mathrm{had}}) = 0$), and compatibility with `Messerli:2025rnv`'s Passarino--Veltman dispersive integral kernel $K_\ell^{\mathrm{disp}}(x, y)$.
- **Limitations:** `Aloni:2018vki`'s mixing-only VMD omits direct chiral-rotation-induced $aVV$ and $aV\gamma$ vertices (`Ovchynnikov:2025gpx`; `Bai:2025fvl`), though applying $\mathcal{F}(m_a)$ on top of our no-mixing basis restores basis invariance. Moreover, $\mathcal{F}(m_a)$ is tuned to inclusive hadronic widths rather than exclusive $a\to\gamma^*\gamma^*$, misses $V'$ cuts and strong phases in $m_a$, still requires replacing Eq. (4.7) above $1.1\,\mathrm{GeV}$, and carries $\mathcal{O}(50\%\text{--}100\%)$ model ambiguity across $1.2\text{--}2.5\,\mathrm{GeV}$.

## Strategy B: Data-driven $e^+e^-\to\text{hadrons}$ vertex form factors (`Balkin:2025enj`)

`Balkin:2025enj` uses an HLS-like vector Lagrangian with measured masses and widths and multiplies each vertex above the chiral regime by a real, positive phenomenological form factor fitted to $e^+e^- \to \rho\pi, \omega\pi, K^*K, \phi\eta$, assumed to depend only on the Lorentz class of the external hadrons and the hardest kinematic scale $\max(m_a^2, |s_1|, |s_2|)$, neglecting flavor dependence, softer invariants, and strong phases [@Balkin:2025enj].

- **Critical loop obstruction:** A real, positive piecewise function of $\max(m_a^2, |s_1|, |s_2|)$ is **non-analytic in complex $(s_1, s_2)$**. It possesses no double-spectral representation, cannot be inserted into `Messerli:2025rnv`'s Passarino--Veltman $K_\ell^{\mathrm{disp}}(x, y)$ integral or a valid Wick rotation across timelike singularities, and destroys the complex phases mandated by unitarity across the $\rho, \omega, \phi, V'$ cuts.
- **Analytic dispersive adaptation:** Keep the $e^+e^-$ cross-section inputs of `Balkin:2025enj`, but parameterize the $(s_1, s_2)$ virtuality dependence as an **analytic sum of dispersively dressed vector poles $V + V' + V''$** ($\rho, \rho(1450), \rho(1700)$; $\omega, \omega(1420), \omega(1650)$; $\phi, \phi(1680)$) using normalized Breit--Wigner spectral integrals $W_k^{\mathrm{disp}}(s)$. This restores full analyticity in $(s_1, s_2)$ and plugs directly into $K_\ell^{\mathrm{disp}}(x, y)$, although $e^+e^-$ data still do not determine the off-shell $m_a^2$ dependence of $aVV'$ vertices.

## Strategy C: Enlarged chiral-invariant resonance models (`Ovchynnikov:2025gpx`; `Bai:2025fvl`)

`Ovchynnikov:2025gpx` enforces exact chiral-rotation invariance across vector (`Fujiwara:1984mp`), scalar, and tensor resonances, yet finds that the sum of exclusive hadronic widths still fails to approach perturbative $\Gamma(a\to gg)$ above $\sim 1\,\mathrm{GeV}$ [@Ovchynnikov:2025gpx]. `Bai:2025fvl` embeds ALP derivatives in background fields inside the gauged WZW functional plus Bardeen counterterm (with $U(1)_A$ and axial vectors), establishing exact rotation-parameter cancellation while leaving homogeneous generalized-HLS counterterms unfixed [@Bai:2025fvl].

- **Exclusive $a\to\gamma^*\gamma^*$ distinction:** $C$-parity ($C(\gamma) = -1$) forbids tree-level scalar ($f_0, a_0$) and tensor ($f_2, a_2$) exchanges in the photon virtuality channels $(s_1, s_2)$ of $F_{a\gamma^*\gamma^*}$ (they enter only via subleading left-hand cuts in $a\gamma^* \to \pi^+\pi^-$). Adding light radial $0^{-+}$ resonances ($\pi(1300), \eta(1295), \eta(1405/1475)$) reintroduces the broad-width analyticity issues already audited in [alp-excited-pseudoscalar-sensitivity.md](alp-excited-pseudoscalar-sensitivity.md), whereas near $m_a \approx 3\,\mathrm{GeV}$, **narrow charmonium** ($\eta_c(1S), \eta_c(2S)$ mixing together with $J/\psi, \psi(2S)$ vector dominance) is well isolated and physically required.

## Strategy D: Perturbative QCD and EFT matching for $m_a \gtrsim 2.5\text{--}3.0\,\mathrm{GeV}$ (`Bauer:2020jbp`)

- **One-loop massive quark triangles:** For direct or RG-induced quark axial couplings $c_q^A(m_a)$, each flavor $q \in \{u,d,s,c,b\}$ yields an exact one-loop quark triangle $F_{a\gamma^*\gamma^*}^{(q)}(s_1, s_2; m_a^2, m_q^2)$ that is analytic in $(s_1, s_2)$, falls as $1/Q^2$ at large Euclidean virtualities (giving a UV-finite two-photon loop when $c_\gamma(m_a) = 0$), and reproduces the physical $q\bar q$ cut above $2 m_q$. Heavy quarks ($c, b$) are perturbative at all $(s_1, s_2)$; light quarks ($u, d, s$) require matching soft $|s_i| \lesssim s_m$ onto dispersive vector poles or assigning an infrared threshold uncertainty.
- **Two-loop gluophilic amplitude and three-loop dilepton matching:** Even if $c_q^A(m_a) = c_\gamma(m_a) = 0$, the non-local two-loop transition $a \to g^* g^* \to q\bar q \to \gamma^*\gamma^*$ scales as $\mathcal{O}(\frac{\alpha_s^2(m_a)}{\pi^2}\frac{c_G}{4\pi^2 f_a})$. Closing the lepton loop becomes a three-loop QED$\times$QCD problem whose leading logarithms are governed by EFT renormalization-group evolution $c_G(\Lambda) \to c_q^A(m_a) \to c_\gamma(m_a) \to c_\ell(m_a)$ (`Bauer:2020jbp`), where a local $c_\gamma(m_a)$ introduces the standard $\ln(\mu^2/m_a^2)$ QED counterterm $c_\ell(\mu)$ distinct from the finite non-local TFF loop.

# 3. Recommended three-regime architecture and open uncertainties

| Mass regime | $(s_1, s_2)$ low/intermediate virtuality | $(s_1, s_2)$ high virtuality | External $m_a$ treatment | Expected control |
|---|---|---|---|---|
| $m_a\le1\,\mathrm{GeV}$ | Hypothesis 2 with $P(1300)$, dispersive $\rho$ and dressed $\omega,\phi$ only for $m_a\ge0.75\,\mathrm{GeV}$ | `Messerli:2025rnv` Eq. (4.7) | LO $U(3)$ mixing | [Partial variations](alp-gluophilic-lepton-pair-loop.md) at the two upper points include $16$–$20\%$ ($\eta$) or $62$–$79\%$ ($\eta'$) |
| $1.0 < m_a \lesssim 2.5\,\mathrm{GeV}$ | Analytic dispersive $V + V'$ ($\rho,\omega,\phi + \rho',\omega',\phi'$) fitted to $e^+e^-$ data | Subtracted perturbative quark-loop dispersion ($s_{\mathrm{thr}} \ge s_m$, removing $s_m > \frac{5}{4}m_a^2$) | Regulate the $\frac{m_a^2}{M_V^4}$ RChT growth (preventing the $1.78\,\mathrm{GeV}$ sign flip) and interpolate smoothly from damped light-meson mixing to pQCD | Unquantified |
| $m_a \gtrsim 2.5\text{--}3.0\,\mathrm{GeV}$ | Exact $c, b$ triangles; dispersive $V$ for light quarks at $|s_i| \lesssim s_m$ | Perturbative quark triangles + two-loop $a \to g^*g^* \to \gamma^*\gamma^*$ (`Bauer:2020jbp`) | Perturbative EFT RG ($c_G \to c_q^A, c_\gamma, c_\ell$) + narrow $\eta_c(1S,2S)$ / $J/\psi$ poles near $3\text{--}3.7\,\mathrm{GeV}$ | Unquantified |

## Conjectured / open work required before numerical implementation above $1.0\,\mathrm{GeV}$

- **Transition band ($1.2\text{--}2.5\,\mathrm{GeV}$):** Neither ChPT/RChT nor pQCD is systematically controlled for exclusive $a\to\gamma^*\gamma^*$ here; relative strong phases between light-hadron mixing, excited vector poles $V'$, and the perturbative continuum are unknown and must be assigned an explicit duality uncertainty.
- **High-$m_a$ asymptotic handoff:** Replacing `Messerli:2025rnv` Eq. (4.7) by a subtracted perturbative quark-loop double-spectral integral must be checked for continuity across $m_a \in [0.8, 1.0]\,\mathrm{GeV}$ before crossing $m_a = \sqrt{4 s_m / 5} \approx 1.10\,\mathrm{GeV}$.
- **Missing perturbative and charmonium inputs:** The full $(s_1, s_2)$-dependent two-loop gluophilic form factor $a\to g^*g^*\to q\bar q\to \gamma^*(s_1)\gamma^*(s_2)$ and INSPIRE-indexed $\eta_c$ mixing / $\eta_c\to\gamma^*\gamma^*$ inputs are not yet extracted in this repository.
