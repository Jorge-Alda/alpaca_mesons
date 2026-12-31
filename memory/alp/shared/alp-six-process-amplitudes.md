---
title: Complete tree-level amplitudes for six ALP photon, dilepton, and pseudoscalar processes
status: derived
created: 2026-12-21
updated: 2026-12-21
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Kampf:2011ty, Ruiz-Femenia:2003jdx, Roig:2013baa, Ecker:1988te, Ecker:1989yg, Wess:1971yu, Messerli:2025rnv]
provenance: analytical-derivation
---

# Scope, conventions, units, and assumptions

This record assembles and verifies the complete tree-level amplitudes—combining leading-order chiral perturbation theory (LO-ChPT), Wess--Zumino--Witten (WZW) terms, odd-intrinsic-parity resonance chiral theory (RChT) under both Hypothesis 2 and Hypothesis 3, and even-parity $G_V$ vector exchange where non-vanishing—in pure matrix-trace notation ($\langle \cdots \rangle \equiv \operatorname{tr}(\cdots)$) for the six processes:
1. $a \to \gamma\gamma$,
2. $a \to 3\pi$ ($a \to \pi^0\pi^0\pi^0$ and $a \to \pi^0\pi^+\pi^-$),
3. $a \to \eta\pi\pi$ ($a \to \eta\pi^0\pi^0$ and $a \to \eta\pi^+\pi^-$),
4. $a \to \gamma\pi\pi$ ($a \to \gamma\pi^+\pi^-$ and $a \to \gamma\pi^0\pi^0$),
5. $a \to \gamma\ell^+\ell^-$,
6. $\eta \to \pi\pi a$ ($\eta \to \pi^0\pi^0 a$ and $\eta \to \pi^+\pi^- a$).

## Conventions and units

- Natural units ($\hbar = c = 1$), masses and decay constants in $\mathrm{GeV}$, metric $g_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$, canonical Levi-Civita tensor $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$) (`Bauer:2020jbp`; [levi-civita-convention.md](../../rcht/odd-parity/levi-civita-convention.md)), scattering matrix $S = 1 + iT$, and QED interaction $\mathcal{L}_{\mathrm{QED}} = -e Q_f A_\mu \bar f \gamma^\mu f$ (with $Q_\ell = -1$ for $\ell^-$, and quark vector source $v_\mu = -e Q A_\mu$ with $Q = \operatorname{diag}(2/3, -1/3, -1/3)$, obeying $\langle Q^2 \rangle = \frac{2}{3}$).
- Flavour trace notation: $\langle \cdots \rangle \equiv \operatorname{tr}(\cdots)$ over the three light quark flavours $(u, d, s)$.
- Pseudoscalar nonet in `Alda:2026nrd`'s normalization ([appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md)):
  $$
  \Phi = \sum_k \lambda_k P_k, \qquad
  \langle \lambda_k \lambda_l \rangle = 2\delta_{kl}, \qquad
  u = \exp\!\left(\frac{i\Phi}{2 f_\pi}\right), \qquad
  f_\pi \approx 0.093\,\mathrm{GeV}.
  $$
  Outgoing charged-pion generators are $\lambda_{\pi^+}^\dagger = \lambda_{\pi^-} = \sqrt{2}\,E_{21}$ and $\lambda_{\pi^-}^\dagger = \lambda_{\pi^+} = \sqrt{2}\,E_{12}$ (with $E_{ij}$ the $3\times 3$ matrix unit). Neutral generators $\lambda_{\pi^0}$ and $\lambda_\eta$ are diagonal Hermitian $3\times 3$ matrices; in the exact isospin limit,
  $$
  \lambda_{\pi^0} = \operatorname{diag}(1, -1, 0), \qquad
  \lambda_\eta = \cos\theta_\eta\,\lambda_{\eta_8} - \sin\theta_\eta\,\lambda_{\eta_0}, \qquad
  \lambda_{\eta_8} = \frac{1}{\sqrt{3}}\operatorname{diag}(1, 1, -2), \qquad
  \lambda_{\eta_0} = \sqrt{\frac{2}{3}}\,\mathbf{1}.
  $$
- `Alda:2026nrd` no-mixing ALP basis (for diagonal flavour-conserving couplings, away from narrow ALP--meson degeneracy poles):
  $$
  \widehat c_q^A = -\mathbb{M}_a^{-1}(C), \qquad
  \widehat c_q^P = -c_q^{AP} + \widehat c_q^A, \qquad
  \widehat c_q^V = c_q^{VS} = 0, \qquad
  \widehat c_q^S = 0,
  $$
  $$
  \chi_0 = 2 B_0 m_q, \qquad
  \widehat c_\gamma(m_a) = c_\gamma(\mu_{\mathrm{had}}) - 2 N_C \langle Q^2 \widehat c_q^A\rangle,
  $$
  where $C = -\frac{1}{2}\{\chi_0, c_q^{AP}\} - \frac{m_0^2}{3} c_G \mathbf{1}$ and $\mathbb{M}_a(X) = \frac{1}{2}\{\chi_0, X\} + \frac{m_0^2}{3}\langle X \rangle \mathbf{1} - m_a^2 X$.
- Complete orthonormal Hermitian vector nonet $\{T_R\}_{R=1}^9$ with $\langle T_R T_{R'}\rangle = \delta_{RR'}$ (`Ecker:1988te`; `Ecker:1989yg`), obeying $U(3)$ completeness $\sum_{T_R}\langle T_R A\rangle\langle T_R B\rangle = \langle A B\rangle$. Its neutral diagonal subset $\{T_\rho, T_\omega, T_\phi\}$ is
  $$
  T_\rho = \frac{1}{\sqrt{2}}\operatorname{diag}(1, -1, 0), \qquad
  T_\omega = \cos\theta_V\,T_{\omega_I} - \sin\theta_V\,T_{\phi_I}, \qquad
  T_\phi = \sin\theta_V\,T_{\omega_I} + \cos\theta_V\,T_{\phi_I},
  $$
  with $T_{\omega_I} = \frac{1}{\sqrt{2}}\operatorname{diag}(1, 1, 0)$ and $T_{\phi_I} = \operatorname{diag}(0, 0, 1)$, while the charged-$\rho$ generators are $T_{\rho^+} = E_{12}$ and $T_{\rho^-} = E_{21}$ (conjugate $T_{\bar V} = T_V^\dagger$). Universal vector--photon residues, tree propagators, and the real-photon conversion matrix are
  $$
  R_i = F_V \langle T_i Q\rangle, \qquad
  W_i(s) = \frac{R_i}{M_i^2 - s}, \qquad
  \mathcal{W}_\gamma(0) = \sum_{i\in\{\rho,\omega,\phi\}} \frac{R_i}{M_i^2}\, T_i,
  $$
  reducing to $\mathcal{W}_\gamma(0) = \frac{F_V}{M_V^2} Q$ in the degenerate vector-mass limit $M_\rho = M_\omega = M_\phi = M_V$ (for arbitrary $\theta_V$).
- Odd-parity RChT hypotheses:
  - **Hypothesis 2 (`Kampf:2011ty` + $U(3)$ EOM + $P(1300)$):** retains single-vector $VJP$, two-vector $VVP$, and tree-level excited-pseudoscalar $P(1300)$ exchange under `Kampf:2011ty` Eqs. (35), (54), (74) converted to canonical $\epsilon^{0123} = +1$ ($\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$), with the $U(3)$ chiral-EOM substitution $\chi_- \to -2 i \nabla^\mu u_\mu$ inside $\mathcal{O}_{14}^V, \mathcal{O}_2^{VV}$ ($c_3 = d_2 = 0$), optional OZI double-trace couplings ($\kappa_{13}^V, \kappa_1^{VV}, d_{m0}$), and charged $\mathcal{O}_{15}^V$ ($c_4 = M_V\kappa_{15}^V$).
  - **Hypothesis 3 (pure vector-only double-VMD):** the $M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, $\kappa_{13}^V = \kappa_1^{VV} = d_{m0} = 0$ limit of Hypothesis 2 (retaining $c_4$ in charged radiative channels), anchored to `Ruiz-Femenia:2003jdx` and `Roig:2013baa`.

## Assumptions and exclusions

- Tree level and linear order $\mathcal{O}(1/f_a)$ throughout; ALP--meson degeneracy regions ($m_a \approx m_{\pi^0}, m_\eta, m_{\eta'}$) require the finite-mixing formalism of [finite-alp-meson-mixing.md](finite-alp-meson-mixing.md) rather than perturbative $\mathbb{M}_a^{-1}$.
- Flavour-conserving diagonal ALP quark couplings $\widehat c_q^A$, $\widehat c_q^P$ (commuting with $Q$, $\chi_0$, $\lambda_{\pi^0}$, and $\lambda_\eta$), with $\widehat c_q^V = c_q^{VS} = 0$ and $\widehat c_q^S = 0$. General non-commuting matrix formulas are displayed first whenever they are compact, followed by their diagonal and isospin-limit specializations.
- Loops, two-meson final-state rescattering, and unfixed $\mathcal{O}(p^6)$ local $VPPP$ operators are excluded from the baseline tree expressions (the optional local $VPPP$ term in $a \to \gamma\pi^+\pi^-$ is noted explicitly). Near internal vector poles, stable propagators $1/(M_i^2 - s)$ must be replaced by a declared finite-width or dispersive prescription (`Messerli:2025rnv`).

# Inputs and provenance

- `Alda:2026nrd` CCWZ expansion and no-mixing basis: [appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md).
- Photon invariant and phase matching: [alp-photon-invariant-from-mixing.md](../photon/alp-photon-invariant-from-mixing.md), [alp-photon-odd-action-phase-matching.md](../photon/alp-photon-odd-action-phase-matching.md) [@Alda:2026nrd; @Bauer:2020jbp].
- Doubly virtual ALP transition form factor and `Kampf:2011ty` mapping: [alp-doubly-virtual-tff-physics-summary.md](../lepton-pair/alp-doubly-virtual-tff-physics-summary.md), [alp-kampf-tff-mapping.md](../lepton-pair/alp-kampf-tff-mapping.md), [alp-lepton-pair-normalization.md](../lepton-pair/alp-lepton-pair-normalization.md) [@Kampf:2011ty; @Roig:2013baa; @Ruiz-Femenia:2003jdx; @Messerli:2025rnv].
- Three-pseudoscalar LO-ChPT, even-parity $G_V$ vector exchange, and odd-parity tree zero: [alp-phi3-lo-chipt-derivation.md](../three-pseudoscalar/alp-phi3-lo-chipt-derivation.md), [alp-three-meson-generic-generators.md](../three-pseudoscalar/alp-three-meson-generic-generators.md), [alp-three-meson-amplitudes-widths.md](../three-pseudoscalar/alp-three-meson-amplitudes-widths.md), [a3p-vector-exchange-amplitude.md](../three-pseudoscalar/a3p-vector-exchange-amplitude.md), [odd-parity-three-pseudoscalar-audit.md](../three-pseudoscalar/odd-parity-three-pseudoscalar-audit.md) [@Alda:2026nrd; @Ecker:1988te; @Ecker:1989yg].
- Radiative two-pseudoscalar WZW, odd-parity RChT, and local $VPPP$ terms: [alp-photon-pp-hypotheses-2-3.md](../photon-two-pseudoscalar/alp-photon-pp-hypotheses-2-3.md), [wzw-alp-photon-pp-amplitude.md](../photon-two-pseudoscalar/wzw-alp-photon-pp-amplitude.md), [alp-isovector-pion-production-amplitude.md](../lepton-pair/alp-isovector-pion-production-amplitude.md) [@Wess:1971yu; @Kampf:2011ty; @Ruiz-Femenia:2003jdx; @Roig:2013baa].

# Method and executable derivation

Every matrix-trace expression below is derived symbolically and verified against both explicit flavour-component expansions and the upstream reference scripts in [`scripts/derive_alp_six_process_amplitudes.py`](../../../scripts/derive_alp_six_process_amplitudes.py):

```text
.venv/bin/python scripts/derive_alp_six_process_amplitudes.py
.venv/bin/python scripts/derive_alp_six_process_amplitudes.py --test -v
```

| Process | LO-ChPT | WZW / anomaly | Odd-parity RChT | Even-parity $G_V$ | Direct $c_\ell$ QED |
|---|---|---|---|---|---|
| 1. $a \to \gamma\gamma$ | $0$ | Nonzero | Nonzero ($m_a^2$, $P(1300)$) | $0$ | $0$ (tree) |
| 2a. $a \to \pi^0\pi^0\pi^0$ | Nonzero (mass only) | $0$ | $0$ | $0$ | $0$ |
| 2b. $a \to \pi^0\pi^+\pi^-$ | Nonzero (kin + mass) | $0$ | $0$ | Nonzero ($\rho^\pm$) | $0$ |
| 3a. $a \to \eta\pi^0\pi^0$ | Nonzero (mass only) | $0$ | $0$ | $0$ | $0$ |
| 3b. $a \to \eta\pi^+\pi^-$ | Nonzero (mass; kin $=0$ in isospin limit) | $0$ | $0$ | $0$ in isospin limit | $0$ |
| 4a. $a \to \gamma\pi^0\pi^0$ | $0$ | $0$ | $0$ | $0$ | $0$ |
| 4b. $a \to \gamma\pi^+\pi^-$ | $0$ | Nonzero | Nonzero ($\rho^0, \rho^\pm$) | $0$ | $0$ |
| 5. $a \to \gamma\ell^+\ell^-$ | $0$ | Nonzero (Dalitz) | Nonzero (Dalitz TFF) | $0$ | Nonzero if $c_\ell \neq 0$ |
| 6a. $\eta \to \pi^0\pi^0 a$ | Nonzero (mass only) | $0$ | $0$ | $0$ | $0$ |
| 6b. $\eta \to \pi^+\pi^- a$ | Nonzero (mass; kin $=0$ in isospin limit) | $0$ | $0$ | $0$ in isospin limit | $0$ |

---

# 1. $a(p_a) \to \gamma(q_1, \varepsilon_1)\gamma(q_2, \varepsilon_2)$

## Sign convention and WZW/contact piece

Explicit Wick contraction of $\mathcal{L}_{\gamma\gamma} = \frac{\alpha_{\mathrm{em}}}{4\pi f_a}\widehat c_\gamma a F_{\mu\nu}\widetilde F^{\mu\nu}$ ($\widetilde F^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\rho\sigma}F_{\rho\sigma}$, $\epsilon^{0123} = +1$) gives the ratio $+4$ relative to $\epsilon_{\mu\nu\rho\sigma}\varepsilon_1^{*\mu}\varepsilon_2^{*\nu} q_1^\rho q_2^\sigma$ for **both** outgoing photons ($p_a = q_1 + q_2$, $\partial_\mu \to +i q_\mu$) and all-incoming photons ($p_a + q_1 + q_2 = 0$, $\partial_\mu \to -i q_\mu$), because reversing $(q_1, q_2) \to (-q_1, -q_2)$ multiplies $q_1^\rho q_2^\sigma$ by $(-1)^2 = +1$. Thus in both conventions:
$$
\boxed{
\mathcal{M}\!\left(a(p_a) \to \gamma(q_1,\varepsilon_1)\gamma(q_2,\varepsilon_2)\right)
= e^2 \epsilon_{\mu\nu\rho\sigma}\,\varepsilon_1^{*\mu}\,\varepsilon_2^{*\nu}\, q_1^\rho q_2^\sigma\, F_{a\gamma\gamma}(0, 0),
}
$$
matching $i\mathcal{M} = -i e^2 (\epsilon_{\mu\nu\rho\sigma} q_1^\mu \varepsilon_1^{*\nu} q_2^\rho \varepsilon_2^{*\sigma}) F_{a\gamma\gamma}(0,0)$ ([alp-photon-invariant-from-mixing.md](../photon/alp-photon-invariant-from-mixing.md)). The WZW/contact contribution is
$$
\boxed{
F_{a\gamma\gamma}^{\mathrm{WZW}}(0, 0)
= \frac{\widehat c_\gamma(m_a)}{4\pi^2 f_a}
= \frac{c_\gamma(\mu_{\mathrm{had}}) - 2 N_C \langle Q^2 \widehat c_q^A\rangle}{4\pi^2 f_a}.
}
$$

## Odd-parity RChT contributions (Hypotheses 2 and 3)

Evaluating $F_{a\gamma^*\gamma^*}(0, 0) = C_{\mathrm{UV}} + 2\sum_i A_i^{\mathrm{single}} \frac{R_i}{M_i^2} + \sum_{i,j} B_{ij}^{\mathrm{double}} \frac{R_i R_j}{M_i^2 M_j^2}$ (cross-checked directly against [`scripts/derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py) for arbitrary $\theta_V$ and split $M_\rho, M_\omega, M_\phi$), all $N_C M_V^2 / M_i^2$ and $\delta_{\mathrm{BL}} \langle \mathcal{W}_\gamma(0) Q \widehat c_q^A\rangle$ terms cancel identically between the single-vector and double-vector pieces even for split vector masses and arbitrary $\theta_V$:

- **Hypothesis 2, split vector masses $(M_\rho, M_\omega, M_\phi)$ and arbitrary $\theta_V$:**
  $$
  \begin{aligned}
  F_{a\gamma\gamma}^{(2,\mathrm{split})}(0, 0)
  &= \frac{\widehat c_\gamma(m_a)}{4\pi^2 f_a}
  + \frac{2 f_\pi^2 m_a^2}{f_a F_V^2}\big\langle \mathcal{W}_\gamma(0)^2 \widehat c_q^A\big\rangle \\
  &\quad + \frac{2 f_\pi^2 (1 + \delta_{\mathrm{BL}})}{f_a F_V (M_P^2 - m_a^2)}\big\langle \mathcal{W}_\gamma(0) Q \{\widehat c_q^P, \chi_0\}\big\rangle
  - \frac{2 f_\pi^2 M_V^2 (1 + \delta_A)}{f_a F_V^2 (M_P^2 - m_a^2)}\big\langle \mathcal{W}_\gamma(0)^2 \{\widehat c_q^P, \chi_0\}\big\rangle \\
  &\quad + \frac{\big\langle\{\widehat c_q^P, \chi_0\}\big\rangle}{f_a}\Bigg\{
    32\sqrt{2}\,\kappa_{13}^V \big\langle\mathcal{W}_\gamma(0) Q\big\rangle
    - 32\,\kappa_1^{VV} \big\langle\mathcal{W}_\gamma(0)^2\big\rangle \\
  &\qquad\qquad\qquad\qquad
    + \frac{d_{m0}}{d_m}\frac{2 f_\pi^2}{3 F_V (M_P^2 - m_a^2)}\left[
      (1 + \delta_{\mathrm{BL}})\big\langle\mathcal{W}_\gamma(0) Q\big\rangle
      - \frac{M_V^2}{F_V}(1 + \delta_A)\big\langle\mathcal{W}_\gamma(0)^2\big\rangle
    \right]
  \Bigg\}.
  \end{aligned}
  $$
- **Hypothesis 2, degenerate vector masses $M_\rho = M_\omega = M_\phi = M_V$ ($\mathcal{W}_\gamma(0) = \frac{F_V}{M_V^2} Q$, $\langle Q^2 \rangle = \frac{2}{3}$):**
  $$
  \boxed{\begin{aligned}
  F_{a\gamma\gamma}^{(2,\mathrm{deg})}(0, 0)
  &= \frac{\widehat c_\gamma(m_a)}{4\pi^2 f_a}
  + \frac{2 f_\pi^2 m_a^2}{f_a M_V^4}\big\langle Q^2 \widehat c_q^A\big\rangle
  - \frac{2 f_\pi^2 (\delta_A - \delta_{\mathrm{BL}})}{f_a M_V^2 (M_P^2 - m_a^2)}\big\langle Q^2 \{\widehat c_q^P, \chi_0\}\big\rangle \\
  &\quad + \frac{\langle Q^2 \rangle\big\langle\{\widehat c_q^P, \chi_0\}\big\rangle}{f_a}\left[
    \frac{32\sqrt{2}\, F_V}{M_V^2}\kappa_{13}^V
    - \frac{32 F_V^2}{M_V^4}\kappa_1^{VV}
    - \frac{d_{m0}}{d_m}\frac{2 f_\pi^2 (\delta_A - \delta_{\mathrm{BL}})}{3 M_V^2 (M_P^2 - m_a^2)}
  \right].
  \end{aligned}}
  $$
  When $\delta_A = \delta_{\mathrm{BL}}$ and $\kappa_{13}^V = \kappa_1^{VV} = d_{m0} = 0$, every excited-$P(1300)$ shift cancels identically at $(0, 0)$ for all $m_a$, and as $m_a \to 0$ the exact chiral anomaly theorem $F_{a\gamma\gamma}(0,0)|_{m_a=0} = \widehat c_\gamma(0)/(4\pi^2 f_a)$ is recovered.
- **Hypothesis 3 ($M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, OZI $= 0$):**
  $$
  \boxed{
  F_{a\gamma\gamma}^{(3,\mathrm{split})}(0, 0)
  = \frac{\widehat c_\gamma(m_a)}{4\pi^2 f_a}
  + \frac{2 f_\pi^2 m_a^2}{f_a F_V^2}\big\langle\mathcal{W}_\gamma(0)^2 \widehat c_q^A\big\rangle,
  \qquad
  F_{a\gamma\gamma}^{(3,\mathrm{deg})}(0, 0)
  = \frac{\widehat c_\gamma(m_a)}{4\pi^2 f_a}
  + \frac{2 f_\pi^2 m_a^2}{f_a M_V^4}\big\langle Q^2 \widehat c_q^A\big\rangle.
  }
  $$
  Even for arbitrary split $(M_\rho, M_\omega, M_\phi)$ and $\theta_V$, the Hypothesis 3 resonance shift vanishes as $\mathcal{O}(m_a^2)$ when $m_a \to 0$.
- **Diphoton decay width:** Summing over transverse photon polarizations gives $\sum_{\mathrm{pol}} |\epsilon_{\mu\nu\rho\sigma}\varepsilon_1^{*\mu}\varepsilon_2^{*\nu} q_1^\rho q_2^\sigma|^2 = \frac{m_a^4}{2}$, yielding (with identical-photon factor $1/2!$)
  $$
  \Gamma(a \to \gamma\gamma) = \frac{\pi \alpha_{\mathrm{em}}^2 m_a^3}{4}\left|F_{a\gamma\gamma}(0, 0)\right|^2.
  $$

---

# 2. $a(p_a) \to 3\pi$ ($a \to \pi^0\pi^0\pi^0$ and $a \to \pi^0\pi^+\pi^-$)

The leading-order one-ALP three-pseudoscalar Lagrangian in `Alda:2026nrd`'s no-mixing basis ([alp-phi3-lo-chipt-derivation.md](../three-pseudoscalar/alp-phi3-lo-chipt-derivation.md)) is
$$
\mathcal{L}_{\mathrm{LO}}\big|_{a\Phi^3}
= \frac{\partial_\mu a}{6 f_a f_\pi}\big\langle \widehat c_q^A[\Phi,[\Phi,\partial^\mu\Phi]]\big\rangle
- \frac{a}{12 f_a f_\pi}\big\langle \Phi^3 \{\widehat c_q^P, \chi_0\}\big\rangle.
$$
At tree level, both WZW and single-insertion odd-parity RChT vanish identically for any four-scalar amplitude because momentum conservation $p_a = p_1 + p_2 + p_3$ enforces $\epsilon_{\mu\nu\rho\sigma} p_a^\mu p_1^\nu p_2^\rho p_3^\sigma = 0$ ([odd-parity-three-pseudoscalar-audit.md](../three-pseudoscalar/odd-parity-three-pseudoscalar-audit.md)).

## $a(p_a) \to \pi^0(p_1)\pi^0(p_2)\pi^0(p_3)$

- **LO-ChPT** (kinetic commutator vanishes identically because $[\lambda_{\pi^0}, \lambda_{\pi^0}] = 0$; functional differentiation of three identical $\pi^0$ fields contributes $3! = 6$):
  $$
  \boxed{
  \mathcal{M}_{\mathrm{LO}}(a \to 3\pi^0)
  = -\frac{1}{2 f_a f_\pi}\big\langle \lambda_{\pi^0}^3 \{\widehat c_q^P, \chi_0\}\big\rangle,
  }
  $$
  holding identically for both general diagonal $\lambda_{\pi^0}$ and the exact isospin limit $\lambda_{\pi^0} = \operatorname{diag}(1, -1, 0)$.
- **Even-parity $G_V$ vector exchange:** vanishes identically because every $V\pi^0\pi^0$ commutator is $[\lambda_{\pi^0}, \lambda_{\pi^0}] = 0$.

## $a(p_a) \to \pi^0(p_0)\pi^+(p_+)\pi^-(p_-)$

Use $s = (p_+ + p_-)^2$, $t = (p_0 + p_-)^2$, $u = (p_0 + p_+)^2$, with $s + t + u = m_a^2 + m_{\pi^0}^2 + 2 m_{\pi^\pm}^2$, so $p_a\cdot p_0 = \frac{m_a^2 + m_{\pi^0}^2 - s}{2}$, $p_a\cdot p_+ = \frac{m_a^2 + m_{\pi^\pm}^2 - t}{2}$, and $p_a\cdot p_- = \frac{m_a^2 + m_{\pi^\pm}^2 - u}{2}$.

- **General non-commuting matrix-trace LO-ChPT formula** (valid for arbitrary $3\times 3$ matrices $\lambda_{\pi^0}, \widehat c_q^A, \widehat c_q^P, \chi_0$, with $(X_1, X_2, X_3) = (\lambda_{\pi^0}, \lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger)$):
  $$
  \begin{aligned}
  \mathcal{M}_{\mathrm{LO}}(a \to \pi^0\pi^+\pi^-)
  &= \frac{1}{6 f_a f_\pi}\Big[
    (p_a\cdot p_0)\big\langle \widehat c_q^A\big([\lambda_{\pi^+}^\dagger,[\lambda_{\pi^-}^\dagger,\lambda_{\pi^0}]] + [\lambda_{\pi^-}^\dagger,[\lambda_{\pi^+}^\dagger,\lambda_{\pi^0}]]\big)\big\rangle \\
  &\qquad\qquad
    + (p_a\cdot p_+)\big\langle \widehat c_q^A\big([\lambda_{\pi^0},[\lambda_{\pi^-}^\dagger,\lambda_{\pi^+}^\dagger]] + [\lambda_{\pi^-}^\dagger,[\lambda_{\pi^0},\lambda_{\pi^+}^\dagger]]\big)\big\rangle \\
  &\qquad\qquad
    + (p_a\cdot p_-)\big\langle \widehat c_q^A\big([\lambda_{\pi^0},[\lambda_{\pi^+}^\dagger,\lambda_{\pi^-}^\dagger]] + [\lambda_{\pi^+}^\dagger,[\lambda_{\pi^0},\lambda_{\pi^-}^\dagger]]\big)\big\rangle
  \Big] \\
  &\quad - \frac{1}{12 f_a f_\pi}\sum_{\sigma \in S_3} \big\langle X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)} \{\widehat c_q^P, \chi_0\}\big\rangle.
  \end{aligned}
  $$
  The three double-commutator traces satisfy the exact Jacobi sum
  $$
  \big\langle \widehat c_q^A\big([\lambda_{\pi^+}^\dagger,[\lambda_{\pi^-}^\dagger,\lambda_{\pi^0}]] + [\lambda_{\pi^-}^\dagger,[\lambda_{\pi^+}^\dagger,\lambda_{\pi^0}]]\big)\big\rangle
  + \big\langle \widehat c_q^A\big([\lambda_{\pi^0},[\lambda_{\pi^-}^\dagger,\lambda_{\pi^+}^\dagger]] + [\lambda_{\pi^-}^\dagger,[\lambda_{\pi^0},\lambda_{\pi^+}^\dagger]]\big)\big\rangle
  + \big\langle \widehat c_q^A\big([\lambda_{\pi^0},[\lambda_{\pi^+}^\dagger,\lambda_{\pi^-}^\dagger]] + [\lambda_{\pi^+}^\dagger,[\lambda_{\pi^0},\lambda_{\pi^-}^\dagger]]\big)\big\rangle = 0.
  $$
- **Simplified matrix-trace LO-ChPT form for diagonal $\lambda_{\pi^0}, \widehat c_q^A, \widehat c_q^P, \chi_0$:**
  Because $[\widehat c_q^A, \lambda_{\pi^0}] = 0$, trace cyclicity $\langle A[B,[C,D]]\rangle = \langle [A,B][C,D]\rangle$ sets $\langle \widehat c_q^A[\lambda_{\pi^0}, [\lambda_{\pi^-}^\dagger, \lambda_{\pi^+}^\dagger]]\rangle = 0$ and gives
  $$
  \big\langle \widehat c_q^A\big([\lambda_{\pi^+}^\dagger,[\lambda_{\pi^-}^\dagger,\lambda_{\pi^0}]] + [\lambda_{\pi^-}^\dagger,[\lambda_{\pi^+}^\dagger,\lambda_{\pi^0}]]\big)\big\rangle
  = 2\big\langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_{\pi^0}]\big\rangle
  = 2\big\langle [\widehat c_q^A, \lambda_{\pi^-}^\dagger][\lambda_{\pi^+}^\dagger, \lambda_{\pi^0}]\big\rangle.
  $$
  Eliminating $t + u = m_a^2 + m_{\pi^0}^2 + 2 m_{\pi^\pm}^2 - s$ cancels $m_{\pi^\pm}^2$ identically in the kinetic piece, yielding
  $$
  \boxed{\begin{aligned}
  \mathcal{M}_{\mathrm{LO}}(a \to \pi^0\pi^+\pi^-)
  &= \frac{m_a^2 + 3 m_{\pi^0}^2 - 3 s}{24 f_a f_\pi}\big\langle \widehat c_q^A\big([\lambda_{\pi^+}^\dagger,[\lambda_{\pi^-}^\dagger,\lambda_{\pi^0}]] + [\lambda_{\pi^-}^\dagger,[\lambda_{\pi^+}^\dagger,\lambda_{\pi^0}]]\big)\big\rangle
  - \frac{1}{12 f_a f_\pi}\sum_{\sigma \in S_3} \big\langle X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)} \{\widehat c_q^P, \chi_0\}\big\rangle \\
  &= \frac{m_a^2 + 3 m_{\pi^0}^2 - 3 s}{12 f_a f_\pi}\big\langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_{\pi^0}]\big\rangle \\
  &\quad - \frac{1}{12 f_a f_\pi}\Big[
    2\big\langle \lambda_{\pi^0}\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\}\{\widehat c_q^P, \chi_0\}\big\rangle
    + \big\langle \big(\lambda_{\pi^+}^\dagger \lambda_{\pi^0} \lambda_{\pi^-}^\dagger + \lambda_{\pi^-}^\dagger \lambda_{\pi^0} \lambda_{\pi^+}^\dagger\big)\{\widehat c_q^P, \chi_0\}\big\rangle
  \Big].
  \end{aligned}}
  $$
  In the exact isospin limit $\lambda_{\pi^0} = \operatorname{diag}(1, -1, 0)$, the matrices obey $\lambda_{\pi^0}\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\} = 2\lambda_{\pi^0}^3$ and $\lambda_{\pi^+}^\dagger \lambda_{\pi^0}\lambda_{\pi^-}^\dagger + \lambda_{\pi^-}^\dagger \lambda_{\pi^0}\lambda_{\pi^+}^\dagger = -2\lambda_{\pi^0}^3$, reducing the mass term to $-\frac{1}{6 f_a f_\pi}\langle \lambda_{\pi^0}^3\{\widehat c_q^P, \chi_0\}\rangle = \frac{1}{3}\mathcal{M}_{\mathrm{LO}}(a \to 3\pi^0)|_{\mathrm{iso}}$:
  $$
  \mathcal{M}_{\mathrm{LO}}(a \to \pi^0\pi^+\pi^-)\Big|_{\mathrm{iso}}
  = \frac{m_a^2 + 3 m_{\pi^0}^2 - 3 s}{12 f_a f_\pi}\big\langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_{\pi^0}]\big\rangle
  - \frac{1}{6 f_a f_\pi}\big\langle \lambda_{\pi^0}^3 \{\widehat c_q^P, \chi_0\}\big\rangle.
  $$
- **Even-parity $G_V$ vector exchange (charged $\rho^\pm$ in $t$- and $u$-channels; neutral $\rho^0$ vanishes for $[\lambda_{\pi^0}, \widehat c_q^A] = 0$):**
  Cross-checking directly against [a3p-vector-exchange-amplitude.md](../three-pseudoscalar/a3p-vector-exchange-amplitude.md) with $\Delta_{\rho^\pm} = M_{\rho^\pm}^2 - i M_{\rho^\pm}\Gamma_{\rho^\pm}$, the on-shell Proca pole in explicit charged-vector trace form (for general diagonal $\lambda_{\pi^0}, \widehat c_q^A$) is
  $$
  \begin{aligned}
  \mathcal{M}_{G_V}^{\mathrm{Proca\text{-}pole}}(a \to \pi^0\pi^+\pi^-)
  &= \frac{G_V^2}{4 f_\pi^3 f_a M_{\rho^\pm}^2}\sum_{V \in \{\rho^+, \rho^-\}}\Bigg\{
    \big\langle T_{\bar V}[\lambda_{\pi^0}, \lambda_{\pi^-}^\dagger]\big\rangle \big\langle T_V[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle\,
    \frac{t\big[t(u - s) - (m_{\pi^0}^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)\big]}{\Delta_{\rho^\pm} - t} \\
  &\qquad\qquad\qquad\qquad\qquad
    + \big\langle T_{\bar V}[\lambda_{\pi^0}, \lambda_{\pi^+}^\dagger]\big\rangle \big\langle T_V[\lambda_{\pi^-}^\dagger, \widehat c_q^A]\big\rangle\,
    \frac{u\big[u(t - s) - (m_{\pi^0}^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)\big]}{\Delta_{\rho^\pm} - u}
  \Bigg\}.
  \end{aligned}
  $$
  Because $[\lambda_{\pi^0}, \lambda_{\pi^\mp}^\dagger]$ and $[\lambda_{\pi^\pm}^\dagger, \widehat c_q^A]$ lie strictly in the degenerate charged-$\rho^\pm$ subspace, $U(3)$ completeness $\sum_V \langle T_{\bar V} A\rangle \langle T_V B\rangle = \langle A B\rangle$ contracts each channel sum into a single trace, and $\langle [\lambda_{\pi^0}, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \widehat c_q^A]\rangle = \langle [\lambda_{\pi^0}, \lambda_{\pi^-}^\dagger][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\rangle = \langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_{\pi^0}]\rangle$ for diagonal $\lambda_{\pi^0}, \widehat c_q^A$. Thus the exact Proca pole, mandatory representation-matching contact, and combined antisymmetric-tensor sum (`Ecker:1989yg`) for general diagonal $\lambda_{\pi^0}$ read:
  $$
  \begin{aligned}
  \mathcal{M}_{G_V}^{\mathrm{Proca\text{-}pole}}(a \to \pi^0\pi^+\pi^-)
  &= \frac{G_V^2\big\langle [\lambda_{\pi^0}, \lambda_{\pi^-}^\dagger][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle}{4 f_\pi^3 f_a M_{\rho^\pm}^2}\Bigg[
    \frac{t\big[t(u - s) - (m_{\pi^0}^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)\big]}{\Delta_{\rho^\pm} - t} \\
  &\qquad\qquad\qquad\qquad\qquad\qquad\qquad
    + \frac{u\big[u(t - s) - (m_{\pi^0}^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)\big]}{\Delta_{\rho^\pm} - u}
  \Bigg],
  \end{aligned}
  $$
  $$
  \mathcal{M}_{G_V}^{\mathrm{match}}(a \to \pi^0\pi^+\pi^-)
  = \frac{G_V^2\big\langle [\lambda_{\pi^0}, \lambda_{\pi^-}^\dagger][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle}{4 f_\pi^3 f_a M_{\rho^\pm}^2}\Big[
    t(u - s) + u(t - s) - 2(m_{\pi^0}^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)
  \Big],
  $$
  $$
  \boxed{\begin{aligned}
  \mathcal{M}_{G_V}^{\mathrm{tensor}}(a \to \pi^0\pi^+\pi^-)
  &= \frac{G_V^2\big\langle [\lambda_{\pi^0}, \lambda_{\pi^-}^\dagger][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle}{4 f_\pi^3 f_a M_{\rho^\pm}^2}\,\Delta_{\rho^\pm}\Bigg[
    \frac{t(u - s) - (m_{\pi^0}^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)}{\Delta_{\rho^\pm} - t} \\
  &\qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad
    + \frac{u(t - s) - (m_{\pi^0}^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)}{\Delta_{\rho^\pm} - u}
  \Bigg].
  \end{aligned}}
  $$

---

# 3. $a(p_a) \to \eta\pi\pi$ ($a \to \eta\pi^0\pi^0$ and $a \to \eta\pi^+\pi^-$)

Label $a(p_a) \to \eta(p_\eta)\pi_1(p_1)\pi_2(p_2)$ with $s = (p_1 + p_2)^2$, $t = (p_\eta + p_2)^2$, $u = (p_\eta + p_1)^2$ ($s + t + u = m_a^2 + m_\eta^2 + m_1^2 + m_2^2$). WZW and single-insertion odd-parity RChT vanish identically at tree level ($\epsilon_{\mu\nu\rho\sigma} p_a^\mu p_\eta^\nu p_1^\rho p_2^\sigma = 0$).

## $a(p_a) \to \eta\pi^0\pi^0$

- **LO-ChPT** (kinetic term vanishes identically for commuting diagonal $\lambda_\eta, \lambda_{\pi^0}$):
  $$
  \mathcal{M}_{\mathrm{LO}}(a \to \eta\pi^0\pi^0)
  = -\frac{1}{6 f_a f_\pi}\big\langle \big(\lambda_{\pi^0}^2\lambda_\eta + \lambda_{\pi^0}\lambda_\eta\lambda_{\pi^0} + \lambda_\eta\lambda_{\pi^0}^2\big)\{\widehat c_q^P, \chi_0\}\big\rangle,
  $$
  which reduces for commuting diagonal $\lambda_\eta, \lambda_{\pi^0}$ ($[\lambda_\eta, \lambda_{\pi^0}] = 0$) to
  $$
  \boxed{
  \mathcal{M}_{\mathrm{LO}}(a \to \eta\pi^0\pi^0)
  = -\frac{1}{2 f_a f_\pi}\big\langle \lambda_\eta \lambda_{\pi^0}^2 \{\widehat c_q^P, \chi_0\}\big\rangle.
  }
  $$
- **Even-parity $G_V$ vector exchange:** vanishes identically for all commuting diagonal $\lambda_\eta, \lambda_{\pi^0}$.

## $a(p_a) \to \eta\pi^+\pi^-$

- **LO-ChPT for general diagonal $\lambda_\eta, \widehat c_q^A, \widehat c_q^P, \chi_0$** (with $(X_1, X_2, X_3) = (\lambda_\eta, \lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger)$):
  $$
  \begin{aligned}
  \mathcal{M}_{\mathrm{LO}}(a \to \eta\pi^+\pi^-)
  &= \frac{m_a^2 + 3 m_\eta^2 - 3 s}{12 f_a f_\pi}\big\langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_\eta]\big\rangle
  - \frac{1}{12 f_a f_\pi}\sum_{\sigma \in S_3} \big\langle X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)} \{\widehat c_q^P, \chi_0\}\big\rangle \\
  &= \frac{m_a^2 + 3 m_\eta^2 - 3 s}{12 f_a f_\pi}\big\langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_\eta]\big\rangle \\
  &\quad - \frac{1}{12 f_a f_\pi}\Big[
    2\big\langle \lambda_\eta\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\}\{\widehat c_q^P, \chi_0\}\big\rangle
    + \big\langle \big(\lambda_{\pi^+}^\dagger \lambda_\eta \lambda_{\pi^-}^\dagger + \lambda_{\pi^-}^\dagger \lambda_\eta \lambda_{\pi^+}^\dagger\big)\{\widehat c_q^P, \chi_0\}\big\rangle
  \Big].
  \end{aligned}
  $$
- **Exact isospin-limit kinetic cancellation and matrix-level equality ($[\lambda_\eta, \lambda_{\pi^\pm}^\dagger] = 0$):**
  In the exact isospin limit, $\lambda_\eta = \cos\theta_\eta\,\lambda_{\eta_8} - \sin\theta_\eta\,\lambda_{\eta_0}$ is proportional to the identity on the $(u, d)$ subspace, so
  $$
  [\lambda_\eta, \lambda_{\pi^+}^\dagger] = [\lambda_\eta, \lambda_{\pi^-}^\dagger] = 0.
  $$
  Consequently, both the LO-ChPT kinetic trace $\langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_\eta]\rangle$ and the charged-$\rho^\pm$ even-parity $G_V$ exchange trace $\langle [\lambda_\eta, \lambda_{\pi^-}^\dagger][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\rangle$ vanish identically. Simultaneously, commuting $\lambda_\eta$ past $\lambda_{\pi^\pm}^\dagger$ collapses the six-term $S_3$ sum into $\sum_{\sigma \in S_3} X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)} = 3\,\lambda_\eta\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\}$, and the exact isospin-limit matrix identity $\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\} = 2\,\lambda_{\pi^0}^2$ yields
  $$
  \boxed{
  \mathcal{M}_{\mathrm{LO}}(a \to \eta\pi^+\pi^-)\Big|_{\mathrm{iso}}
  = -\frac{1}{4 f_a f_\pi}\big\langle \lambda_\eta \{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\}\{\widehat c_q^P, \chi_0\}\big\rangle
  = -\frac{1}{2 f_a f_\pi}\big\langle \lambda_\eta \lambda_{\pi^0}^2 \{\widehat c_q^P, \chi_0\}\big\rangle
  = \mathcal{M}_{\mathrm{LO}}(a \to \eta\pi^0\pi^0)\Big|_{\mathrm{iso}}.
  }
  $$
  When isospin breaking generates $[\lambda_\eta, \lambda_{\pi^\pm}^\dagger] \neq 0$ (e.g. via $\pi^0$--$\eta$ mixing) **and** $[\widehat c_q^A, \lambda_{\pi^\pm}^\dagger] \neq 0$, both the kinetic term above and the charged-$\rho^\pm$ even-parity $G_V$ exchange (obtained from Section 2 by replacing $\lambda_{\pi^0} \to \lambda_\eta$ and $m_{\pi^0} \to m_\eta$) turn on.

---

# 4. $a(p_a) \to \gamma(k, \varepsilon_\gamma)\pi\pi$ ($a \to \gamma\pi^+\pi^-$ and $a \to \gamma\pi^0\pi^0$)

Use $p_a = k + p_1 + p_2$, $k^2 = 0$, $s = (p_1 + p_2)^2$, $t = (k + p_2)^2$, $u = (k + p_1)^2$, and the Lorentz decomposition ([alp-photon-pp-hypotheses-2-3.md](../photon-two-pseudoscalar/alp-photon-pp-hypotheses-2-3.md)):
$$
\mathcal{M}\!\left(a(p_a) \to \gamma(k, \varepsilon_\gamma)\pi_1(p_1)\pi_2(p_2)\right)
= \epsilon_{\mu\nu\rho\sigma}\,\varepsilon_\gamma^{*\mu}\, p_1^\nu p_2^\rho k^\sigma\,\mathcal{A}_{\gamma\pi_1\pi_2}(s, t, u).
$$

- **Exact vanishing of LO-ChPT at tree level:** Expanding $\mathcal{L}_{\mathrm{LO}} = \frac{f_\pi^2}{4}\langle u_\mu u^\mu + \chi_+\rangle$ to $\mathcal{O}(a \Phi^2)$ in the no-mixing basis with $\widehat c_q^V = c_q^{VS} = 0$ and $\widehat c_q^S = 0$ gives zero identically. Because a CP-odd ALP has no tree-level $a\pi^+\pi^-$ vertex, there is no scalar QED bremsstrahlung.
- **Exact vanishing of $a \to \gamma\pi^0\pi^0$:** Both $\mathcal{A}_{\mathrm{WZW}}$ and $\mathcal{A}_{\gamma\pi^0\pi^0}^{\mathrm{odd\text{-}RChT}}$ vanish identically (under both Hypothesis 2 and Hypothesis 3, split or degenerate masses) because $[\lambda_{\pi^0}, \lambda_{\pi^0}] = [\lambda_{\pi^0}, \widehat c_q^A] = 0$.
- **Coherent $a \to \gamma\pi^+\pi^-$ amplitude:**
  $$
  \mathcal{A}_{\gamma\pi^+\pi^-}(s, t, u)
  = \mathcal{A}_{\mathrm{WZW}}
  + \mathcal{A}_{\gamma\pi^+\pi^-}^{\mathrm{odd\text{-}RChT}}(s, t, u)
  \quad \big(+\;\mathcal{A}_{\mathrm{VPPP}}\big),
  $$
  where $\mathcal{A}_{\mathrm{VPPP}} = e\,\mathcal{F}_{\mathrm{VPPP}}$ denotes the optional unfixed $\mathcal{O}(p^6)$ local $VPPP$ operators cataloged in [alp-isovector-pion-production-amplitude.md](../lepton-pair/alp-isovector-pion-production-amplitude.md).

## WZW contact contribution

Cross-checked against [`scripts/derive_wzw_alp_photon_two_pseudoscalar.py`](../../../scripts/derive_wzw_alp_photon_two_pseudoscalar.py) with canonical orientation $-1$, the exact matrix-trace WZW alternating trace is
$$
\boxed{
\mathcal{A}_{\mathrm{WZW}}
= -\frac{N_C e}{12\pi^2 f_a f_\pi^2}\sum_{\sigma \in S_3} \operatorname{sgn}(\sigma)\big\langle Q X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)}\big\rangle,
\qquad
(X_1, X_2, X_3) = \big(\widehat c_q^A,\, \lambda_{\pi^+}^\dagger,\, \lambda_{\pi^-}^\dagger\big).
}
$$

## Odd-parity RChT in general $\sum_{T_R}$ trace form (split vector masses)

From [alp-photon-pp-hypotheses-2-3.md](../photon-two-pseudoscalar/alp-photon-pp-hypotheses-2-3.md), summing over the complete orthonormal Hermitian vector nonet $\{T_R\}_{R=1}^9$ with split masses $(M_\rho, M_\omega, M_\phi, M_{\rho^\pm})$ and arbitrary $\theta_V$ gives
$$
\boxed{
\mathcal{A}_{\gamma\pi^+\pi^-}^{\mathrm{odd\text{-}RChT}}(s, t, u)
= \sum_{T_R}\left[
  +\frac{G_V\,\mathcal{H}_R(a; s)\big\langle T_R[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle}{\sqrt{2}\, f_\pi^2 (s - M_R^2 + i0)}
  + \frac{\sqrt{2}\, G_V\,\mathcal{H}_R(\pi^-; t)\big\langle T_R[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle}{f_\pi f_a (t - M_R^2 + i0)}
  - \frac{\sqrt{2}\, G_V\,\mathcal{H}_R(\pi^+; u)\big\langle T_R[\lambda_{\pi^-}^\dagger, \widehat c_q^A]\big\rangle}{f_\pi f_a (u - M_R^2 + i0)}
\right].
}
$$
The radiative transition vertices in pure matrix-trace form are:

- **Hypothesis 2 (`Kampf:2011ty` + $U(3)$ EOM + $P(1300)$), split $(M_\rho, M_\omega, M_\phi)$ and arbitrary $\theta_V$:**
  $$
  \begin{aligned}
  \mathcal{H}_R^{(2)}(a; s)
  &= \frac{\sqrt{2}\, e}{f_a}\Bigg\{
    \frac{N_C s}{16\pi^2 F_V}\big\langle \{T_R, Q\}\widehat c_q^A\big\rangle
    + \left[\left(\frac{N_C M_V^2}{16\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V^2}\right) s - \frac{f_\pi^2 m_a^2}{2 F_V^2}\right]\big\langle \{T_R, \mathcal{W}_\gamma(0)\}\widehat c_q^A\big\rangle \\
  &\qquad\qquad
    - \frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_a^2)}\big\langle \{T_R, Q\}\{\widehat c_q^P, \chi_0\}\big\rangle
    + \frac{f_\pi^2 M_V^2(1 + \delta_A)}{2 F_V^2 (M_P^2 - m_a^2)}\big\langle \{T_R, \mathcal{W}_\gamma(0)\}\{\widehat c_q^P, \chi_0\}\big\rangle \\
  &\qquad\qquad
    - \big\langle\{\widehat c_q^P, \chi_0\}\big\rangle\Bigg[
      \left(8\sqrt{2}\,\kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{6 F_V (M_P^2 - m_a^2)}\right)\langle T_R Q\rangle \\
  &\qquad\qquad\qquad\qquad\qquad
      - \left(16\,\kappa_1^{VV} + \frac{d_{m0}}{d_m}\frac{f_\pi^2 M_V^2(1 + \delta_A)}{3 F_V^2 (M_P^2 - m_a^2)}\right)\big\langle T_R \mathcal{W}_\gamma(0)\big\rangle
    \Bigg]
  \Bigg\},
  \end{aligned}
  $$
  $$
  \begin{aligned}
  \mathcal{H}_R^{(2)}(\pi^\pm; r^2)
  &= -\frac{e}{\sqrt{2}\, f_\pi}\Bigg\{
    \frac{N_C r^2}{16\pi^2 F_V}\big\langle \{T_R, Q\}\lambda_{\pi^\pm}^\dagger\big\rangle
    + \left[\left(\frac{N_C M_V^2}{16\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V^2}\right) r^2 - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 F_V^2}\right]\big\langle \{T_R, \mathcal{W}_\gamma(0)\}\lambda_{\pi^\pm}^\dagger\big\rangle \\
  &\qquad\qquad
    - \frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_{\pi^\pm}^2)}\big\langle \{T_R, Q\}\{\lambda_{\pi^\pm}^\dagger, \chi_0\}\big\rangle
    + \frac{f_\pi^2 M_V^2(1 + \delta_A)}{2 F_V^2 (M_P^2 - m_{\pi^\pm}^2)}\big\langle \{T_R, \mathcal{W}_\gamma(0)\}\{\lambda_{\pi^\pm}^\dagger, \chi_0\}\big\rangle
  \Bigg\} \\
  &\quad - \frac{8 e c_4}{f_\pi M_V}\big\langle T_R[[\lambda_{\pi^\pm}^\dagger, Q], \chi_0]\big\rangle,
  \end{aligned}
  $$
  where $\langle\{\lambda_{\pi^\pm}^\dagger, \chi_0\}\rangle = 0$ removes all OZI double-trace terms from $\mathcal{H}_R^{(2)}(\pi^\pm; r^2)$.
- **Hypothesis 3 ($M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, $\kappa_{13}^V = \kappa_1^{VV} = d_{m0} = 0$), split $(M_\rho, M_\omega, M_\phi)$ and arbitrary $\theta_V$:**
  $$
  \begin{aligned}
  \mathcal{H}_R^{(3)}(a; s)
  &= \frac{\sqrt{2}\, e}{f_a}\left\{
    \frac{N_C s}{16\pi^2 F_V}\big\langle \{T_R, Q\}\widehat c_q^A\big\rangle
    + \left(\frac{N_C M_V^2}{16\pi^2 F_V^2} s - \frac{f_\pi^2 m_a^2}{2 F_V^2}\right)\big\langle \{T_R, \mathcal{W}_\gamma(0)\}\widehat c_q^A\big\rangle
  \right\}, \\
  \mathcal{H}_R^{(3)}(\pi^\pm; r^2)
  &= -\frac{e}{\sqrt{2}\, f_\pi}\left\{
    \frac{N_C r^2}{16\pi^2 F_V}\big\langle \{T_R, Q\}\lambda_{\pi^\pm}^\dagger\big\rangle
    + \left(\frac{N_C M_V^2}{16\pi^2 F_V^2} r^2 - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 F_V^2}\right)\big\langle \{T_R, \mathcal{W}_\gamma(0)\}\lambda_{\pi^\pm}^\dagger\big\rangle
  \right\} \\
  &\quad - \frac{8 e c_4}{f_\pi M_V}\big\langle T_R[[\lambda_{\pi^\pm}^\dagger, Q], \chi_0]\big\rangle.
  \end{aligned}
  $$

## Closed-form $U(3)$-completeness contractions and partial-fraction decomposition

Partial-fractioning via $\frac{r^2}{r^2 - M_R^2} = 1 + \frac{M_R^2}{r^2 - M_R^2}$ separates $\mathcal{A}_{\gamma\pi^+\pi^-}^{\mathrm{odd\text{-}RChT}} = \mathcal{A}^{\mathrm{contact}} + \frac{\mathcal{R}_s}{s - M_\rho^2} + \frac{\mathcal{R}_t}{t - M_{\rho^\pm}^2} + \frac{\mathcal{R}_u}{u - M_{\rho^\pm}^2}$. For $a \to \gamma\pi^+\pi^-$ with diagonal $\widehat c_q^A$, $[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]$ projects exclusively onto $T_\rho$ (mass $M_\rho$) and $[\lambda_{\pi^\pm}^\dagger, \widehat c_q^A]$ projects exclusively onto the degenerate charged-$\rho^\pm$ doublet (mass $M_{\rho^\pm}$), so $U(3)$ completeness $\sum_{T_R}\langle T_R A\rangle\langle T_R B\rangle = \langle A B\rangle$ contracts every channel into single and double matrix traces even for split $(M_\rho, M_\omega, M_\phi, M_{\rho^\pm})$ and arbitrary $\theta_V$ (with $\mathcal{R}_u = \mathcal{R}_t$ identically in every case below).

### 1. Degenerate vector-mass limit ($M_\rho = M_\omega = M_\phi = M_{\rho^\pm} = M_V$, $\mathcal{W}_\gamma(0) = \frac{F_V}{M_V^2} Q$)

- **Hypothesis 3 (full closed-form single-trace amplitude):**
  $$
  \boxed{\begin{aligned}
  \mathcal{A}_{\gamma\pi^+\pi^-}^{(3,\mathrm{deg})}(s, t, u)
  &= \frac{G_V e}{f_a f_\pi^2 F_V}\Bigg[
    \left(\frac{N_C s}{8\pi^2} - \frac{f_\pi^2 m_a^2}{2 M_V^2}\right)\frac{\big\langle \{Q, \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle}{s - M_V^2} \\
  &\qquad\qquad\quad
    - \left(\frac{N_C t}{8\pi^2} - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 M_V^2}\right)\frac{\big\langle \{Q, \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle}{t - M_V^2} \\
  &\qquad\qquad\quad
    + \left(\frac{N_C u}{8\pi^2} - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 M_V^2}\right)\frac{\big\langle \{Q, \lambda_{\pi^+}^\dagger\}[\lambda_{\pi^-}^\dagger, \widehat c_q^A]\big\rangle}{u - M_V^2}
  \Bigg] \\
  &\quad + \frac{8\sqrt{2}\, G_V e c_4}{f_a f_\pi^2 M_V}\left[
    -\frac{\big\langle [[\lambda_{\pi^-}^\dagger, Q], \chi_0][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle}{t - M_V^2}
    + \frac{\big\langle [[\lambda_{\pi^+}^\dagger, Q], \chi_0][\lambda_{\pi^-}^\dagger, \widehat c_q^A]\big\rangle}{u - M_V^2}
  \right].
  \end{aligned}}
  $$
  Applying the exact non-commuting trace identity
  $$
  \big\langle \{M, \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle
  - \big\langle \{M, \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle
  + \big\langle \{M, \lambda_{\pi^+}^\dagger\}[\lambda_{\pi^-}^\dagger, \widehat c_q^A]\big\rangle
  = 2\sum_{\sigma \in S_3}\operatorname{sgn}(\sigma)\big\langle M X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)}\big\rangle
  $$
  (for $M = Q$, with $(X_1, X_2, X_3) = (\widehat c_q^A, \lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger)$) yields the partial-fractioned pieces:
  $$
  \mathcal{A}^{\mathrm{contact},(3,\mathrm{deg})}
  = -\frac{3 G_V}{F_V}\mathcal{A}_{\mathrm{WZW}},
  $$
  $$
  \mathcal{R}_s^{(3,\mathrm{deg})}
  = \frac{G_V e}{f_a f_\pi^2 F_V}\left(\frac{N_C M_V^2}{8\pi^2} - \frac{f_\pi^2 m_a^2}{2 M_V^2}\right)\big\langle \{Q, \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle,
  $$
  $$
  \mathcal{R}_t^{(3,\mathrm{deg})} = \mathcal{R}_u^{(3,\mathrm{deg})}
  = -\frac{G_V e}{f_a f_\pi^2 F_V}\left(\frac{N_C M_V^2}{8\pi^2} - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 M_V^2}\right)\big\langle \{Q, \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle
  - \frac{8\sqrt{2}\, G_V e c_4}{f_a f_\pi^2 M_V}\big\langle [[\lambda_{\pi^-}^\dagger, Q], \chi_0][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle.
  $$

- **Hypothesis 2 (degenerate $M_i = M_V$, closed-form single/double-trace contact and residues):**
  $$
  \mathcal{A}^{\mathrm{contact},(2,\mathrm{deg})}
  = -\frac{3 G_V}{F_V}\left(1 + \frac{4\pi^2 f_\pi^2 \delta_{\mathrm{BL}}}{N_C M_V^2}\right)\mathcal{A}_{\mathrm{WZW}},
  $$
  $$
  \begin{aligned}
  \mathcal{R}_s^{(2,\mathrm{deg})}
  &= \frac{G_V e}{f_a f_\pi^2 F_V}\Bigg\{
    \left(\frac{N_C M_V^2}{8\pi^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2} - \frac{f_\pi^2 m_a^2}{2 M_V^2}\right)\big\langle \{Q, \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle \\
  &\qquad\qquad\quad
    + \frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{4(M_P^2 - m_a^2)}\big\langle \{Q, \{\widehat c_q^P, \chi_0\}\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle \\
  &\qquad\qquad\quad
    + \left[
      \frac{16 F_V^2}{M_V^2}\kappa_1^{VV}
      - 8\sqrt{2}\, F_V \kappa_{13}^V
      + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{6(M_P^2 - m_a^2)}
    \right]\big\langle\{\widehat c_q^P, \chi_0\}\big\rangle \big\langle Q[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle
  \Bigg\},
  \end{aligned}
  $$
  $$
  \begin{aligned}
  \mathcal{R}_t^{(2,\mathrm{deg})} = \mathcal{R}_u^{(2,\mathrm{deg})}
  &= -\frac{G_V e}{f_a f_\pi^2 F_V}\Bigg[
    \left(\frac{N_C M_V^2}{8\pi^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2} - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 M_V^2}\right)\big\langle \{Q, \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle \\
  &\qquad\qquad\qquad
    + \frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{4(M_P^2 - m_{\pi^\pm}^2)}\big\langle \{Q, \{\lambda_{\pi^-}^\dagger, \chi_0\}\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle
  \Bigg] \\
  &\quad - \frac{8\sqrt{2}\, G_V e c_4}{f_a f_\pi^2 M_V}\big\langle [[\lambda_{\pi^-}^\dagger, Q], \chi_0][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle.
  \end{aligned}
  $$

### 2. Split vector masses $(M_\rho, M_\omega, M_\phi, M_{\rho^\pm})$ and arbitrary $\theta_V$

Applying the same trace identity with both $M = Q$ and $M = \mathcal{W}_\gamma(0)$ gives the exact split-mass contact and pole residues (cross-checked symbolically against [`scripts/derive_alp_photon_pp_hypotheses_2_3.py`](../../../scripts/derive_alp_photon_pp_hypotheses_2_3.py) for arbitrary $\theta_V$):

- **Hypothesis 2 (split vector masses, arbitrary $\theta_V$):**
  $$
  \begin{aligned}
  \mathcal{A}^{\mathrm{contact},(2,\mathrm{split})}
  &= \frac{G_V e}{f_a f_\pi^2}\Bigg[
    \frac{N_C}{8\pi^2 F_V}\sum_{\sigma \in S_3}\operatorname{sgn}(\sigma)\big\langle Q X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)}\big\rangle \\
  &\qquad\qquad
    + \left(\frac{N_C M_V^2}{8\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{F_V^2}\right)\sum_{\sigma \in S_3}\operatorname{sgn}(\sigma)\big\langle \mathcal{W}_\gamma(0) X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)}\big\rangle
  \Bigg],
  \end{aligned}
  $$
  $$
  \begin{aligned}
  \mathcal{R}_{s,\rho^0}^{(2,\mathrm{split})}
  &= \frac{G_V e}{f_a f_\pi^2}\Bigg\{
    \frac{N_C M_\rho^2}{16\pi^2 F_V}\big\langle \{Q, \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle
    + \left[\left(\frac{N_C M_V^2}{16\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V^2}\right) M_\rho^2 - \frac{f_\pi^2 m_a^2}{2 F_V^2}\right]\big\langle \{\mathcal{W}_\gamma(0), \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle \\
  &\qquad\qquad
    - \frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_a^2)}\big\langle \{Q, \{\widehat c_q^P, \chi_0\}\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle
    + \frac{f_\pi^2 M_V^2(1 + \delta_A)}{2 F_V^2 (M_P^2 - m_a^2)}\big\langle \{\mathcal{W}_\gamma(0), \{\widehat c_q^P, \chi_0\}\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle \\
  &\qquad\qquad
    - \big\langle\{\widehat c_q^P, \chi_0\}\big\rangle\Bigg[
      \left(8\sqrt{2}\,\kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{6 F_V (M_P^2 - m_a^2)}\right)\big\langle Q[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle \\
  &\qquad\qquad\qquad\qquad\qquad
      - \left(16\,\kappa_1^{VV} + \frac{d_{m0}}{d_m}\frac{f_\pi^2 M_V^2(1 + \delta_A)}{3 F_V^2 (M_P^2 - m_a^2)}\right)\big\langle \mathcal{W}_\gamma(0)[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle
    \Bigg]
  \Bigg\},
  \end{aligned}
  $$
  $$
  \begin{aligned}
  \mathcal{R}_{t,\rho^\pm}^{(2,\mathrm{split})} = \mathcal{R}_{u,\rho^\pm}^{(2,\mathrm{split})}
  &= -\frac{G_V e}{f_a f_\pi^2}\Bigg\{
    \frac{N_C M_{\rho^\pm}^2}{16\pi^2 F_V}\big\langle \{Q, \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle \\
  &\qquad\qquad\quad
    + \left[\left(\frac{N_C M_V^2}{16\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V^2}\right) M_{\rho^\pm}^2 - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 F_V^2}\right]\big\langle \{\mathcal{W}_\gamma(0), \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle \\
  &\qquad\qquad\quad
    - \frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_{\pi^\pm}^2)}\big\langle \{Q, \{\lambda_{\pi^-}^\dagger, \chi_0\}\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle
    + \frac{f_\pi^2 M_V^2(1 + \delta_A)}{2 F_V^2 (M_P^2 - m_{\pi^\pm}^2)}\big\langle \{\mathcal{W}_\gamma(0), \{\lambda_{\pi^-}^\dagger, \chi_0\}\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle
  \Bigg\} \\
  &\quad - \frac{8\sqrt{2}\, G_V e c_4}{f_a f_\pi^2 M_V}\big\langle [[\lambda_{\pi^-}^\dagger, Q], \chi_0][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle.
  \end{aligned}
  $$
- **Hypothesis 3 (split vector masses, arbitrary $\theta_V$):** set $M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, and $\kappa_{13}^V = \kappa_1^{VV} = d_{m0} = 0$ in the three expressions above:
  $$
  \mathcal{A}^{\mathrm{contact},(3,\mathrm{split})}
  = \frac{G_V N_C e}{8\pi^2 f_a f_\pi^2 F_V}\sum_{\sigma \in S_3}\operatorname{sgn}(\sigma)\left[
    \big\langle Q X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)}\big\rangle
    + \frac{M_V^2}{F_V}\big\langle \mathcal{W}_\gamma(0) X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)}\big\rangle
  \right],
  $$
  $$
  \mathcal{R}_{s,\rho^0}^{(3,\mathrm{split})}
  = \frac{G_V e}{f_a f_\pi^2}\left[
    \frac{N_C M_\rho^2}{16\pi^2 F_V}\big\langle \{Q, \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle
    + \left(\frac{N_C M_V^2 M_\rho^2}{16\pi^2 F_V^2} - \frac{f_\pi^2 m_a^2}{2 F_V^2}\right)\big\langle \{\mathcal{W}_\gamma(0), \widehat c_q^A\}[\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger]\big\rangle
  \right],
  $$
  $$
  \begin{aligned}
  \mathcal{R}_{t,\rho^\pm}^{(3,\mathrm{split})} = \mathcal{R}_{u,\rho^\pm}^{(3,\mathrm{split})}
  &= -\frac{G_V e}{f_a f_\pi^2}\left[
    \frac{N_C M_{\rho^\pm}^2}{16\pi^2 F_V}\big\langle \{Q, \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle
    + \left(\frac{N_C M_V^2 M_{\rho^\pm}^2}{16\pi^2 F_V^2} - \frac{f_\pi^2 m_{\pi^\pm}^2}{2 F_V^2}\right)\big\langle \{\mathcal{W}_\gamma(0), \lambda_{\pi^-}^\dagger\}[\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle
  \right] \\
  &\quad - \frac{8\sqrt{2}\, G_V e c_4}{f_a f_\pi^2 M_V}\big\langle [[\lambda_{\pi^-}^\dagger, Q], \chi_0][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle.
  \end{aligned}
  $$

---

# 5. $a(p_a) \to \gamma(k, \varepsilon_\gamma)\ell^+(p_+)\ell^-(p_-)$

Kinematics: $p_a = k + q$, $q = p_+ + p_-$, $s_{\ell\ell} = q^2 \in [4 m_\ell^2, m_a^2]$, $k^2 = 0$, $p_\pm^2 = m_\ell^2$, $t_\ell = (k + p_-)^2$, $u_\ell = (k + p_+)^2$, $s_{\ell\ell} + t_\ell + u_\ell = m_a^2 + 2 m_\ell^2$.

## Dalitz single-virtual-photon conversion

Contracting the outgoing $a(p_a) \to \gamma(k,\mu)\gamma^*(q,\nu)$ vertex $+i e^2 \epsilon_{\mu\nu\rho\sigma} \varepsilon_\gamma^{*\mu} k^\rho q^\sigma F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)$ with the Feynman-gauge photon propagator $-i g^{\nu\alpha}/s_{\ell\ell}$ and the QED lepton vertex $\bar u(p_-)(-i e Q_\ell \gamma_\alpha)v(p_+)$ gives $-Q_\ell \frac{e^3}{s_{\ell\ell}}$. For charged leptons ($Q_\ell = -1$):
$$
\boxed{
\mathcal{M}_{\mathrm{Dalitz}}(a \to \gamma\ell^+\ell^-)
= +\frac{e^3}{s_{\ell\ell}}\,\epsilon_{\mu\nu\rho\sigma}\,\varepsilon_\gamma^{*\mu}\, k^\rho q^\sigma\, F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)\,\big[\bar u(p_-)\gamma^\nu v(p_+)\big].
}
$$

### Singly virtual transition form factor $F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)$

- **Asymptotic component:** In `Messerli:2025rnv` Eq. (4.7) ([alp-doubly-virtual-tff-physics-summary.md](../lepton-pair/alp-doubly-virtual-tff-physics-summary.md)), $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_{\ell\ell}, 0) = 0$ identically for all $m_a$ (for $v > m_a^2$, $f_a^{\mathrm{asym}}(v, 0) = \frac{v^2 - m_a^2 v}{\sqrt{(v - m_a^2)^2}} - v = 0$, and the companion term carries prefactor $s_2 = 0$).
- **Hypothesis 2 (split $M_\rho, M_\omega, M_\phi$, arbitrary $\theta_V$, cross-checked against [`scripts/derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py)):**
  $$
  F_{a\gamma^*\gamma}^{(2,\mathrm{split})}(s_{\ell\ell}, 0)
  = \frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a}
  + \sum_{i \in \{\rho,\omega,\phi\}} A_i^{\mathrm{single}}\left[
    W_i(s_{\ell\ell}) + \mathcal{S}_{V'}(s_{\ell\ell})\,\frac{R_i}{M_i^2}
  \right]
  + \sum_{i,j \in \{\rho,\omega,\phi\}} B_{ij}^{\mathrm{double}}\, W_i(s_{\ell\ell})\,\frac{R_j}{M_j^2},
  $$
  with explicit matrix-trace partial-fraction coefficients
  $$
  \begin{aligned}
  A_i^{\mathrm{single}}
  &= \frac{\langle T_i Q \widehat c_q^A\rangle}{f_a}\left(\frac{N_C(M_V^2 - M_i^2)}{4\pi^2 F_V} + \frac{2 f_\pi^2 \delta_{\mathrm{BL}}}{F_V}\right)
  + \frac{f_\pi^2 (1 + \delta_{\mathrm{BL}})}{f_a F_V (M_P^2 - m_a^2)}\big\langle T_i Q \{\widehat c_q^P, \chi_0\}\big\rangle \\
  &\quad + \frac{\langle T_i Q\rangle \big\langle\{\widehat c_q^P, \chi_0\}\big\rangle}{f_a}\left(
    16\sqrt{2}\,\kappa_{13}^V
    + \frac{d_{m0}}{d_m}\frac{f_\pi^2 (1 + \delta_{\mathrm{BL}})}{3 F_V (M_P^2 - m_a^2)}
  \right),
  \end{aligned}
  $$
  $$
  \begin{aligned}
  B_{ij}^{\mathrm{double}}
  &= \frac{\langle T_i T_j \widehat c_q^A\rangle}{f_a}\left[
    -\left(\frac{N_C M_V^2}{4\pi^2 F_V^2} + \frac{2 f_\pi^2 \delta_{\mathrm{BL}}}{F_V^2}\right)(M_i^2 + M_j^2)
    + \frac{2 f_\pi^2 m_a^2}{F_V^2}
  \right]
  - \frac{2 f_\pi^2 M_V^2 (1 + \delta_A)}{f_a F_V^2 (M_P^2 - m_a^2)}\big\langle T_i T_j \{\widehat c_q^P, \chi_0\}\big\rangle \\
  &\quad - \delta_{ij}\frac{\big\langle\{\widehat c_q^P, \chi_0\}\big\rangle}{f_a}\left(
    32\,\kappa_1^{VV}
    + \frac{d_{m0}}{d_m}\frac{2 f_\pi^2 M_V^2 (1 + \delta_A)}{3 F_V^2 (M_P^2 - m_a^2)}
  \right),
  \end{aligned}
  $$
  where $\mathcal{S}_{V'}(s_{\ell\ell}) = 1$ in unsoftened tree-level `Kampf:2011ty` and $\mathcal{S}_{V'}(s_{\ell\ell}) = \frac{M_{V'}^2}{M_{V'}^2 - s_{\ell\ell}}$ under the effective higher-vector softening of [alp-doubly-virtual-tff-physics-summary.md](../lepton-pair/alp-doubly-virtual-tff-physics-summary.md). At $s_{\ell\ell} = 0$, both agree identically ($\mathcal{S}_{V'}(0) = 1$); as $s_{\ell\ell} \to -\infty$, the unsoftened tree formula approaches the constant $\frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a} + \sum_i A_i^{\mathrm{single}} \frac{R_i}{M_i^2}$, whereas $M_{V'}$ softening removes the hadronic constant completely and restores $1/s_{\ell\ell}$ Brodsky--Lepage falloff.
- **Hypothesis 2, degenerate vector masses $M_i = M_V$ ($\mathcal{S}_{V'}(s_{\ell\ell}) = \frac{M_{V'}^2}{M_{V'}^2 - s_{\ell\ell}}$ when softened, or $1$ when unsoftened):**
  $$
  \begin{aligned}
  F_{a\gamma^*\gamma}^{(2,\mathrm{deg})}(s_{\ell\ell}, 0)
  &= \frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a}
  + \frac{\big\langle Q^2 \widehat c_q^A\big\rangle}{f_a}\left[
    \frac{-\frac{N_C M_V^2}{2\pi^2} - 2 f_\pi^2 \delta_{\mathrm{BL}} + \frac{2 f_\pi^2 m_a^2}{M_V^2}}{M_V^2 - s_{\ell\ell}}
    + \frac{2 f_\pi^2 \delta_{\mathrm{BL}}}{M_V^2}\,\mathcal{S}_{V'}(s_{\ell\ell})
  \right] \\
  &\quad + \frac{f_\pi^2 \big\langle Q^2\{\widehat c_q^P, \chi_0\}\big\rangle}{f_a (M_P^2 - m_a^2)}\left[
    \frac{-1 - 2\delta_A + \delta_{\mathrm{BL}}}{M_V^2 - s_{\ell\ell}}
    + \frac{1 + \delta_{\mathrm{BL}}}{M_V^2}\,\mathcal{S}_{V'}(s_{\ell\ell})
  \right] \\
  &\quad + \frac{\langle Q^2 \rangle\big\langle\{\widehat c_q^P, \chi_0\}\big\rangle}{f_a}\Bigg\{
    \frac{16\sqrt{2}\, F_V \kappa_{13}^V - \frac{32 F_V^2}{M_V^2}\kappa_1^{VV} - \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{3(M_P^2 - m_a^2)}}{M_V^2 - s_{\ell\ell}} \\
  &\qquad\qquad\qquad\qquad\qquad\quad
    + \left[\frac{16\sqrt{2}\, F_V}{M_V^2}\kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{3 M_V^2 (M_P^2 - m_a^2)}\right]\mathcal{S}_{V'}(s_{\ell\ell})
  \Bigg\}.
  \end{aligned}
  $$
- **Hypothesis 3 ($M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, OZI $= 0$):**
  For split vector masses $(M_\rho, M_\omega, M_\phi)$, the coefficients reduce to
  $$
  A_i^{\mathrm{single},(3)} = \frac{N_C(M_V^2 - M_i^2)}{4\pi^2 f_a F_V}\langle T_i Q \widehat c_q^A\rangle, \qquad
  B_{ij}^{\mathrm{double},(3)} = \frac{\langle T_i T_j \widehat c_q^A\rangle}{f_a}\left[-\frac{N_C M_V^2}{4\pi^2 F_V^2}(M_i^2 + M_j^2) + \frac{2 f_\pi^2 m_a^2}{F_V^2}\right].
  $$
  For degenerate $M_i = M_V$, $A_i^{\mathrm{single},(3)} = 0$ identically, so the unsoftened and $M_{V'}$-softened forms coincide for all $s_{\ell\ell}$:
  $$
  \boxed{
  F_{a\gamma^*\gamma}^{(3,\mathrm{deg})}(s_{\ell\ell}, 0)
  = \frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a}
  + \frac{M_V^2}{M_V^2 - s_{\ell\ell}}\left(
    -\frac{N_C}{2\pi^2 f_a} + \frac{2 f_\pi^2 m_a^2}{f_a M_V^4}
  \right)\big\langle Q^2 \widehat c_q^A\big\rangle.
  }
  $$

## Direct ALP--lepton bremsstrahlung ($c_\ell \neq 0$)

From $\mathcal{L}_{a\ell\ell} = \frac{c_\ell}{2 f_a}(\partial_\mu a)\bar\ell \gamma^\mu \gamma_5 \ell \simeq -i\frac{m_\ell c_\ell}{f_a} a\,\bar\ell \gamma_5 \ell$ and $\mathcal{L}_{\mathrm{QED}} = -e Q_\ell A_\mu \bar\ell \gamma^\mu \ell$ ($Q_\ell = -1$):
$$
\begin{aligned}
\mathcal{M}_{\mathrm{brem}}(a \to \gamma\ell^+\ell^-)
&= +i \frac{e m_\ell c_\ell}{f_a}\,\varepsilon_{\gamma,\mu}^*\,\bar u(p_-)\left[
  \gamma^\mu \frac{\not p_- + \not k + m_\ell}{t_\ell - m_\ell^2}\gamma_5
  + \gamma_5 \frac{-\not p_+ - \not k + m_\ell}{u_\ell - m_\ell^2}\gamma^\mu
\right] v(p_+) \\
&= +i \frac{e m_\ell c_\ell}{f_a}\,\varepsilon_{\gamma,\mu}^*\,\bar u(p_-)\left[
  \frac{2 p_-^\mu + \gamma^\mu \not k}{2 p_- \cdot k}
  - \frac{2 p_+^\mu + \not k \gamma^\mu}{2 p_+ \cdot k}
\right]\gamma_5 v(p_+).
\end{aligned}
$$
Explicit $4\times 4$ Dirac-matrix algebra in [`scripts/derive_alp_six_process_amplitudes.py`](../../../scripts/derive_alp_six_process_amplitudes.py) verifies all three properties symbolically on shell:
1. **Derivative--pseudoscalar tree equivalence:** the derivative vertex $\frac{c_\ell}{2 f_a}\not p_a \gamma_5$ and the pseudoscalar vertex $\frac{m_\ell c_\ell}{f_a}\gamma_5$ yield the exact same tree-level bremsstrahlung amplitude because the two local contact remainders cancel identically.
2. **QED Ward identity:** $k_\mu \mathcal{M}_{\mathrm{brem}}^\mu = 0$ identically.
3. **Hadrophilic/gluophilic limit:** for $c_\ell = 0$, $\mathcal{M}_{\mathrm{brem}} = 0$ identically at tree level. When $c_\ell \neq 0$, the Dalitz--bremsstrahlung spin- and polarization-summed interference is **non-vanishing** and helicity-suppressed by $m_\ell^2$:
   $$
   2\operatorname{Re}\!\left(\sum_{\mathrm{pol,spins}} \mathcal{M}_{\mathrm{Dalitz}}\mathcal{M}_{\mathrm{brem}}^*\right)
   = -\frac{16 e^4 m_\ell^2 c_\ell (m_a^2 - s_{\ell\ell})}{f_a\big[s_{\ell\ell} - (s_{\ell\ell} - 4 m_\ell^2)\cos^2\theta_\ell\big]}\operatorname{Re}\!\left[F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)\right].
   $$

## Spin-summed Dalitz differential width ($c_\ell = 0$)

In the $\ell^+\ell^-$ rest frame (with $\theta_\ell$ the angle between $\vec p_-$ and $\vec k$), explicit $4\times 4$ Dirac traces give
$$
\sum_{\mathrm{pol,spins}} \left|\mathcal{M}_{\mathrm{Dalitz}}\right|^2
= \frac{e^6 (m_a^2 - s_{\ell\ell})^2}{2 s_{\ell\ell}^2}\left[
  s_{\ell\ell} + 4 m_\ell^2 + (s_{\ell\ell} - 4 m_\ell^2)\cos^2\theta_\ell
\right]\left|F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)\right|^2.
$$
Integrating $\frac{\mathrm{d}^2\Gamma}{\mathrm{d}s_{\ell\ell}\,\mathrm{d}\cos\theta_\ell} = \frac{(m_a^2 - s_{\ell\ell})\sqrt{1 - 4 m_\ell^2/s_{\ell\ell}}}{512\pi^3 m_a^3}\sum_{\mathrm{pol,spins}}|\mathcal{M}_{\mathrm{Dalitz}}|^2$ over $\cos\theta_\ell \in [-1, 1]$ with $e^6 = (4\pi\alpha_{\mathrm{em}})^3$ yields the exact Dalitz differential width:
$$
\boxed{
\frac{\mathrm{d}\Gamma(a \to \gamma\ell^+\ell^-)}{\mathrm{d}s_{\ell\ell}}
= \frac{\alpha_{\mathrm{em}}^3 m_a^3}{6 s_{\ell\ell}}
\sqrt{1 - \frac{4 m_\ell^2}{s_{\ell\ell}}}
\left(1 + \frac{2 m_\ell^2}{s_{\ell\ell}}\right)
\left(1 - \frac{s_{\ell\ell}}{m_a^2}\right)^3
\left|F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)\right|^2.
}
$$
Dividing by $\Gamma(a \to \gamma\gamma) = \frac{\pi \alpha_{\mathrm{em}}^2 m_a^3}{4}|F_{a\gamma\gamma}(0, 0)|^2$ reproduces the exact Kroll--Wada ratio:
$$
\frac{1}{\Gamma(a \to \gamma\gamma)}\frac{\mathrm{d}\Gamma(a \to \gamma\ell^+\ell^-)}{\mathrm{d}s_{\ell\ell}}
= \frac{2\alpha_{\mathrm{em}}}{3\pi s_{\ell\ell}}
\sqrt{1 - \frac{4 m_\ell^2}{s_{\ell\ell}}}
\left(1 + \frac{2 m_\ell^2}{s_{\ell\ell}}\right)
\left(1 - \frac{s_{\ell\ell}}{m_a^2}\right)^3
\left|\frac{F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)}{F_{a\gamma\gamma}(0, 0)}\right|^2.
$$
*(Note on normalization: the unnormalized transition form factor $F_{a\gamma^*\gamma}$ of `Messerli:2025rnv` carries the factor $1/(4\pi^2 f_a)$ inside $F_{a\gamma^*\gamma}$, so the prefactor of $\mathrm{d}\Gamma/\mathrm{d}s_{\ell\ell}$ is $\frac{\alpha_{\mathrm{em}}^3 m_a^3}{6 s_{\ell\ell}}$, not $\frac{\alpha_{\mathrm{em}}^3 m_a^3}{24\pi^2 s_{\ell\ell}}$.)*

---

# 6. $\eta(p_\eta) \to \pi\pi a(p_a)$ ($\eta \to \pi^0\pi^0 a$ and $\eta \to \pi^+\pi^- a$)

Kinematics: incoming $\eta(p_\eta)$ ($\partial^\mu \eta \to -i p_\eta^\mu$) and outgoing $\pi_1(p_1), \pi_2(p_2), a(p_a)$ ($\partial_\mu a \to +i p_{a,\mu}$, $\partial^\mu \pi_r \to +i p_r^\mu$), with $p_\eta = p_1 + p_2 + p_a$,
$$
s = (p_1 + p_2)^2, \qquad
t = (p_2 + p_a)^2, \qquad
u = (p_1 + p_a)^2, \qquad
s + t + u = m_\eta^2 + m_a^2 + m_1^2 + m_2^2.
$$
Hence $\partial_\mu a\,\partial^\mu\eta \to +p_a\cdot p_\eta = \frac{m_\eta^2 + m_a^2 - s}{2}$ and $\partial_\mu a\,\partial^\mu\pi_r \to -p_a\cdot p_r$ (with $p_a\cdot p_1 = \frac{u - m_1^2 - m_a^2}{2}$, $p_a\cdot p_2 = \frac{t - m_2^2 - m_a^2}{2}$).

- **Exact crossing relation:** Direct functional differentiation of $\mathcal{L}_{\mathrm{LO}}|_{a\Phi^3}$ matches $a \to \eta\pi\pi$ identically under crossing $(p_a, p_\eta) \to (-p_a, -p_\eta)$, which maps $s \to s$ and $t_{a\to\eta\pi\pi} \leftrightarrow u_{\eta\to\pi\pi a}$.
- **LO-ChPT amplitudes in pure matrix-trace form:**
  - **$\eta \to \pi^0\pi^0 a$** (commuting diagonal $\lambda_\eta, \lambda_{\pi^0}$ reduces the non-commuting three-ordering trace to a single term):
    $$
    \mathcal{M}_{\mathrm{LO}}(\eta \to \pi^0\pi^0 a)
    = -\frac{1}{6 f_a f_\pi}\big\langle \big(\lambda_{\pi^0}^2\lambda_\eta + \lambda_{\pi^0}\lambda_\eta\lambda_{\pi^0} + \lambda_\eta\lambda_{\pi^0}^2\big)\{\widehat c_q^P, \chi_0\}\big\rangle
    = -\frac{1}{2 f_a f_\pi}\big\langle \lambda_\eta \lambda_{\pi^0}^2 \{\widehat c_q^P, \chi_0\}\big\rangle.
    $$
  - **$\eta \to \pi^+\pi^- a$** (general non-commuting crossed formula with $(X_1, X_2, X_3) = (\lambda_\eta, \lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger)$, and its diagonal-$\lambda_\eta, \widehat c_q^A$ reduction):
    $$
    \begin{aligned}
    \mathcal{M}_{\mathrm{LO}}(\eta \to \pi^+\pi^- a)
    &= \frac{1}{6 f_a f_\pi}\Big[
      (p_a\cdot p_\eta)\big\langle \widehat c_q^A\big([\lambda_{\pi^+}^\dagger,[\lambda_{\pi^-}^\dagger,\lambda_\eta]] + [\lambda_{\pi^-}^\dagger,[\lambda_{\pi^+}^\dagger,\lambda_\eta]]\big)\big\rangle \\
    &\qquad\qquad
      - (p_a\cdot p_+)\big\langle \widehat c_q^A\big([\lambda_\eta,[\lambda_{\pi^-}^\dagger,\lambda_{\pi^+}^\dagger]] + [\lambda_{\pi^-}^\dagger,[\lambda_\eta,\lambda_{\pi^+}^\dagger]]\big)\big\rangle \\
    &\qquad\qquad
      - (p_a\cdot p_-)\big\langle \widehat c_q^A\big([\lambda_\eta,[\lambda_{\pi^+}^\dagger,\lambda_{\pi^-}^\dagger]] + [\lambda_{\pi^+}^\dagger,[\lambda_\eta,\lambda_{\pi^-}^\dagger]]\big)\big\rangle
    \Big] \\
    &\quad - \frac{1}{12 f_a f_\pi}\sum_{\sigma \in S_3} \big\langle X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)} \{\widehat c_q^P, \chi_0\}\big\rangle \\
    &= \frac{m_a^2 + 3 m_\eta^2 - 3 s}{12 f_a f_\pi}\big\langle [\widehat c_q^A, \lambda_{\pi^+}^\dagger][\lambda_{\pi^-}^\dagger, \lambda_\eta]\big\rangle
    - \frac{1}{12 f_a f_\pi}\sum_{\sigma \in S_3} \big\langle X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)} \{\widehat c_q^P, \chi_0\}\big\rangle.
    \end{aligned}
    $$
- **Exact isospin-limit kinetic cancellation and matrix-level amplitude equality:**
  In the exact isospin limit, $[\lambda_\eta, \lambda_{\pi^\pm}^\dagger] = 0$ eliminates the kinetic term identically and collapses $\sum_{\sigma \in S_3} X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)} = 3\,\lambda_\eta\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\}$. Together with the exact matrix identity $\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\} = 2\,\lambda_{\pi^0}^2$, this gives
  $$
  \big\langle \lambda_\eta \{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\}\{\widehat c_q^P, \chi_0\}\big\rangle
  = 2\big\langle \lambda_\eta \lambda_{\pi^0}^2 \{\widehat c_q^P, \chi_0\}\big\rangle,
  $$
  and therefore
  $$
  \boxed{
  \mathcal{M}_{\mathrm{LO}}(\eta \to \pi^+\pi^- a)\Big|_{\mathrm{iso}}
  = -\frac{1}{4 f_a f_\pi}\big\langle \lambda_\eta \{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\}\{\widehat c_q^P, \chi_0\}\big\rangle
  = -\frac{1}{2 f_a f_\pi}\big\langle \lambda_\eta \lambda_{\pi^0}^2 \{\widehat c_q^P, \chi_0\}\big\rangle
  = \mathcal{M}_{\mathrm{LO}}(\eta \to \pi^0\pi^0 a)\Big|_{\mathrm{iso}},
  }
  $$
  so $\frac{\mathcal{M}_{\mathrm{LO}}(\eta \to \pi^+\pi^- a)}{\mathcal{M}_{\mathrm{LO}}(\eta \to \pi^0\pi^0 a)}\big|_{\mathrm{iso}} = 1$ (giving $\Gamma(\eta \to \pi^+\pi^- a)/\Gamma(\eta \to \pi^0\pi^0 a) \to 2$ in the equal-pion-mass limit from the $1/2!$ identical-$\pi^0$ symmetry factor).
- **WZW, odd-parity RChT, and even-parity $G_V$:** WZW and single-insertion odd-parity RChT vanish identically at tree level ($\epsilon_{\mu\nu\rho\sigma} p_\eta^\mu p_1^\nu p_2^\rho p_a^\sigma = 0$). Crossed even-parity $G_V$ vector exchange vanishes identically for $\eta \to \pi^0\pi^0 a$; for $\eta \to \pi^+\pi^- a$ with diagonal $\lambda_\eta, \widehat c_q^A$, crossing $t \leftrightarrow u$ preserves the $t \leftrightarrow u$-symmetric form
  $$
  \mathcal{M}_{G_V}^{\mathrm{tensor}}(\eta \to \pi^+\pi^- a)
  = \frac{G_V^2\big\langle [\lambda_\eta, \lambda_{\pi^-}^\dagger][\lambda_{\pi^+}^\dagger, \widehat c_q^A]\big\rangle}{4 f_\pi^3 f_a M_{\rho^\pm}^2}\,\Delta_{\rho^\pm}\left[
    \frac{t(u - s) - (m_\eta^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)}{\Delta_{\rho^\pm} - t}
    + \frac{u(t - s) - (m_\eta^2 - m_{\pi^\pm}^2)(m_a^2 - m_{\pi^\pm}^2)}{\Delta_{\rho^\pm} - u}
  \right],
  $$
  which vanishes identically in the isospin limit because $[\lambda_\eta, \lambda_{\pi^\pm}^\dagger] = 0$, and turns on only when both $[\lambda_\eta, \lambda_{\pi^\pm}^\dagger] \neq 0$ and $[\lambda_{\pi^\pm}^\dagger, \widehat c_q^A] \neq 0$.
- **Kinematic regime for no-mixing couplings:** Because $\eta \to \pi\pi a$ requires $m_a < m_\eta - 2 m_\pi \approx 0.27\,\mathrm{GeV}$, the no-mixing couplings $\widehat c_q^A(m_a)$ and $\widehat c_q^P(m_a)$ are evaluated at $m_a^2$ (outside the narrow $m_a \approx m_{\pi^0}$ degeneracy window where finite mixing of [finite-alp-meson-mixing.md](finite-alp-meson-mixing.md) applies).

# Verification

Both invocations execute deterministically:
```text
.venv/bin/python scripts/derive_alp_six_process_amplitudes.py
.venv/bin/python scripts/derive_alp_six_process_amplitudes.py --test -v
```
All 7 unit tests pass (`OK`):
1. `test_1_diphoton_sign_and_kampf_tff_crosscheck`: outgoing vs all-incoming Wick ratio $+4$, split and degenerate $F_{a\gamma\gamma}(0,0)$ identities, $m_a \to 0$ anomaly limit, exact entry-by-entry match of $(C_{\mathrm{UV}}, A_i^{\mathrm{single}}, L_i^{\mathrm{cross}}, B_{ij}^{\mathrm{double}})$ against [`scripts/derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py) for arbitrary $\theta_V$ and split $M_{\rho,\omega,\phi}$, and $\Gamma(a\to\gamma\gamma)$.
2. `test_2_three_pion_lo_odd_and_gv`: odd-parity tree zero, $a \to 3\pi^0$ and $a \to \pi^0\pi^+\pi^-$ LO-ChPT and Jacobi sum, exact on-shell charged-$\rho^\pm$ $G_V$ Proca pole, matching contact, antisymmetric-tensor sum, and $t \leftrightarrow u$ symmetry.
3. `test_3_eta_pipi_isospin_kinetic_cancellation`: exact vanishing of all three kinetic tensors and $G_V$ exchange in $a \to \eta\pi^+\pi^-$ for $[\lambda_\eta, \lambda_{\pi^\pm}^\dagger] = 0$, exact surviving isospin-breaking kinetic piece, and $\mathcal{M}_{\mathrm{LO}}(a\to\eta\pi^+\pi^-) = \mathcal{M}_{\mathrm{LO}}(a\to\eta\pi^0\pi^0)$ in the isospin limit.
4. `test_4_gamma_pipi_lo_zero_and_hypotheses_2_3`: LO-ChPT $\mathcal{O}(a\Phi^2)$ vanishing, $a\to\gamma\pi^0\pi^0$ vanishing, exact WZW cross-check against [`scripts/derive_wzw_alp_photon_two_pseudoscalar.py`](../../../scripts/derive_wzw_alp_photon_two_pseudoscalar.py), and Hypothesis 2/3 contact identity cross-checked against [`scripts/derive_alp_photon_pp_hypotheses_2_3.py`](../../../scripts/derive_alp_photon_pp_hypotheses_2_3.py).
5. `test_5_dalitz_dilepton_tff_brem_ward_and_kroll_wada`: Dalitz prefactor $+e^3/s_{\ell\ell}$, singly virtual $F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)$ match against [`scripts/derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py), $M_{V'}$-softening and $F^{\mathrm{asym}}(s_{\ell\ell}, 0) = 0$ checks, $4\times 4$ Dirac proofs of bremsstrahlung QED Ward identity, derivative--pseudoscalar equivalence, Dalitz--bremsstrahlung interference, and exact Dalitz/Kroll--Wada differential width.
6. `test_6_eta_to_pipi_a_crossing_and_isospin_ratio`: exact crossing symmetry against $a\to\eta\pi\pi$, odd tree zero, isospin-limit kinetic and $G_V$ cancellation, and exact amplitude ratio $\mathcal{M}_{\mathrm{LO}}(\eta\to\pi^+\pi^- a)/\mathcal{M}_{\mathrm{LO}}(\eta\to\pi^0\pi^0 a) = 1$.
7. `test_7_matrix_trace_formulas_match_components`: exact symbolic verification of every pure matrix-trace formula across all six processes—including generic non-commuting $3\times 3$ LO-ChPT double-commutator and $S_3$ traces, single-commutator diagonal simplifications, $U(3)$-completeness contractions for even-parity $G_V$ and odd-parity RChT (Hypotheses 2 and 3, both degenerate $M_i = M_V$ and split $M_\rho, M_\omega, M_\phi, M_{\rho^\pm}$ with arbitrary $\theta_V$ against [`scripts/derive_alp_photon_pp_hypotheses_2_3.py`](../../../scripts/derive_alp_photon_pp_hypotheses_2_3.py)), singly virtual $F_{a\gamma^*\gamma}(s_{\ell\ell}, 0)$ traces, and the exact isospin-limit matrix identity $\{\lambda_{\pi^+}^\dagger, \lambda_{\pi^-}^\dagger\} = 2\lambda_{\pi^0}^2$—against all verified component formulas.
