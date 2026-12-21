---
title: Odd vector-exchange amplitude for a to gamma P_i P_j under Hypotheses 2 and 3
status: derived
created: 2026-12-21
updated: 2026-12-21
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Ecker:1988te, Ecker:1989yg, Kampf:2011ty, Roig:2013baa, Ruiz-Femenia:2003jdx, Wess:1971yu]
provenance: analytical-derivation
---

# Scope, conventions, and inputs

This record derives the tree-level odd-intrinsic-parity vector-exchange amplitude for
$$
a(p_a) \to \gamma(k, \varepsilon_\gamma)\, P_i(p_1)\, P_j(p_2),
$$
where $P_i, P_j$ belong to the lightest $U(3)$ pseudoscalar nonet, under:

- **Hypothesis 2 (`Kampf:2011ty` single-vector + excited-pseudoscalar $P(1300)$ with $U(3)$ chiral-EOM substitution):** retains single-vector $VJP$ ($\mathcal{O}_{12,14,16,17}^V$, charged $\mathcal{O}_{15}^V$, optional double-trace $\mathcal{O}_{13}^V$), two-vector $VVP$ ($\mathcal{O}_{2,3}^{VV}$, optional double-trace $\mathcal{O}_1^{VV}$) with real-photon conversion, and explicit tree-level excited-pseudoscalar $P(1300)$ exchange via $\mathcal{O}_3^{PV}$ and $\mathcal{O}^{VVP}$, with the $U(3)$ chiral-EOM substitution $\chi_- \to -2 i \nabla^\mu u_\mu$ inside $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ ($c_3 = d_2 = 0$).
- **Hypothesis 3 (pure vector-only double-VMD):** the $M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, zero-OZI limit of Hypothesis 2 (retaining $c_4 = M_V \kappa_{15}^V$ for charged channels), anchored to `Ruiz-Femenia:2003jdx` and `Roig:2013baa`.

## Conventions and units

- Natural units ($\hbar = c = 1$), masses and decay constants in $\mathrm{GeV}$, metric $g_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$, canonical Levi-Civita orientation $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$) (`Bauer:2020jbp`; [levi-civita-convention.md](../../rcht/odd-parity/levi-civita-convention.md)).
- Kinematics: $p_a = k + p_1 + p_2$, $k^2 = 0$, $p_1^2 = m_1^2$, $p_2^2 = m_2^2$, $p_a^2 = m_a^2$, and
  $$
  s = (p_1 + p_2)^2, \qquad t = (k + p_2)^2, \qquad u = (k + p_1)^2.
  $$
- Lorentz amplitude normalization (matching [alp-photon-pp-amplitude.md](alp-photon-pp-amplitude.md) and [wzw-alp-photon-pp-amplitude.md](wzw-alp-photon-pp-amplitude.md)):
  $$
  \mathcal{M}\!\left(a(p_a) \to \gamma(k,\varepsilon_\gamma)\, P_i(p_1)\, P_j(p_2)\right)
  = \epsilon_{\mu\nu\rho\sigma}\,\varepsilon_\gamma^\mu\, p_1^\nu\, p_2^\rho\, k^\sigma\,\mathcal{A}_{\gamma P_i P_j}.
  $$
- Pseudoscalar nonet and no-mixing ALP couplings in `Alda:2026nrd`'s normalization ([appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md)):
  $$
  \Phi = \sum_k \lambda_k P_k, \qquad
  \operatorname{tr}(\lambda_k \lambda_l) = 2\delta_{kl}, \qquad
  u = \exp\!\left(\frac{i\Phi}{2 f_\pi}\right), \qquad
  f_\pi = 0.093\,\mathrm{GeV},
  $$
  $$
  \widehat c_q^A = -\mathbb{M}_a^{-1}(C), \qquad
  \widehat c_q^P = -c_q^{AP} + \widehat c_q^A, \qquad
  \chi_0 = 2 B_0 m_q, \qquad
  Q = \operatorname{diag}\!\left(\frac{2}{3}, -\frac{1}{3}, -\frac{1}{3}\right),
  $$
  assuming electromagnetically compatible ALP sources $[Q, \widehat c_q^A] = [Q, \widehat c_q^P] = 0$. At linear order in fields,
  $$
  u_\mu = -\frac{\partial_\mu \Phi}{f_\pi} + \frac{2}{f_a}\widehat c_q^A\,\partial_\mu a + \mathcal{O}(\text{fields}^2), \qquad
  i\chi_- = +\frac{1}{f_\pi}\{\Phi, \chi_0\} - \frac{2 a}{f_a}\{\widehat c_q^P, \chi_0\} + \mathcal{O}(\text{fields}^2).
  $$
- Vector nonet: complete orthonormal Hermitian basis $\{T_R\}_{R=1}^9$ with $\operatorname{tr}(T_R T_{R'}) = \delta_{RR'}$ (`Ecker:1988te`; `Ecker:1989yg`), with neutral diagonal states $T_\rho = \operatorname{diag}(1,-1,0)/\sqrt{2}$, $T_\omega = \cos\theta_V T_{\omega_I} - \sin\theta_V T_{\phi_I}$, $T_\phi = \sin\theta_V T_{\omega_I} + \cos\theta_V T_{\phi_I}$ ($T_{\omega_I} = \operatorname{diag}(1,1,0)/\sqrt{2}$, $T_{\phi_I} = \operatorname{diag}(0,0,1)$) and six Hermitian charged/neutral-kaon vector components for $\rho^\pm, K^{*\pm}, K^{*0}/\bar K^{*0}$.
- Real-photon vector conversion matrix ([rcht-photon-vector-diagonalization.md](../../rcht/foundations/rcht-photon-vector-diagonalization.md)):
  $$
  \mathcal{W}_\gamma(0) = \sum_{V \in \{\rho, \omega, \phi\}} \frac{R_V}{M_V^2}\, T_V, \qquad
  R_V = F_V \operatorname{tr}(T_V Q),
  $$
  which reduces in the degenerate vector-mass limit $M_\rho = M_\omega = M_\phi = M_V$ (for arbitrary $\theta_V$) to $\mathcal{W}_\gamma(0) = \frac{F_V}{M_V^2} Q$, and for split masses at ideal mixing $\theta_V = 0$ to
  $$
  \mathcal{W}_\gamma(0)\Big|_{\theta_V = 0}
  = F_V \operatorname{diag}\!\left(
    \frac{1}{2 M_\rho^2} + \frac{1}{6 M_\omega^2},\;
    -\frac{1}{2 M_\rho^2} + \frac{1}{6 M_\omega^2},\;
    -\frac{1}{3 M_\phi^2}
  \right).
  $$

## Inputs and provenance

- Odd-parity operator basis, canonical orientation conversion $\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$, and short-distance constraints (`Kampf:2011ty` Eqs. (35), (54), (74)): [conventions-and-odd-basis.md](../../extracts/Kampf:2011ty/conventions-and-odd-basis.md), [short-distance-constraints-and-couplings.md](../../extracts/Kampf:2011ty/short-distance-constraints-and-couplings.md), and [alp-kampf-tff-mapping.md](../lepton-pair/alp-kampf-tff-mapping.md) [@Kampf:2011ty; @Ruiz-Femenia:2003jdx; @Roig:2013baa].
- Doubly virtual ALP TFF summary in `Alda:2026nrd` notation: [alp-doubly-virtual-tff-physics-summary.md](../lepton-pair/alp-doubly-virtual-tff-physics-summary.md).
- Existing $a \to \gamma PP$ vector-exchange structure, WZW local contact, and neutral-kaon projections: [alp-photon-pp-amplitude.md](alp-photon-pp-amplitude.md), [wzw-alp-photon-pp-amplitude.md](wzw-alp-photon-pp-amplitude.md), [wzw-gamma3pi-contribution.md](../../rcht/odd-parity/wzw-gamma3pi-contribution.md), and [odd-photon-neutral-kaon-selection-rules.md](odd-photon-neutral-kaon-selection-rules.md) [@Wess:1971yu; @Alda:2026nrd].
- Basis comparison and excited-pseudoscalar compatibility: [anomalous-rcht-bases-and-double-trace.md](../../extracts/Roig:2013baa/anomalous-rcht-bases-and-double-trace.md) and [tff-correlator-compatibility.md](../../extracts/Roig:2013baa/tff-correlator-compatibility.md) [@Roig:2013baa; @Ruiz-Femenia:2003jdx].

# Method and executable derivation

The complete symbolic derivation is executed deterministically by SymPy in [`scripts/derive_alp_photon_pp_hypotheses_2_3.py`](../../../scripts/derive_alp_photon_pp_hypotheses_2_3.py):

```text
.venv/bin/python scripts/derive_alp_photon_pp_hypotheses_2_3.py
.venv/bin/python scripts/derive_alp_photon_pp_hypotheses_2_3.py --test -v
```

1. **First-principles three-channel sign derivation:** Invert the $6\times 6$ antisymmetric-tensor Hessian of $\mathcal{L}_{\mathrm{kin}}(V) + \mathcal{L}_{\mathrm{even}}(V)$ on the exact $VPP$ and $VPa$ currents and on the real-photon current, verify the pion electromagnetic form factor $F_V^\pi(s) = 1 + \frac{F_V G_V}{f_\pi^2}\frac{s}{M_\rho^2 - s}$, and contract all retained odd operators over all 24 permutations of $(\mu,\nu,\alpha,\beta)$ for generic four-momenta $p_a = k + p_1 + p_2$ ($k^2 = 0$).
2. **Radiative odd vertex construction:** Assemble $\mathcal{H}_R(a; s)$ and $\mathcal{H}_R(P_k; r^2)$ under `Kampf:2011ty` Eq. (35), Eqs. (54) and (74) (in canonical $\epsilon^{0123} = +1$), the $U(3)$ chiral-EOM substitution in $\mathcal{O}_{14}^V, \mathcal{O}_2^{VV}$, explicit tree-level $P(1300)$ exchange via $\mathcal{O}_3^{PV}$ and $\mathcal{O}^{VVP}$, optional OZI double-trace operators $\mathcal{O}_{13}^V, \mathcal{O}_1^{VV}, d_{m0}$, and charged $\mathcal{O}_{15}^V$ ($c_4 = M_V\kappa_{15}^V$).
3. **Partial-fraction decomposition and WZW contact comparison:** Apply $\frac{r^2}{r^2 - M_R^2} = 1 + \frac{M_R^2}{r^2 - M_R^2}$ to separate local contact and strict pole terms, prove the general non-commuting matrix trace identity linking the contact sum to the six-term WZW alternating trace, and evaluate all flavour-conserving and flavour-violating channels.

# First-principles three-channel amplitude and sign audit

Solving the $6\times 6$ antisymmetric-tensor equations of motion from $\mathcal{L}_{\mathrm{kin}}(V) + \frac{F_V}{2\sqrt{2}}\langle V_{\mu\nu} f_+^{\mu\nu}\rangle + \frac{i G_V}{2\sqrt{2}}\langle V_{\mu\nu}[u^\mu, u^\nu]\rangle$ and contracting with $\mathcal{L}_{\mathrm{odd}}$ yields the exact three-channel vector-exchange amplitude
$$
\boxed{
\mathcal{A}_{\gamma P_i P_j}
= \sum_{T_R}\left[
  +\frac{G_V\,\mathcal{H}_R(a; s)\operatorname{tr}\!\big(T_R[\lambda_i^\dagger, \lambda_j^\dagger]\big)}{\sqrt{2}\, f_\pi^2 (s - M_R^2 + i0)}
  + \frac{\sqrt{2}\, G_V\,\mathcal{H}_R(P_j; t)\operatorname{tr}\!\big(T_R[\lambda_i^\dagger, \widehat c_q^A]\big)}{f_\pi f_a (t - M_R^2 + i0)}
  - \frac{\sqrt{2}\, G_V\,\mathcal{H}_R(P_i; u)\operatorname{tr}\!\big(T_R[\lambda_j^\dagger, \widehat c_q^A]\big)}{f_\pi f_a (u - M_R^2 + i0)}
\right].
}
$$

**Sign alignment with [alp-photon-pp-amplitude.md](alp-photon-pp-amplitude.md) and [`scripts/derive_alp_photon_two_pseudoscalar.py`](../../../scripts/derive_alp_photon_two_pseudoscalar.py):**
Following the first-principles sign audit below, [`scripts/derive_alp_photon_two_pseudoscalar.py`](../../../scripts/derive_alp_photon_two_pseudoscalar.py) and [alp-photon-pp-amplitude.md](alp-photon-pp-amplitude.md) have been corrected from the earlier $(-, +, -)$ prefactor convention to the confirmed $(+, +, -)$ signs ($+G_V/(\sqrt{2} f_\pi^2)$ in the $s$-channel). All three radiative vertices $\mathcal{H}_R(a; s)$, $\mathcal{H}_R(P_j; t)$, $\mathcal{H}_R(P_i; u)$ and all three exchange amplitudes ($s, t, u$) now match [`scripts/derive_alp_photon_two_pseudoscalar.py`](../../../scripts/derive_alp_photon_two_pseudoscalar.py) identically in the vector-only limit ($M_P \to \infty$, OZI $= 0$). Because the incoming ALP carries $\partial_\mu a \to -i p_{a,\mu}$ while outgoing mesons carry $\partial_\mu P_k^\dagger \to +i p_{k,\mu}$, all three even-vertex currents $[u_\mu, u_\nu]$ carry the same negative sign ($-\frac{1}{f_\pi^2}[\lambda_i^\dagger,\lambda_j^\dagger](p_1\wedge p_2)$, $-\frac{2}{f_\pi f_a}[\lambda_i^\dagger, \widehat c_q^A](p_1\wedge p_a)$, $-\frac{2}{f_\pi f_a}[\lambda_j^\dagger, \widehat c_q^A](p_2\wedge p_a)$), and $p_1 \wedge p_a = p_1 \wedge p_2 + p_1 \wedge k$ gives the same Levi-Civita contraction against $F_\gamma \propto k \wedge \varepsilon_\gamma$ in the $s$- and $t$-channels. Five independent checks verify the $(+, +, -)$ signs:
1. Direct $6\times 6$ tensor propagator + 24-permutation Levi-Civita contraction of $\mathcal{L}_{\mathrm{even}} + \mathcal{L}_{\mathrm{odd}}$.
2. Exact pion electromagnetic form factor $F_V^\pi(s) = 1 + \frac{F_V G_V}{f_\pi^2}\frac{s}{M_\rho^2 - s} \to \frac{M_\rho^2}{M_\rho^2 - s}$ at $F_V G_V = f_\pi^2$.
3. Exact $s \leftrightarrow t \leftrightarrow u$ crossing symmetry of chiral-limit $\pi^0 \to \gamma\pi^+\pi^-$ ($\gamma \to 3\pi$), giving $\mathcal{A}_{\mathrm{WZW}}\!\left[1 + \frac{G_V}{F_V}\left(\frac{s}{M_V^2 - s} + \frac{t}{M_V^2 - t} + \frac{u}{M_V^2 - u}\right)\right]$ (which the $(-, +, -)$ sign violates by giving $-s/(M_V^2-s) + t/(M_V^2-t) + u/(M_V^2-u)$).
4. Constructive $\rho$-meson enhancement of chiral-limit $\eta_8 \to \gamma\pi^+\pi^-$ below $M_\rho$, giving $\mathcal{A}_{\mathrm{WZW}}\!\left(1 + \frac{3 G_V}{F_V}\frac{s}{M_\rho^2 - s}\right)$ (equal to $1 + \frac{3}{2}\frac{s}{M_\rho^2 - s}$ at $G_V/F_V = 1/2$).
5. The universal local contact identity $\mathcal{A}_{\gamma P_i P_j}^{\mathrm{contact}}\big|_{M_i=M_V,\,\delta_{\mathrm{BL}}=0} = -\frac{3 G_V}{F_V}\,\mathcal{A}_{\mathrm{WZW}}$ across every nonet channel (including exact cancellation in $K^+\pi^-$ where $\mathcal{A}_{\mathrm{WZW}} = 0$).

# Radiative odd vertices $\mathcal{H}_R(a; s)$ and $\mathcal{H}_R(P_k; r^2)$

## Hypothesis 2 (`Kampf:2011ty` + $U(3)$ EOM + $P(1300)$)

With the canonical `Kampf:2011ty` short-distance relations (`Kampf:2011ty` Eqs. (35), (54), (74) converted via $\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$) and $U(3)$ chiral-EOM substitution in $\mathcal{O}_{14}^V, \mathcal{O}_2^{VV}$ (equivalently $c_3 = d_2 = 0$, $c_1 - c_2 + c_5 = c_1 + c_2 - c_5 = 0$, $c_5 - c_6 = -\frac{N_C M_V}{64\sqrt{2}\pi^2 F_V}$, $d_3 = \frac{N_C M_V^2}{64\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{8 F_V^2}$, $d_1 = \frac{N_C M_V^2}{64\pi^2 F_V^2} - \frac{f_\pi^2(1-\delta_{\mathrm{BL}})}{8 F_V^2}$, $c_4 = M_V\kappa_{15}^V$), the exact radiative vertex for general split vector masses $(M_\rho, M_\omega, M_\phi)$ is:

### $s$-channel ALP vertex $\mathcal{H}_R^{(2)}(a; s)$

$$
\boxed{\begin{aligned}
\mathcal{H}_R^{(2)}(a; s)
&= \frac{\sqrt{2}\, e}{f_a}\Bigg\{
  \frac{N_C s}{16\pi^2 F_V}\operatorname{tr}\!\big(\{T_R, Q\}\widehat c_q^A\big)
  + \left[\left(\frac{N_C M_V^2}{16\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V^2}\right) s - \frac{f_\pi^2 m_a^2}{2 F_V^2}\right]\operatorname{tr}\!\big(\{T_R, \mathcal{W}_\gamma(0)\}\widehat c_q^A\big) \\
&\qquad
  - \frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_a^2)}\operatorname{tr}\!\big(\{T_R, Q\}\{\widehat c_q^P, \chi_0\}\big)
  + \frac{f_\pi^2 M_V^2(1 + \delta_A)}{2 F_V^2 (M_P^2 - m_a^2)}\operatorname{tr}\!\big(\{T_R, \mathcal{W}_\gamma(0)\}\{\widehat c_q^P, \chi_0\}\big) \\
&\qquad
  - \operatorname{tr}\!\big(\{\widehat c_q^P, \chi_0\}\big)\Bigg[
    \left(8\sqrt{2}\,\kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{6 F_V (M_P^2 - m_a^2)}\right)\operatorname{tr}(T_R Q) \\
&\qquad\qquad\qquad\qquad\quad
    - \left(16\,\kappa_1^{VV} + \frac{d_{m0}}{d_m}\frac{f_\pi^2 M_V^2(1 + \delta_A)}{3 F_V^2 (M_P^2 - m_a^2)}\right)\operatorname{tr}\!\big(T_R \mathcal{W}_\gamma(0)\big)
  \Bigg]
\Bigg\}.
\end{aligned}}
$$

In the degenerate vector-mass limit $M_\rho = M_\omega = M_\phi = M_V$ ($\mathcal{W}_\gamma(0) = \frac{F_V}{M_V^2} Q$), this simplifies to:
$$
\boxed{\begin{aligned}
\mathcal{H}_R^{(2,\mathrm{deg})}(a; s)
&= \frac{\sqrt{2}\, e}{f_a}\Bigg\{
  \left[\left(\frac{N_C}{8\pi^2 F_V} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V M_V^2}\right) s - \frac{f_\pi^2 m_a^2}{2 F_V M_V^2}\right]\operatorname{tr}\!\big(\{T_R, Q\}\widehat c_q^A\big) \\
&\qquad
  + \frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_a^2)}\operatorname{tr}\!\big(\{T_R, Q\}\{\widehat c_q^P, \chi_0\}\big) \\
&\qquad
  + \operatorname{tr}(T_R Q)\operatorname{tr}\!\big(\{\widehat c_q^P, \chi_0\}\big)\left[
    16\frac{F_V}{M_V^2}\kappa_1^{VV} - 8\sqrt{2}\,\kappa_{13}^V
    + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{6 F_V (M_P^2 - m_a^2)}
  \right]
\Bigg\}.
\end{aligned}}
$$

### $t, u$-channel pseudoscalar vertex $\mathcal{H}_R^{(2)}(P_k; r^2)$ ($r^2 = t$ or $u$)

$$
\boxed{\begin{aligned}
\mathcal{H}_R^{(2)}(P_k; r^2)
&= -\frac{e}{\sqrt{2}\, f_\pi}\Bigg\{
  \frac{N_C r^2}{16\pi^2 F_V}\operatorname{tr}\!\big(\{T_R, Q\}\lambda_k^\dagger\big)
  + \left[\left(\frac{N_C M_V^2}{16\pi^2 F_V^2} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V^2}\right) r^2 - \frac{f_\pi^2 m_k^2}{2 F_V^2}\right]\operatorname{tr}\!\big(\{T_R, \mathcal{W}_\gamma(0)\}\lambda_k^\dagger\big) \\
&\qquad
  - \frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_k^2)}\operatorname{tr}\!\big(\{T_R, Q\}\{\lambda_k^\dagger, \chi_0\}\big)
  + \frac{f_\pi^2 M_V^2(1 + \delta_A)}{2 F_V^2 (M_P^2 - m_k^2)}\operatorname{tr}\!\big(\{T_R, \mathcal{W}_\gamma(0)\}\{\lambda_k^\dagger, \chi_0\}\big) \\
&\qquad
  - \operatorname{tr}\!\big(\{\lambda_k^\dagger, \chi_0\}\big)\Bigg[
    \left(8\sqrt{2}\,\kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{6 F_V (M_P^2 - m_k^2)}\right)\operatorname{tr}(T_R Q) \\
&\qquad\qquad\qquad\qquad\quad
    - \left(16\,\kappa_1^{VV} + \frac{d_{m0}}{d_m}\frac{f_\pi^2 M_V^2(1 + \delta_A)}{3 F_V^2 (M_P^2 - m_k^2)}\right)\operatorname{tr}\!\big(T_R \mathcal{W}_\gamma(0)\big)
  \Bigg]
\Bigg\} \\
&\quad - \frac{8 e c_4}{f_\pi M_V}\operatorname{tr}\!\big(T_R[[\lambda_k^\dagger, Q], \chi_0]\big).
\end{aligned}}
$$
In the degenerate limit $M_\rho = M_\omega = M_\phi = M_V$:
$$
\begin{aligned}
\mathcal{H}_R^{(2,\mathrm{deg})}(P_k; r^2)
&= -\frac{e}{\sqrt{2}\, f_\pi}\Bigg\{
  \left[\left(\frac{N_C}{8\pi^2 F_V} + \frac{f_\pi^2 \delta_{\mathrm{BL}}}{2 F_V M_V^2}\right) r^2 - \frac{f_\pi^2 m_k^2}{2 F_V M_V^2}\right]\operatorname{tr}\!\big(\{T_R, Q\}\lambda_k^\dagger\big) \\
&\qquad
  + \frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{4 F_V (M_P^2 - m_k^2)}\operatorname{tr}\!\big(\{T_R, Q\}\{\lambda_k^\dagger, \chi_0\}\big) \\
&\qquad
  + \operatorname{tr}(T_R Q)\operatorname{tr}\!\big(\{\lambda_k^\dagger, \chi_0\}\big)\left[
    16\frac{F_V}{M_V^2}\kappa_1^{VV} - 8\sqrt{2}\,\kappa_{13}^V
    + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{6 F_V (M_P^2 - m_k^2)}
  \right]
\Bigg\} \\
&\quad - \frac{8 e c_4}{f_\pi M_V}\operatorname{tr}\!\big(T_R[[\lambda_k^\dagger, Q], \chi_0]\big).
\end{aligned}
$$
For any off-diagonal pseudoscalar ($\pi^\pm, K^\pm, K^0, \bar K^0$), $\operatorname{tr}(\{\lambda_k^\dagger, \chi_0\}) = 0$, so all double-trace terms ($\kappa_{13}^V, \kappa_1^{VV}, d_{m0}$) vanish identically in $\mathcal{H}_R^{(2)}(P_k; r^2)$.

### Key finding on excited-$P(1300)$ non-cancellation in $\mathcal{H}_R(X; r^2)$ and exact TFF relation

At $M_\rho = M_\omega = M_\phi = M_V$ and zero OZI couplings, the $\mathcal{O}_3^{PV}$ and $\mathcal{O}^{VVP}$ excited-$P(1300)$ contributions in $\mathcal{H}_R^{(2,\mathrm{deg})}(X; r^2)$ do **not** cancel at $\delta_A = \delta_{\mathrm{BL}}$: instead they combine into the factor
$$
1 + 2\delta_A - \delta_{\mathrm{BL}},
$$
which equals $+1$ at $\delta_A = \delta_{\mathrm{BL}} = 0$ and vanishes only at $2\delta_A - \delta_{\mathrm{BL}} = -1$. The reason is structural:
- In the real diphoton amplitude $F_{a\gamma\gamma}(0, 0)$, there are **two** $\mathcal{O}_3^{PV}$ single-vector diagrams (one for each photon leg) cancelling **one** $\mathcal{O}^{VVP}$ double-vector diagram, yielding $\delta_A - \delta_{\mathrm{BL}}$ ([alp-kampf-tff-mapping.md](../lepton-pair/alp-kampf-tff-mapping.md)).
- In the radiative vertex $X \to T_R^*(r)\gamma(k)$, only **one** photon leg exists, giving one $\mathcal{O}_3^{PV}$ insertion ($-\frac{1+\delta_{\mathrm{BL}}}{2}$) against the full $\mathcal{O}^{VVP}$ conversion ($+(1 + \delta_A)$), whose sum is $+\frac{1 + 2\delta_A - \delta_{\mathrm{BL}}}{2}$.

Correspondingly, the exact identity relating $\mathcal{H}_R^{(2)}(a; s)$ to the singly virtual transition form factor $F_{a\gamma^*\gamma}(s, 0)$ of [alp-kampf-tff-mapping.md](../lepton-pair/alp-kampf-tff-mapping.md) for all $m_a$, all diagonal $\widehat c_q^A, \widehat c_q^P$, degenerate or split $M_{\rho,\omega,\phi}$, arbitrary $\theta_V$, and arbitrary $\delta_{\mathrm{BL}}, \delta_A, \kappa_{13}^V, \kappa_1^{VV}, d_{m0}$ is
$$
\begin{aligned}
F_{a\gamma^*\gamma}(s, 0)
&= \frac{\widehat c_\gamma}{4\pi^2 f_a}
  - \frac{\sqrt{2}}{e}\sum_{R \in \{\rho,\omega,\phi\}} \frac{R_R}{M_R^2 - s}\,\mathcal{H}_R^{(2)}(a; s) \\
&\quad + \frac{2}{f_a}\sum_{V \in \{\rho,\omega,\phi\}} \frac{R_V}{M_V^2}\left[
  \frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{2 F_V(M_P^2 - m_a^2)}\operatorname{tr}\!\big(T_V Q \{\widehat c_q^P, \chi_0\}\big)
  + \operatorname{tr}(T_V Q)\operatorname{tr}\!\big(\{\widehat c_q^P, \chi_0\}\big)\left(
    8\sqrt{2}\,\kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + \delta_{\mathrm{BL}})}{6 F_V(M_P^2 - m_a^2)}
  \right)
\right],
\end{aligned}
$$
where the $s$-independent second line is the direct virtual-photon $\gamma^*(s)$ coupling from $\mathcal{O}_3^{PV}$ and $\mathcal{O}_{13}^V$ with real-photon conversion on the second leg (which has no $1/(M_R^2 - s)$ vector pole and vanishes identically in Hypothesis 3).

## Hypothesis 3 (Pure vector-only double-VMD: $M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, OZI $= 0$)

Taking $M_P \to \infty$, $\delta_{\mathrm{BL}} = 0$, and $\kappa_{13}^V = \kappa_1^{VV} = d_{m0} = 0$ removes all excited-$P(1300)$ and double-trace terms, leaving:

- **Split vector masses $(M_\rho, M_\omega, M_\phi)$:**
  $$
  \boxed{\begin{aligned}
  \mathcal{H}_R^{(3)}(a; s)
  &= \frac{\sqrt{2}\, e}{f_a}\left\{
    \frac{N_C s}{16\pi^2 F_V}\operatorname{tr}\!\big(\{T_R, Q\}\widehat c_q^A\big)
    + \left(\frac{N_C M_V^2}{16\pi^2 F_V^2} s - \frac{f_\pi^2 m_a^2}{2 F_V^2}\right)\operatorname{tr}\!\big(\{T_R, \mathcal{W}_\gamma(0)\}\widehat c_q^A\big)
  \right\}, \\
  \mathcal{H}_R^{(3)}(P_k; r^2)
  &= -\frac{e}{\sqrt{2}\, f_\pi}\left\{
    \frac{N_C r^2}{16\pi^2 F_V}\operatorname{tr}\!\big(\{T_R, Q\}\lambda_k^\dagger\big)
    + \left(\frac{N_C M_V^2}{16\pi^2 F_V^2} r^2 - \frac{f_\pi^2 m_k^2}{2 F_V^2}\right)\operatorname{tr}\!\big(\{T_R, \mathcal{W}_\gamma(0)\}\lambda_k^\dagger\big)
  \right\} \\
  &\quad - \frac{8 e c_4}{f_\pi M_V}\operatorname{tr}\!\big(T_R[[\lambda_k^\dagger, Q], \chi_0]\big).
  \end{aligned}}
  $$

- **Degenerate vector masses $M_\rho = M_\omega = M_\phi = M_V$:**
  $$
  \boxed{\begin{aligned}
  \mathcal{H}_R^{(3,\mathrm{deg})}(a; s)
  &= \frac{\sqrt{2}\, e}{f_a F_V}\left(\frac{N_C}{8\pi^2} s - \frac{f_\pi^2 m_a^2}{2 M_V^2}\right)\operatorname{tr}\!\big(\{T_R, Q\}\widehat c_q^A\big), \\
  \mathcal{H}_R^{(3,\mathrm{deg})}(P_k; r^2)
  &= -\frac{e}{\sqrt{2}\, f_\pi F_V}\left(\frac{N_C}{8\pi^2} r^2 - \frac{f_\pi^2 m_k^2}{2 M_V^2}\right)\operatorname{tr}\!\big(\{T_R, Q\}\lambda_k^\dagger\big)
  - \frac{8 e c_4}{f_\pi M_V}\operatorname{tr}\!\big(T_R[[\lambda_k^\dagger, Q], \chi_0]\big).
  \end{aligned}}
  $$

*(Remark on the vector-only LMD limit of `Ruiz-Femenia:2003jdx`: setting $\kappa_3^{PV} = 0$, i.e. $\delta_{\mathrm{BL}} = -1$ and $M_P \to \infty$, replaces $\frac{N_C}{8\pi^2} r^2 \to \left(\frac{N_C}{8\pi^2} - \frac{f_\pi^2}{2 M_V^2}\right) r^2$ in $\mathcal{H}_R^{(3,\mathrm{deg})}$.)*

# Partial-fraction separation and comparison with $\mathcal{A}_{\mathrm{WZW}}$

Using $\frac{r^2}{r^2 - M_R^2} = 1 + \frac{M_R^2}{r^2 - M_R^2}$, every channel decomposes uniquely into a momentum-independent **local contact part** and a **strict pole part**:
$$
\mathcal{A}_{\gamma P_i P_j}(s, t, u)
= \mathcal{A}_{\gamma P_i P_j}^{\mathrm{contact}}
+ \sum_{T_R}\left[
  \frac{\mathcal{R}_{s,R}}{s - M_R^2 + i0}
  + \frac{\mathcal{R}_{t,R}}{t - M_R^2 + i0}
  + \frac{\mathcal{R}_{u,R}}{u - M_R^2 + i0}
\right].
$$

In the degenerate vector-mass limit $M_\rho = M_\omega = M_\phi = M_V$, summing over the complete orthonormal vector nonet ($\sum_{T_R} \operatorname{tr}(T_R A)\operatorname{tr}(T_R B) = \operatorname{tr}(A B)$) produces the universal non-commuting trace identity (proved symbolically for arbitrary $3\times 3$ matrices):
$$
\operatorname{tr}\!\big(\{Q, \widehat c_q^A\}[\lambda_i^\dagger, \lambda_j^\dagger]\big)
- \operatorname{tr}\!\big(\{Q, \lambda_j^\dagger\}[\lambda_i^\dagger, \widehat c_q^A]\big)
+ \operatorname{tr}\!\big(\{Q, \lambda_i^\dagger\}[\lambda_j^\dagger, \widehat c_q^A]\big)
= 2\,\mathfrak{F}\!\left(Q;\, \widehat c_q^A, \lambda_i^\dagger, \lambda_j^\dagger\right),
$$
where $\mathfrak{F}(Q; A, B, C) = \sum_{\sigma \in S_3} \operatorname{sgn}(\sigma)\operatorname{tr}(Q X_{\sigma(1)} X_{\sigma(2)} X_{\sigma(3)})$ is the six-term alternating WZW trace of [wzw-alp-photon-pp-amplitude.md](wzw-alp-photon-pp-amplitude.md). Comparing against $\mathcal{A}_{\mathrm{WZW}} = -\frac{N_C e}{12\pi^2 f_a f_\pi^2}\,\mathfrak{F}(Q; \widehat c_q^A, \lambda_i^\dagger, \lambda_j^\dagger)$ (using the matched canonical WZW orientation $-1$ of [wzw-gamma3pi-contribution.md](../../rcht/odd-parity/wzw-gamma3pi-contribution.md) and $\widehat c_q^A = -\mathbb{M}_a^{-1}(C)$) gives, for **every** nonet pair $(P_i, P_j)$:
$$
\boxed{
\mathcal{A}_{\gamma P_i P_j}^{\mathrm{contact}}\Big|_{M_\rho = M_\omega = M_\phi = M_V}
= -\frac{3 G_V}{F_V}\left(1 + \frac{4\pi^2 f_\pi^2 \delta_{\mathrm{BL}}}{N_C M_V^2}\right)\mathcal{A}_{\mathrm{WZW}}.
}
$$
In Hypothesis 3 ($\delta_{\mathrm{BL}} = 0$) and in Hypothesis 2 at exact Brodsky--Lepage ($\delta_{\mathrm{BL}} = 0$):
- $\mathcal{A}_{\gamma P_i P_j}^{\mathrm{contact}} = -\frac{3 G_V}{F_V}\,\mathcal{A}_{\mathrm{WZW}}$, independent of $M_P$, $\delta_A$, $c_4$, and all OZI couplings.
- In the KSFR / vector-dominance relation $F_V G_V = f_\pi^2$ with $F_V = \sqrt{2}\, f_\pi$ ($G_V / F_V = 1/2$), the combined local contact term is $\mathcal{A}_{\mathrm{WZW}} + \mathcal{A}_{\gamma P_i P_j}^{\mathrm{contact}} = -\frac{1}{2}\,\mathcal{A}_{\mathrm{WZW}}$ (complete contact cancellation $\mathcal{A}_{\mathrm{WZW}} + \mathcal{A}^{\mathrm{contact}} = 0$ requires $G_V / F_V = 1/3$, matching the known hidden-local-symmetry / `Ruiz-Femenia:2003jdx` mismatch between $\gamma\to 3\pi$ complete VMD and KSFR without $VPPP$ operators).
- When $M_\rho, M_\omega, M_\phi$ are split, $\mathcal{A}_{\gamma P_i P_j}^{\mathrm{contact}}$ receives explicit $\mathcal{O}(M_V^2/M_i^2 - 1)$ $SU(3)$-breaking shifts displayed per channel below.

# Explicit channel-by-channel amplitudes

## Vanishing neutral non-kaon channels and neutral-kaon selection rules

For diagonal flavour-conserving ALP couplings $\widehat c_q^A = \operatorname{diag}((\widehat c_q^A)_{uu}, (\widehat c_q^A)_{dd}, (\widehat c_q^A)_{ss})$ and $\widehat c_q^P = \operatorname{diag}((\widehat c_q^P)_{uu}, (\widehat c_q^P)_{dd}, (\widehat c_q^P)_{ss})$:
- **All six neutral non-kaon channels** ($\pi^0\pi^0$, $\pi^0\eta$, $\pi^0\eta'$, $\eta\eta$, $\eta\eta'$, $\eta'\eta'$) vanish identically ($\mathcal{A}_{\gamma P_i P_j} \equiv 0$, $\mathcal{A}_{\mathrm{WZW}} \equiv 0$) for arbitrary $\eta$--$\eta'$ mixing angle $\theta_\eta$, because every commutator $[\lambda_i^\dagger, \lambda_j^\dagger] = [\lambda_i^\dagger, \widehat c_q^A] = [\lambda_j^\dagger, \widehat c_q^A] = 0$.
- **Neutral kaon channels** (for equal $m_{K^0}$ and arbitrary complex CP-violation parameters $p, q$ in $|K_{S,L}\rangle = p|K^0\rangle \pm q|\bar K^0\rangle$, matching [odd-photon-neutral-kaon-selection-rules.md](odd-photon-neutral-kaon-selection-rules.md)):
  $$
  \mathcal{A}_{\gamma K^0 K^0} = \mathcal{A}_{\gamma \bar K^0 \bar K^0} = 0, \qquad
  \mathcal{A}_{\gamma \bar K^0 K^0}(s, t, u) = -\mathcal{A}_{\gamma K^0 \bar K^0}(s, t, u),
  $$
  hence $\mathcal{A}_{\gamma K_S K_S} = \mathcal{A}_{\gamma K_L K_L} = 0$ identically, while $\mathcal{A}_{\gamma K_L K_S} = 2 p^* q^* \mathcal{A}_{\gamma K^0 \bar K^0}$.

## Flavour-conserving channels in Hypothesis 3 (degenerate $M_i = M_V$)

Write $\mathcal{A}_{\gamma P_i P_j} = \mathcal{A}^{\mathrm{contact}} + \frac{\mathcal{R}_s}{s - M_V^2} + \frac{\mathcal{R}_t}{t - M_V^2} + \frac{\mathcal{R}_u}{u - M_V^2}$ (for all three channels $\mathcal{R}_u = \mathcal{R}_t$):

| Channel | $\mathcal{A}_{\mathrm{WZW}}$ | $\mathcal{A}^{\mathrm{contact}}$ | $\mathcal{R}_s$ | $\mathcal{R}_t = \mathcal{R}_u$ |
|---|---|---|---|---|
| $\pi^+\pi^-$ | $\dfrac{N_C e}{6\pi^2 f_\pi^2 f_a}(\widehat c_q^A)_{uu}$ | $-\dfrac{3 G_V}{F_V}\mathcal{A}_{\mathrm{WZW}}$ | $-\dfrac{G_V e \big(2(\widehat c_q^A)_{uu}+(\widehat c_q^A)_{dd}\big)(N_C M_V^4 - 4\pi^2 f_\pi^2 m_a^2)}{6\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $\dfrac{G_V e \big((\widehat c_q^A)_{uu}-(\widehat c_q^A)_{dd}\big)\big(N_C M_V^4 - 4\pi^2 f_\pi^2 m_{\pi^\pm}^2 + 192\sqrt{2}\pi^2 F_V M_V c_4(\chi_u - \chi_d)\big)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ |
| $K^+K^-$ | $\dfrac{N_C e}{6\pi^2 f_\pi^2 f_a}(\widehat c_q^A)_{uu}$ | $-\dfrac{3 G_V}{F_V}\mathcal{A}_{\mathrm{WZW}}$ | $-\dfrac{G_V e \big(2(\widehat c_q^A)_{uu}+(\widehat c_q^A)_{ss}\big)(N_C M_V^4 - 4\pi^2 f_\pi^2 m_a^2)}{6\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $\dfrac{G_V e \big((\widehat c_q^A)_{uu}-(\widehat c_q^A)_{ss}\big)\big(N_C M_V^4 - 4\pi^2 f_\pi^2 m_{K^\pm}^2 + 192\sqrt{2}\pi^2 F_V M_V c_4(\chi_u - \chi_s)\big)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ |
| $K^0\bar K^0$ | $-\dfrac{N_C e}{6\pi^2 f_\pi^2 f_a}\big((\widehat c_q^A)_{dd}-(\widehat c_q^A)_{ss}\big)$ | $-\dfrac{3 G_V}{F_V}\mathcal{A}_{\mathrm{WZW}}$ | $\dfrac{G_V e \big((\widehat c_q^A)_{dd}-(\widehat c_q^A)_{ss}\big)(N_C M_V^4 - 4\pi^2 f_\pi^2 m_a^2)}{6\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $\dfrac{G_V e \big((\widehat c_q^A)_{dd}-(\widehat c_q^A)_{ss}\big)(N_C M_V^4 - 4\pi^2 f_\pi^2 m_{K^0}^2)}{6\pi^2 F_V M_V^2 f_\pi^2 f_a}$ |

Note that $c_4$ vanishes identically in $K^0 \bar K^0$ (because $[Q, \lambda_{K^0}^\dagger] = 0$), is tiny $\mathcal{O}(m_u - m_d)$ isospin breaking in $\pi^+\pi^-$, and enters with the large $SU(3)$-breaking factor $\chi_u - \chi_s$ in $K^+K^-$.

## Flavour-conserving Hypothesis 2 shifts (degenerate $M_i = M_V$)

Moving from Hypothesis 3 to Hypothesis 2 at degenerate $M_i = M_V$ makes two clean additions to every pole residue above (and scales $\mathcal{A}^{\mathrm{contact}}$ by $1 + \frac{4\pi^2 f_\pi^2 \delta_{\mathrm{BL}}}{N_C M_V^2}$):
1. Replace $N_C M_V^4 \to N_C M_V^4 + 4\pi^2 f_\pi^2 M_V^2 \delta_{\mathrm{BL}}$ in every $\mathcal{R}_s, \mathcal{R}_t, \mathcal{R}_u$.
2. Add the excited-$P(1300)$ and OZI shifts to the residues:
   - In $\pi^+\pi^-$:
     $$
     \Delta \mathcal{R}_s^{(P,\mathrm{OZI})}
     = -\frac{2 G_V e}{3 F_V f_\pi^2 f_a}\Bigg\{
       \frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{M_P^2 - m_a^2}\big[2\chi_u(\widehat c_q^P)_{uu} + \chi_d(\widehat c_q^P)_{dd}\big]
       + \Big[48\frac{F_V^2}{M_V^2}\kappa_1^{VV} - 24\sqrt{2}\, F_V \kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{M_P^2 - m_a^2}\Big]\sum_{q=u,d,s}\chi_q(\widehat c_q^P)_{qq}
     \Bigg\},
     $$
     $$
     \Delta \mathcal{R}_t^{(P)} = \Delta \mathcal{R}_u^{(P)}
     = -\frac{G_V e f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})(\chi_u + \chi_d)}{6 F_V f_\pi^2 f_a (M_P^2 - m_{\pi^\pm}^2)}\big((\widehat c_q^A)_{uu} - (\widehat c_q^A)_{dd}\big).
     $$
   - In $K^+K^-$: obtain $\Delta \mathcal{R}_s^{(P,\mathrm{OZI})}$ and $\Delta \mathcal{R}_{t,u}^{(P)}$ from $\pi^+\pi^-$ by replacing $d \leftrightarrow s$ and $m_{\pi^\pm} \to m_{K^\pm}$ in the single-trace terms (the OZI double-trace sum $\sum_{q=u,d,s}\chi_q(\widehat c_q^P)_{qq}$ is identical).
   - In $K^0\bar K^0$: all OZI double-trace terms ($\kappa_{13}^V, \kappa_1^{VV}, d_{m0}$) cancel identically between $\rho^0, \omega, \phi$ in the degenerate limit, leaving
     $$
     \Delta \mathcal{R}_s^{(P)}
     = +\frac{2 G_V e f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})}{3 F_V f_\pi^2 f_a (M_P^2 - m_a^2)}\big[\chi_d(\widehat c_q^P)_{dd} - \chi_s(\widehat c_q^P)_{ss}\big],
     $$
     $$
     \Delta \mathcal{R}_t^{(P)} = \Delta \mathcal{R}_u^{(P)}
     = +\frac{G_V e f_\pi^2(1 + 2\delta_A - \delta_{\mathrm{BL}})(\chi_d + \chi_s)}{3 F_V f_\pi^2 f_a (M_P^2 - m_{K^0}^2)}\big((\widehat c_q^A)_{dd} - (\widehat c_q^A)_{ss}\big).
     $$

## Physical split vector masses ($M_\rho, M_\omega, M_\phi, M_{\rho^\pm}, M_{K^{*\pm}}, M_{K^{*0}}$ at $\theta_V = 0$, Hypothesis 3)

With ideal vector mixing ($\theta_V = 0$), the exchanged poles and split-mass Hypothesis 3 contact and pole residues are:

- **$\pi^+\pi^-$** ($s$-channel $\rho^0$ only; $t, u$-channels $\rho^\pm$ only):
  $$
  \mathcal{A}^{\mathrm{contact}}_{\pi^+\pi^-}
  = -\frac{G_V N_C e}{8\pi^2 F_V f_\pi^2 f_a}\left[
    (\widehat c_q^A)_{uu}\left(2 + \frac{M_V^2}{M_\rho^2} + \frac{M_V^2}{M_\omega^2}\right)
    + (\widehat c_q^A)_{dd}\left(\frac{M_V^2}{M_\rho^2} - \frac{M_V^2}{M_\omega^2}\right)
  \right],
  $$
  $$
  \begin{aligned}
  \mathcal{R}_{s,\rho^0}
  &= -\frac{G_V e}{24\pi^2 F_V f_\pi^2 f_a}\Bigg\{
    (\widehat c_q^A)_{uu}\left[N_C M_\rho^2\left(4 + \frac{3 M_V^2}{M_\rho^2} + \frac{M_V^2}{M_\omega^2}\right) - 8\pi^2 f_\pi^2 m_a^2\left(\frac{3}{M_\rho^2} + \frac{1}{M_\omega^2}\right)\right] \\
  &\qquad\qquad\qquad\quad
    + (\widehat c_q^A)_{dd}\left[N_C M_\rho^2\left(2 + \frac{3 M_V^2}{M_\rho^2} - \frac{M_V^2}{M_\omega^2}\right) - 8\pi^2 f_\pi^2 m_a^2\left(\frac{3}{M_\rho^2} - \frac{1}{M_\omega^2}\right)\right]
  \Bigg\}, \\
  \mathcal{R}_{t,\rho^\pm} = \mathcal{R}_{u,\rho^\pm}
  &= \frac{G_V e \big((\widehat c_q^A)_{uu} - (\widehat c_q^A)_{dd}\big)}{24\pi^2 F_V f_\pi^2 f_a}\left[
    N_C M_{\rho^\pm}^2\left(1 + \frac{M_V^2}{M_\omega^2}\right)
    - \frac{8\pi^2 f_\pi^2 m_{\pi^\pm}^2}{M_\omega^2}
    + 384\sqrt{2}\pi^2 \frac{F_V}{M_V} c_4 (\chi_u - \chi_d)
  \right].
  \end{aligned}
  $$
  Observe that in $\rho^\pm \to \pi^\pm\gamma$ ($t, u$-channels), $G$-parity selects only $\omega$ conversion ($1/M_\omega^2$), while $\rho^0$ cancels in $W_{uu} + W_{dd} = \frac{F_V}{3 M_\omega^2}$.

- **$K^+K^-$** ($s$-channel $\rho^0, \omega, \phi$; $t, u$-channels $K^{*\pm}$):
  $$
  \mathcal{A}^{\mathrm{contact}}_{K^+K^-}
  = -\frac{G_V N_C e}{24\pi^2 F_V f_\pi^2 f_a}\left[
    (\widehat c_q^A)_{uu}\left(6 + \frac{6 M_V^2}{M_\rho^2} + \frac{2 M_V^2}{M_\omega^2} - \frac{2 M_V^2}{M_\phi^2}\right)
    + (\widehat c_q^A)_{ss}\left(-\frac{3 M_V^2}{M_\rho^2} - \frac{M_V^2}{M_\omega^2} + \frac{4 M_V^2}{M_\phi^2}\right)
  \right],
  $$
  with $\mathcal{R}_{s,\rho^0}^{K^+K^-} = \frac{1}{2}\mathcal{R}_{s,\rho^0}^{\pi^+\pi^-}$,
  $$
  \begin{aligned}
  \mathcal{R}_{s,\omega}^{K^+K^-}
  &= -\frac{G_V e}{48\pi^2 F_V f_\pi^2 f_a}\Bigg\{
    (\widehat c_q^A)_{uu}\left[N_C M_\omega^2\left(4 + \frac{3 M_V^2}{M_\rho^2} + \frac{M_V^2}{M_\omega^2}\right) - 8\pi^2 f_\pi^2 m_a^2\left(\frac{3}{M_\rho^2} + \frac{1}{M_\omega^2}\right)\right] \\
  &\qquad\qquad\qquad\quad
    - (\widehat c_q^A)_{dd}\left[N_C M_\omega^2\left(2 + \frac{3 M_V^2}{M_\rho^2} - \frac{M_V^2}{M_\omega^2}\right) - 8\pi^2 f_\pi^2 m_a^2\left(\frac{3}{M_\rho^2} - \frac{1}{M_\omega^2}\right)\right]
  \Bigg\}, \\
  \mathcal{R}_{s,\phi}^{K^+K^-}
  &= -\frac{(\widehat c_q^A)_{ss} G_V e}{12\pi^2 F_V f_\pi^2 f_a}\left[N_C M_\phi^2\left(1 + \frac{M_V^2}{M_\phi^2}\right) - \frac{8\pi^2 f_\pi^2 m_a^2}{M_\phi^2}\right], \\
  \mathcal{R}_{t,K^{*\pm}}^{K^+K^-} = \mathcal{R}_{u,K^{*\pm}}^{K^+K^-}
  &= \frac{G_V e \big((\widehat c_q^A)_{uu} - (\widehat c_q^A)_{ss}\big)}{48\pi^2 F_V f_\pi^2 f_a}\Bigg[
    N_C M_{K^{*\pm}}^2\left(2 + \frac{3 M_V^2}{M_\rho^2} + \frac{M_V^2}{M_\omega^2} - \frac{2 M_V^2}{M_\phi^2}\right) \\
  &\qquad\qquad\qquad\qquad\qquad\qquad
    - 8\pi^2 f_\pi^2 m_{K^\pm}^2\left(\frac{3}{M_\rho^2} + \frac{1}{M_\omega^2} - \frac{2}{M_\phi^2}\right)
    + 768\sqrt{2}\pi^2 \frac{F_V}{M_V} c_4 (\chi_u - \chi_s)
  \Bigg].
  \end{aligned}
  $$

- **$K^0\bar K^0$** ($s$-channel $\rho^0, \omega, \phi$; $t, u$-channels $K^{*0}/\bar K^{*0}$; $c_4 = 0$):
  $$
  \mathcal{A}^{\mathrm{contact}}_{K^0\bar K^0}
  = \frac{G_V N_C e}{24\pi^2 F_V f_\pi^2 f_a}\left[
    (\widehat c_q^A)_{dd}\left(6 + \frac{6 M_V^2}{M_\rho^2} - \frac{2 M_V^2}{M_\omega^2} + \frac{2 M_V^2}{M_\phi^2}\right)
    - (\widehat c_q^A)_{ss}\left(6 + \frac{3 M_V^2}{M_\rho^2} - \frac{M_V^2}{M_\omega^2} + \frac{4 M_V^2}{M_\phi^2}\right)
  \right],
  $$
  with $\mathcal{R}_{s,\rho^0}^{K^0\bar K^0} = -\mathcal{R}_{s,\rho^0}^{K^+K^-}$, $\mathcal{R}_{s,\omega}^{K^0\bar K^0} = +\mathcal{R}_{s,\omega}^{K^+K^-}$, $\mathcal{R}_{s,\phi}^{K^0\bar K^0} = +\mathcal{R}_{s,\phi}^{K^+K^-}$, and
  $$
  \mathcal{R}_{t,K^{*0}}^{K^0\bar K^0} = \mathcal{R}_{u,K^{*0}}^{K^0\bar K^0}
  = \frac{G_V e \big((\widehat c_q^A)_{dd} - (\widehat c_q^A)_{ss}\big)}{48\pi^2 F_V f_\pi^2 f_a}\left[
    N_C M_{K^{*0}}^2\left(4 + \frac{3 M_V^2}{M_\rho^2} - \frac{M_V^2}{M_\omega^2} + \frac{2 M_V^2}{M_\phi^2}\right)
    - 8\pi^2 f_\pi^2 m_{K^0}^2\left(\frac{3}{M_\rho^2} - \frac{1}{M_\omega^2} + \frac{2}{M_\phi^2}\right)
  \right].
  $$
  Notice that splitting $M_\rho \neq M_\omega$ introduces a small $(\widehat c_q^A)_{uu}$ contribution into $\mathcal{R}_{s,\rho^0}^{K^0\bar K^0}$ and $\mathcal{R}_{s,\omega}^{K^0\bar K^0}$ individually (which cancels identically when $M_\rho = M_\omega$).

## Flavour-violating channels (off-diagonal $(\widehat c_q^A)_{ds}$, Hypothesis 3, degenerate $M_i = M_V$)

For $\Delta S = 1$ off-diagonal ALP couplings $(\widehat c_q^A)_{ds}$ (commuting with $Q$):

| Channel | $\mathcal{A}_{\mathrm{WZW}}$ | $\mathcal{A}^{\mathrm{contact}}$ | $\mathcal{R}_s$ | $\mathcal{R}_t$ | $\mathcal{R}_u$ |
|---|---|---|---|---|---|
| $K^+\pi^-$ | $0$ | $0$ | $-\dfrac{(\widehat c_q^A)_{ds} G_V e(N_C M_V^4 - 4\pi^2 f_\pi^2 m_a^2)}{6\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $\dfrac{(\widehat c_q^A)_{ds} G_V e\big(N_C M_V^4 - 4\pi^2 f_\pi^2 m_2^2 + 192\sqrt{2}\pi^2 F_V M_V c_4(\chi_u - \chi_d)\big)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $\dfrac{(\widehat c_q^A)_{ds} G_V e\big(N_C M_V^4 - 4\pi^2 f_\pi^2 m_1^2 + 192\sqrt{2}\pi^2 F_V M_V c_4(\chi_u - \chi_s)\big)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ |
| $K^0\pi^0$ | $-\dfrac{\sqrt{2}\, N_C e}{12\pi^2 f_\pi^2 f_a}(\widehat c_q^A)_{ds}$ | $-\dfrac{3 G_V}{F_V}\mathcal{A}_{\mathrm{WZW}}$ | $\dfrac{\sqrt{2}(\widehat c_q^A)_{ds} G_V e(N_C M_V^4 - 4\pi^2 f_\pi^2 m_a^2)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $\dfrac{\sqrt{2}(\widehat c_q^A)_{ds} G_V e(N_C M_V^4 - 4\pi^2 f_\pi^2 m_2^2)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $\dfrac{\sqrt{2}(\widehat c_q^A)_{ds} G_V e(N_C M_V^4 - 4\pi^2 f_\pi^2 m_1^2)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ |
| $K^0\eta_8$ | $+\dfrac{\sqrt{6}\, N_C e}{12\pi^2 f_\pi^2 f_a}(\widehat c_q^A)_{ds}$ | $-\dfrac{3 G_V}{F_V}\mathcal{A}_{\mathrm{WZW}}$ | $-\dfrac{\sqrt{6}(\widehat c_q^A)_{ds} G_V e(N_C M_V^4 - 4\pi^2 f_\pi^2 m_a^2)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $-\dfrac{\sqrt{6}(\widehat c_q^A)_{ds} G_V e(N_C M_V^4 - 4\pi^2 f_\pi^2 m_2^2)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ | $-\dfrac{\sqrt{6}(\widehat c_q^A)_{ds} G_V e(N_C M_V^4 - 4\pi^2 f_\pi^2 m_1^2)}{12\pi^2 F_V M_V^2 f_\pi^2 f_a}$ |
| $K^0\eta_0$ | $0$ | $0$ | $0$ | $0$ | $0$ |

Physical $K^0\eta$ and $K^0\eta'$ channels follow linearly from $\lambda_\eta^\dagger = \cos\theta_\eta\,\lambda_{\eta_8}^\dagger - \sin\theta_\eta\,\lambda_{\eta_0}^\dagger$ and $\lambda_{\eta'}^\dagger = \sin\theta_\eta\,\lambda_{\eta_8}^\dagger + \cos\theta_\eta\,\lambda_{\eta_0}^\dagger$.

# Assumptions and limitations

- **Unfixed charged-channel coupling $c_4 = M_V\kappa_{15}^V$:** `Kampf:2011ty` Eq. (83) fixes only $\kappa_4^V = 2\kappa_{15}^V$ from $\langle VAS\rangle$, leaving $c_4$ unfixed by short-distance OPE constraints; it must be taken from phenomenological radiative decays such as $K^{*\pm}\to K^\pm\gamma$ vs $K^{*0}\to K^0\gamma$ (`Ruiz-Femenia:2003jdx`; `Roig:2013baa`). It affects $K^+K^-$ and $K^+\pi^-$ strongly ($\propto \chi_s - \chi_u$), is isospin-suppressed in $\pi^+\pi^-$, and is identically absent in $K^0\bar K^0 / K_L K_S$, $K^0\pi^0$, and $K^0\eta$.
- **Even coupling $G_V$:** Kept symbolic throughout; $F_V G_V = f_\pi^2$ with $F_V = \sqrt{2}\, f_\pi$ gives $G_V / F_V = 1/2$, whereas phenomenological fits of $F_V$ and $G_V$ vary around $G_V \approx 53\text{--}66\,\mathrm{MeV}$.
- **Omitted contact and higher-order terms:** Local $VPPP$ operators ($\mathcal{O}_{1,2,3,9,10,18}^V$ and $\mathcal{O}_{1,2}^{PV}$, unfixed in `Kampf:2011ty`), even-parity radiative terms from $\widehat c_q^V = c_q^{VS}$, loops, and two-meson final-state rescattering are outside this tree-level odd-vector-exchange derivation. Near internal vector poles, the tree denominators $r^2 - M_R^2 + i0$ must be replaced consistently by a declared finite-width or dispersive propagator prescription.

# Verification

Both invocations execute cleanly and deterministically:
```text
.venv/bin/python scripts/derive_alp_photon_pp_hypotheses_2_3.py
.venv/bin/python scripts/derive_alp_photon_pp_hypotheses_2_3.py --test -v
```
All 7 automated unit tests pass:
1. **Exact singly virtual TFF cross-check (`test_1`):** Exact symbolic agreement with [`scripts/derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py) for both degenerate and split $M_{\rho,\omega,\phi}$ (arbitrary $\theta_V$), arbitrary $m_a$, arbitrary diagonal $\widehat c_q^A, \widehat c_q^P$, and arbitrary $\delta_{\mathrm{BL}}, \delta_A, \kappa_{13}^V, \kappa_1^{VV}, d_{m0}$, in both Hypothesis 2 (with the explicit $s$-independent leg-2 direct-photon piece) and Hypothesis 3 (zero remainder).
2. **Vector-only comparison and first-principles sign verification (`test_2`):** Exact agreement with [`scripts/derive_alp_photon_two_pseudoscalar.py`](../../../scripts/derive_alp_photon_two_pseudoscalar.py) on $\mathcal{H}_R(a; s)$, $\mathcal{H}_R(P_j; t)$, $\mathcal{H}_R(P_i; u)$ (including $c_4$) and on all three $s, t, u$-channel amplitudes (exact equality with no sign reversal), together with independent verification of the $6\times 6$ tensor propagators and pion electromagnetic form factor $F_V^\pi(s)$.
3. **Bose and crossing symmetry (`test_3`):** Exact $\mathcal{A}_{\gamma P_i P_j}(s, t, u) = -\mathcal{A}_{\gamma P_j P_i}(s, u, t)$ across $\pi^+\pi^-$, $K^+K^-$, $K^0\bar K^0$, $K^+\pi^-$, and $K^0\pi^0$.
4. **Selection rules (`test_4`):** Exact vanishing of $\pi^0\pi^0, \pi^0\eta, \pi^0\eta', \eta\eta, \eta\eta', \eta'\eta'$, $K^0 K^0$, $\bar K^0 \bar K^0$, $K_S K_S$, and $K_L K_L$, and $\mathcal{A}_{\gamma K_L K_S} = 2 p^* q^* \mathcal{A}_{\gamma K^0 \bar K^0}$ for arbitrary complex $p^*, q^*$.
5. **Excited-$P(1300)$ audit (`test_5`):** Exact symbolic proof of the $(1 + 2\delta_A - \delta_{\mathrm{BL}})$ combination in $\mathcal{H}_R^{(2,\mathrm{deg})}(X; r^2)$ (non-vanishing at $\delta_A = \delta_{\mathrm{BL}}$) and restoration of exact $(\delta_A - \delta_{\mathrm{BL}})$ cancellation upon adding the second photon's $\mathcal{O}_3^{PV}$ term in $F_{a\gamma\gamma}(0, 0)$.
6. **Partial-fraction and WZW contact identity (`test_6`):** Exact $\mathcal{A}^{\mathrm{contact}} + \mathcal{A}^{\mathrm{poles}} = \mathcal{A}_{\gamma P_i P_j}$ for degenerate and split vector masses, proof of the six-term cyclic trace identity, and exact $\mathcal{A}^{\mathrm{contact}} = -\frac{3 G_V}{F_V}\left(1 + \frac{4\pi^2 f_\pi^2\delta_{\mathrm{BL}}}{N_C M_V^2}\right)\mathcal{A}_{\mathrm{WZW}}$ across all six tested channels.
7. **Chiral-limit $\gamma\to 3\pi$ and $\eta_8\to\gamma\pi^+\pi^-$ benchmarks (`test_7`):** Exact $s, t, u$-symmetric $\pi^0\to\gamma\pi^+\pi^-$ enhancement and exact $+3(G_V/F_V) s/(M_V^2 - s)$ enhancement in $\eta_8\to\gamma\pi^+\pi^-$.
