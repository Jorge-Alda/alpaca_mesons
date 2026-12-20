---
title: Symbolic mapping of Kampf:2011ty odd-parity RChT operators onto the doubly virtual ALP TFF
status: derived
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Ecker:1988te, Ecker:1989yg, Kampf:2011ty, Messerli:2025rnv, Roig:2013baa, Ruiz-Femenia:2003jdx]
provenance: analytical-derivation
---

# Scope, conventions, and inputs

This record derives the exact tree-level doubly virtual ALP transition form factor $F_{a\gamma^*\gamma^*}(s_1, s_2)$ in the odd-intrinsic-parity resonance chiral theory (RChT) basis of `Kampf:2011ty`, adapted consistently to the $U(3)$ nonet equation of motion of `Alda:2026nrd`. It establishes the exact dictionary onto the $(c_i, d_i)$ parameterization of [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md), imposes `Kampf:2011ty` Eq. (35), performs the exact partial-fraction decomposition in $(s_1, s_2)$, audits the UV constant and real-photon limits, and validates the $\pi^0, \eta, \eta'$ pole residues for Work Packages 2 and 3 of [alp-gluophilic-tff-branch-plan.md](alp-gluophilic-tff-branch-plan.md).

## Conventions and units

- Natural units ($\hbar = c = 1$), energies and masses in $\mathrm{GeV}$, metric $g_{\mu\nu} = \operatorname{diag}(+1, -1, -1, -1)$.
- All-incoming momenta $p + q_1 + q_2 = 0$ with $p^2 = m_a^2$, $q_1^2 = s_1$, $q_2^2 = s_2$, and Fourier derivative rule $\partial_\mu \to i k_\mu$.
- Repository canonical Levi-Civita orientation $\epsilon^{0123} = +1$, hence $\epsilon_{0123} = -1$ (`Bauer:2020jbp`; [levi-civita-convention.md](../../rcht/odd-parity/levi-civita-convention.md)).
- Unnormalized scalar TFF convention of `Messerli:2025rnv` Eq. (9) and [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md):
$$
i\mathcal{M} = i e^2 R\, F_{a\gamma^*\gamma^*}(s_1, s_2), \qquad
R = \epsilon_{\mu\nu\rho\sigma}\varepsilon_1^\mu\varepsilon_2^\nu q_1^\rho q_2^\sigma = -E, \qquad
E = \epsilon_{\mu\nu\rho\sigma}q_1^\mu\varepsilon_1^\nu q_2^\rho\varepsilon_2^\sigma,
$$
where $F_{a\gamma^*\gamma^*}$ has mass dimension $\mathrm{GeV}^{-1}$.

## Inputs and provenance

- ALP chiral building blocks and no-mixing diagonal sources $(U_a, Y_a, \widehat c_\gamma)$: [appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md), [neutral-meson-generators.md](../../extracts/Alda:2026nrd/neutral-meson-generators.md), and [odd-alp-source-lsz-assembly.md](../../rcht/odd-parity/odd-alp-source-lsz-assembly.md) [@Alda:2026nrd; @Bauer:2020jbp]. At one-ALP order in the Goldstone vacuum,
$$
u_\mu = U_a \partial_\mu a, \qquad
h_{\beta\sigma} = \nabla_\beta u_\sigma + \nabla_\sigma u_\beta = 2 U_a \partial_\beta \partial_\sigma a, \qquad
i\chi_- = Y_a a, \qquad
f_+^{\mu\nu} = -2 e Q F_\gamma^{\mu\nu},
$$
with $Q = \operatorname{diag}(2/3, -1/3, -1/3)$, $U_a = -2 S / f_a$, $Y_a = 2\{c_q^{AP} + S, \chi\}/f_a$, and the leading-order $U(3)$ equation of motion
$$
\nabla^\mu u_\mu = \frac{i}{2}\chi_- - i a Z_a \mathbf{1}
\iff Y_a + 2 m_a^2 U_a - 2 Z_a \mathbf{1} = 0,
\qquad
\widehat c_\gamma = c_\gamma(\mu_{\mathrm{had}}) + 2 N_C \operatorname{tr}[Q^2 S] = c_\gamma(\mu_{\mathrm{had}}) - N_C f_a \operatorname{tr}[Q^2 U_a].
$$
- Even-parity vector-photon mixing and tree-level response: [rcht-photon-vector-diagonalization.md](../../rcht/foundations/rcht-photon-vector-diagonalization.md) and [vector-stage4-amplitudes.md](../../rcht/odd-parity/vector-stage4-amplitudes.md) [@Ecker:1988te; @Ecker:1989yg]. In the orthonormal diagonal neutral-vector basis $\{T_\rho, T_\omega, T_\phi\}$ ($\operatorname{tr}(T_i T_j) = \delta_{ij}$),
$$
V^{\mu\nu}(q_k) = \sqrt{2}\, e\, W(s_k) F_\gamma^{\mu\nu}(q_k), \qquad
W(s) = \sum_{i=\rho,\omega,\phi} W_i(s) T_i, \qquad
W_i(s) = \frac{R_i}{M_i^2 - s},
$$
with universal residues $R_i^{\mathrm{univ}} = F_V \operatorname{tr}(T_i Q)$ or $SU(3)$-broken residues $R_i = F_V \operatorname{tr}(T_i Q) + \Delta R_i$.
- Odd-intrinsic-parity operator basis, excited-pseudoscalar mixing, short-distance constraints, and pion TFF benchmarks: [conventions-and-odd-basis.md](../../extracts/Kampf:2011ty/conventions-and-odd-basis.md), [short-distance-constraints-and-couplings.md](../../extracts/Kampf:2011ty/short-distance-constraints-and-couplings.md), and [pion-transition-form-factor.md](../../extracts/Kampf:2011ty/pion-transition-form-factor.md) [@Kampf:2011ty].
- Basis comparison and excited-pseudoscalar compatibility: [anomalous-rcht-bases-and-double-trace.md](../../extracts/Roig:2013baa/anomalous-rcht-bases-and-double-trace.md) and [tff-correlator-compatibility.md](../../extracts/Roig:2013baa/tff-correlator-compatibility.md) [@Roig:2013baa; @Ruiz-Femenia:2003jdx].
- Previous eleven-operator ALP TFF baseline: [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md) and [`scripts/derive_alp_doubly_virtual_tff.py`](../../../scripts/derive_alp_doubly_virtual_tff.py).

## $U(3)$ vs $SU(3)$ equation-of-motion consistency

`Kampf:2011ty` eliminated $\nabla^\mu u_\mu$ from `Ruiz-Femenia:2003jdx`'s derivative operators $\mathcal{O}_{VJP}^1$ and $\mathcal{O}_{VVP}^1$ using the $SU(3)$ octet equation of motion $\nabla^\mu u_\mu = \frac{i}{2}(\chi_- - \frac{1}{N_F}\langle\chi_-\rangle)$, placing large $\mathcal{O}(N_C)$ short-distance pieces into $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$. In `Alda:2026nrd`'s $U(3)$ nonet ChPT, the exact LO equation of motion is instead $\nabla^\mu u_\mu = \frac{i}{2}\chi_- - i a Z_a \mathbf{1}$, with $Z_a \sim \mathcal{O}(m_0^2)$ even in the chiral limit $m_q = 0$.

- Contracting $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ with bare $\chi_- = -i a Y_a$ misses the $-2 i a Z_a \mathbf{1}$ shift and injects a spurious $\mathcal{O}(N_C Z_a / M_V^2)$ contribution into $A_i$ and $B_{ij}$ (which flips the $\eta'$ pole residue $F_{\eta'\gamma\gamma}(0,0)$ to a negative value $\approx -0.35\,\mathrm{GeV}^{-1}$).
- The $U(3)$-consistent prescription restores the pre-EOM derivative identity inside the two EOM-reduced single-trace vector operators $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ by replacing
$$
\chi_- \longrightarrow \chi_-^{\mathrm{EOM}} \equiv -2 i \nabla^\mu u_\mu = +2 i m_a^2 a U_a,
\qquad
i\chi_-^{\mathrm{EOM}} = a Y_a^{\mathrm{EOM}}, \qquad
Y_a^{\mathrm{EOM}} \equiv -2 m_a^2 U_a = Y_a - 2 Z_a \mathbf{1},
$$
while retaining the genuine quark-mass spurion $\chi_- = -i a Y_a$ inside excited-pseudoscalar mixing $\mathcal{L}_{P\chi_-} = i d_m \langle P \chi_- \rangle + i \frac{d_{m0}}{N_F}\langle P \rangle \langle \chi_- \rangle$ ($N_F = 3$) and in the optional OZI / $1/N_C$-suppressed double-trace operators $\mathcal{O}_{13}^V, \mathcal{O}_1^{VV}$.

## Assumptions and scope boundaries

- Tree level, leading electromagnetic order $\mathcal{O}(e^2)$, single ALP insertion $\mathcal{O}(1/f_a)$, diagonal neutral sources, and stable narrow neutral vector propagators $W_i(s) = R_i/(M_i^2 - s)$ (dispersive Breit--Wigner dressing is applied downstream).
- Explicit $U(3)$ nonet with dynamical $\eta'$ (`Alda:2026nrd`), so $\kappa_{13}^V, \kappa_1^{VV}, d_{m0}$ are kept symbolic as OZI / $1/N_C$-suppressed couplings (and never assigned `Kampf:2011ty`'s $\eta'$-integrated-out values).

# Method

The complete derivation is executed deterministically by SymPy in [`scripts/derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py):

```text
.venv/bin/python scripts/derive_alp_kampf_tff_mapping.py
.venv/bin/python scripts/derive_alp_kampf_tff_mapping.py --test
```

1. **Orientation conversion:** Construct $\epsilon_{\mu\nu\alpha\beta}^{\mathrm{source}} = +\operatorname{LeviCivita}(\mu,\nu,\alpha,\beta)$ ($\epsilon_{0123}^{\mathrm{source}} = +1$) and $\epsilon_{\mu\nu\alpha\beta}^{\mathrm{canon}} = -\operatorname{LeviCivita}(\mu,\nu,\alpha,\beta)$ ($\epsilon^{0123,\mathrm{canon}} = +1$). Convert all odd couplings via $\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$, leaving even parameters ($F, F_V, G_V, d_m, d_{m0}, M_V, M_i, M_{P_k}$) unchanged.
2. **Explicit Lorentz contraction:** Contract every retained operator ($\mathcal{O}_{12,13,14,16,17}^V$, $\mathcal{O}_{1,2,3,4}^{VV}$, $\mathcal{O}_3^{PV}$, $\mathcal{O}^{VVP}$, $\mathcal{O}_5^P$) explicitly over all 24 permutations of $(\mu,\nu,\alpha,\beta)$ in the ALP rest frame, normalize to $R^{\mathrm{canon}}$, and verify both electromagnetic Ward identities ($\varepsilon_1 \to q_1$, $\varepsilon_2 \to q_2$) on the unnormalized contractions.
3. **Tree-level excited-$P$ exchange:** Solve the Euler--Lagrange equation for each neutral excited-pseudoscalar mode $P_k$ with mass $M_{P_k}$ and orthonormal diagonal generator $T_{P_k}$ ($\operatorname{tr}(T_{P_k} T_{P_l}) = \delta_{kl}$), retaining both arbitrary channel-split masses $(M_{P_1}, M_{P_2}, M_{P_3})$ and the degenerate limit $M_{P_k} = M_P$.
4. **Basis dictionary:** Match the $U(3)$-EOM single-trace, $P$-decoupled coefficients of $W_i(s_1)$ and $W_i(s_1)W_j(s_2)$ directly against `ordered_numerators` of [`scripts/derive_alp_doubly_virtual_tff.py`](../../../scripts/derive_alp_doubly_virtual_tff.py) for independent $(U_a, Y_a)$.
5. **Exact partial-fraction decomposition:** Substitute canonical `Kampf:2011ty` Eq. (35), apply $s W_i(s) = -R_i + M_i^2 W_i(s)$ to obtain $C_{\mathrm{UV}}$, $A_i^{U(3)}$, and $B_{ij}^{U(3)}$, and isolate the exact diagnostic shift $\Delta F_{\mathrm{spurious}} = F^{\mathrm{bare\text{-}Y_a}} - F^{U(3)\text{-EOM}}$.
6. **Benchmarks and pole residues:** Verify `Kampf:2011ty` Eqs. (36) and (43)--(45) on the chiral-limit $\pi^0$ pole, evaluate the $m_a \to 0$ purely gluophilic source profile, and compute $F_{P\gamma\gamma}(0,0)$ on `Alda:2026nrd`'s diagonalized $\pi^0, \eta, \eta'$ states.

# Symbolic results

## 1. Canonical orientation conversion and `Kampf:2011ty` Eq. (35)

In the canonical convention $\epsilon^{0123} = +1$ ($\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$), `Kampf:2011ty` Eq. (35) reads:
$$
\begin{aligned}
\kappa_{14}^V &= -\frac{N_C}{256\sqrt{2}\pi^2 F_V}, &
\kappa_{16}^V + 2\kappa_{12}^V &= +\frac{N_C}{32\sqrt{2}\pi^2 F_V}, &
\kappa_{17}^V &= +\frac{N_C}{64\sqrt{2}\pi^2 F_V}, &
\kappa_5^P &= 0, \\
\kappa_2^{VV} &= \frac{N_C M_V^2}{512\pi^2 F_V^2} - \frac{F^2}{32 F_V^2} + \frac{d_m \kappa_3^{PV}}{\sqrt{2} F_V}, &
\kappa_3^{VV} &= \frac{N_C M_V^2}{64\pi^2 F_V^2} - \frac{F^2}{8 F_V^2} + \frac{4\sqrt{2} d_m \kappa_3^{PV}}{F_V}, &
8\kappa_2^{VV} - \kappa_3^{VV} &= -\frac{F^2}{8 F_V^2},
\end{aligned}
$$
and `Kampf:2011ty` Eqs. (54) and (74) convert to
$$
\kappa_3^{PV} = +\frac{F^2}{32\sqrt{2} d_m F_V}(1 + \delta_{\mathrm{BL}}), \qquad
\kappa^{VVP} = +\frac{F^2 M_V^2}{16 d_m F_V^2}(1 + \delta_A).
$$
All $\kappa_i^X$ below denote canonical couplings.

## 2. Explicit Lorentz contractions and excited-$P$ tree response

Dividing the explicit canonical contractions by $R = \epsilon_{\mu\nu\rho\sigma}\varepsilon_1^\mu\varepsilon_2^\nu q_1^\rho q_2^\sigma$ (with $V$ on photon 1 and $f_+$ on photon 2 for single-vector operators, and summing both Wick assignments $(1,2)+(2,1)$ for two-vector and $\mathcal{O}_5^P$ operators) gives:
$$
\begin{aligned}
\mathcal{O}_{12}^V/R &= -2(m_a^2 - s_1 + s_2), &
\mathcal{O}_{16}^V/R &= -(m_a^2 - s_1 + s_2), &
\mathcal{O}_{17}^V/R &= 2 s_2, \\
\mathcal{O}_{13}^V/R &= \mathcal{O}_{14}^V/R = \mathcal{O}_3^{PV}/R = 4, &
\mathcal{O}_1^{VV}/R &= \mathcal{O}_2^{VV}/R = \mathcal{O}^{VVP}/R = \mathcal{O}_5^P/R = 8, \\
\mathcal{O}_3^{VV}/R &= 2(m_a^2 - s_1 - s_2), &
\mathcal{O}_4^{VV}/R &= 0.
\end{aligned}
$$
Solving $\mathcal{L}_{P_k} = -\frac{1}{2}(M_{P_k}^2 - m_a^2) P_k^2 + P_k\big(d_m \operatorname{tr}(T_{P_k} Y_a) + \frac{d_{m0}}{N_F}\operatorname{tr}(T_{P_k})\operatorname{tr}(Y_a)\big)$ yields
$$
\mathcal{P}_a(m_a^2) = \sum_{k=1}^{3} \frac{d_m \operatorname{tr}(T_{P_k} Y_a) + \frac{d_{m0}}{N_F}\operatorname{tr}(T_{P_k})\operatorname{tr}(Y_a)}{M_{P_k}^2 - m_a^2}\, T_{P_k},
\qquad
\mathcal{P}_a^{\mathrm{deg}}(m_a^2) = \frac{d_m Y_a + \frac{d_{m0}}{N_F}\operatorname{tr}(Y_a)\mathbf{1}}{M_P^2 - m_a^2}.
$$

## 3. Exact $U(3)$-EOM dictionary to $(c_i, d_i)$ of [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md)

Setting $\kappa_3^{PV} = \kappa^{VVP} = \kappa_5^P = \kappa_{13}^V = \kappa_1^{VV} = 0$ and inserting $Y_a^{\mathrm{EOM}} = -2 m_a^2 U_a$ in $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ maps directly onto `Ruiz-Femenia:2003jdx`'s pre-EOM derivative basis for independent $(U_a, Y_a)$:
$$
\boxed{\begin{aligned}
c_1 + c_2 - c_5 &= M_V(2\kappa_{12}^V + \kappa_{16}^V + 8\kappa_{14}^V), &
c_1 - c_2 + c_5 &= M_V(2\kappa_{12}^V + \kappa_{16}^V - 2\kappa_{17}^V), \\
c_5 - c_6 &= -M_V \kappa_{17}^V, &
c_3 &= 0, \\
d_1 &= 8\kappa_2^{VV}, &
d_2 &= 0, &
d_3 &= \kappa_3^{VV}.
\end{aligned}}
$$
Under `Kampf:2011ty` Eq. (35), $c_1 - c_2 + c_5 = c_1 + c_2 - c_5 = c_3 = 0$, $c_5 - c_6 = -\frac{N_C M_V}{64\sqrt{2}\pi^2 F_V}$, $d_1 = \frac{N_C M_V^2}{64\pi^2 F_V^2} - \frac{F^2}{4 F_V^2} + \frac{4\sqrt{2} d_m \kappa_3^{PV}}{F_V}$, $d_2 = 0$, and $d_3 = \frac{N_C M_V^2}{64\pi^2 F_V^2} - \frac{F^2}{8 F_V^2} + \frac{4\sqrt{2} d_m \kappa_3^{PV}}{F_V}$ (reproducing `Ruiz-Femenia:2003jdx` identically at $\kappa_3^{PV} = 0$ while remaining free of spurious $\mathcal{O}(N_C Z_a)$ terms for all $Z_a \neq 0$).

## 4. Exact $U(3)$-EOM partial-fraction decomposition under `Kampf:2011ty` Eq. (35)

Under `Kampf:2011ty` Eq. (35), the cross-virtuality term $s_2 W_i(s_1) + s_1 W_i(s_2)$ vanishes identically, and
$$
\boxed{
F_{a\gamma^*\gamma^*}^{U(3)}(s_1, s_2)
= C_{\mathrm{UV}}
+ \sum_{i=\rho,\omega,\phi} A_i^{U(3)} \left[W_i(s_1) + W_i(s_2)\right]
+ \sum_{i,j=\rho,\omega,\phi} B_{ij}^{U(3)}\, W_i(s_1) W_j(s_2).
}
$$

### (a) Constant UV residual $C_{\mathrm{UV}} = \lim_{s_1, s_2 \to -\infty} F_{a\gamma^*\gamma^*}^{U(3)}(s_1, s_2)$

For general vector-photon residues $R_i = F_V \operatorname{tr}(T_i Q) + \Delta R_i$ and $\widehat c_\gamma = c_\gamma(\mu_{\mathrm{had}}) - N_C f_a \operatorname{tr}(Q^2 U_a)$,
$$
\boxed{
C_{\mathrm{UV}}
= \frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a}
+ \frac{N_C}{4\pi^2 F_V}\sum_{i=\rho,\omega,\phi} \Delta R_i \operatorname{tr}(T_i Q U_a).
}
$$
- For $c_\gamma(\mu_{\mathrm{had}}) = 0$ and universal residues $R_i = F_V \operatorname{tr}(T_i Q)$ ($\Delta R_i = 0$), **$C_{\mathrm{UV}} \equiv 0$ identically** for all $m_a$, all diagonal sources $S$, all split vector masses $M_{\rho,\omega,\phi}$, all $\theta_V$, all excited-$P$ masses $M_{P_k}$, and all $\delta_{\mathrm{BL}}, \delta_A, \kappa_{13}^V, \kappa_1^{VV}, d_{m0}$.
- Any $SU(3)$-breaking shift $\Delta R_i \neq 0$ without compensating odd-sector $SU(3)$-breaking operators leaves an explicit nonzero UV constant $\frac{N_C}{4\pi^2 F_V}\sum_i \Delta R_i \operatorname{tr}(T_i Q U_a)$.

### (b) Single-propagator coefficients $A_i^{U(3)}$ (exact input for WP2 and WP3)

With universal residues $R_j = F_V \operatorname{tr}(T_j Q)$ and arbitrary split $M_i$ and $\mathcal{P}_a(m_a^2)$,
$$
A_i^{U(3)} = \operatorname{tr}(T_i Q U_a)\left[\frac{N_C(M_V^2 - M_i^2)}{8\pi^2 F_V} - \frac{F^2}{F_V} + 32\sqrt{2}\, d_m \kappa_3^{PV}\right]
- 16\sqrt{2}\, \kappa_3^{PV}\operatorname{tr}\!\big(T_i Q \mathcal{P}_a(m_a^2)\big)
- 8\sqrt{2}\, \kappa_{13}^V \operatorname{tr}(T_i Q)\operatorname{tr}(Y_a).
$$
With degenerate $M_{P_k} = M_P$ and $\kappa_3^{PV} = \frac{F^2}{32\sqrt{2} d_m F_V}(1 + \delta_{\mathrm{BL}})$, this separates cleanly with **zero spurious $\mathcal{O}(N_C Z_a)$ terms**:
$$
\boxed{\begin{aligned}
A_i^{U(3)} &= \operatorname{tr}(T_i Q U_a)\left[\frac{N_C(M_V^2 - M_i^2)}{8\pi^2 F_V} + \frac{F^2 \delta_{\mathrm{BL}}}{F_V}\right]
- \frac{F^2(1 + \delta_{\mathrm{BL}})}{2 F_V(M_P^2 - m_a^2)}\operatorname{tr}(T_i Q Y_a) \\
&\quad - \operatorname{tr}(T_i Q)\operatorname{tr}(Y_a)\left[8\sqrt{2}\,\kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{F^2(1 + \delta_{\mathrm{BL}})}{6 F_V(M_P^2 - m_a^2)}\right].
\end{aligned}}
$$
Key limiting cases and consequences for WP2 and WP3:
1. **Exact Brodsky--Lepage ($\delta_{\mathrm{BL}} = 0$) and OZI $= 0$:**
$$
A_i^{U(3)}\Big|_{\delta_{\mathrm{BL}}=0,\,\mathrm{OZI}=0}
= \frac{N_C(M_V^2 - M_i^2)}{8\pi^2 F_V}\operatorname{tr}(T_i Q U_a)
- \frac{F^2}{2 F_V(M_P^2 - m_a^2)}\operatorname{tr}(T_i Q Y_a).
$$
   In the chiral limit ($Y_a = 0$) with $M_i = M_V$, $A_i^{U(3)} \equiv 0$ identically across the entire $U(3)$ nonet (including $\eta'$ with $m_{\eta'}^2 = m_0^2 \neq 0$). For physical quark masses, only the small quark-mass excited-$P$ term $-\frac{F^2}{2 F_V(M_P^2 - m_a^2)}\operatorname{tr}(T_i Q Y_a)$ and the vector mass-splitting piece survive.
2. **Vector-only LMD limit ($\kappa_3^{PV} = 0$, $M_i = M_V$, OZI $= 0$):**
$$
A_i^{U(3),\,\mathrm{LMD}} = -\frac{F^2}{F_V}\operatorname{tr}(T_i Q U_a).
$$
3. **Symmetric doubly-virtual $1/Q^2$ tail (for WP2 OPE matching, at $C_{\mathrm{UV}} = 0$):**
$$
\boxed{\begin{aligned}
\lim_{Q^2\to\infty} Q^2 F_{a\gamma^*\gamma^*}^{U(3)}(-Q^2, -Q^2)
&= 2\sum_{i=\rho,\omega,\phi} R_i A_i^{U(3)} \\
&= 2 F^2 \delta_{\mathrm{BL}} \operatorname{tr}(Q^2 U_a)
+ \frac{N_C}{4\pi^2}\sum_{i=\rho,\omega,\phi}(M_V^2 - M_i^2)\operatorname{tr}(T_i Q)\operatorname{tr}(T_i Q U_a) \\
&\quad - \frac{F^2(1 + \delta_{\mathrm{BL}})}{M_P^2 - m_a^2}\operatorname{tr}(Q^2 Y_a)
- \frac{2}{3}\operatorname{tr}(Y_a)\left(16\sqrt{2}\, F_V \kappa_{13}^V + \frac{d_{m0}}{d_m}\frac{F^2(1 + \delta_{\mathrm{BL}})}{3(M_P^2 - m_a^2)}\right).
\end{aligned}}
$$

### (c) Double-propagator coefficients $B_{ij}^{U(3)}$ and flavor-channel decomposition

For arbitrary split vector masses $(M_i, M_j)$ and arbitrary $\mathcal{P}_a(m_a^2)$,
$$
\begin{aligned}
B_{ij}^{U(3)} &= \operatorname{tr}(T_i T_j U_a)\left[
\frac{F^2 m_a^2}{F_V^2}
+ (M_i^2 + M_j^2)\left(\frac{F^2}{F_V^2} - \frac{32\sqrt{2}\, d_m \kappa_3^{PV}}{F_V} - \frac{N_C M_V^2}{8\pi^2 F_V^2}\right)
\right] \\
&\quad + 16\kappa^{VVP}\operatorname{tr}\!\big(T_i T_j \mathcal{P}_a(m_a^2)\big)
+ 16\kappa_1^{VV}\delta_{ij}\operatorname{tr}(Y_a).
\end{aligned}
$$
With degenerate $M_{P_k} = M_P$ and the canonical $(\delta_{\mathrm{BL}}, \delta_A)$ parameterization,
$$
\boxed{\begin{aligned}
B_{ij}^{U(3)} &= \operatorname{tr}(T_i T_j U_a)\left[
-\left(\frac{N_C M_V^2}{8\pi^2 F_V^2} + \frac{F^2 \delta_{\mathrm{BL}}}{F_V^2}\right)(M_i^2 + M_j^2)
+ \frac{F^2 m_a^2}{F_V^2}
\right]
+ \frac{F^2 M_V^2(1 + \delta_A)}{F_V^2(M_P^2 - m_a^2)}\operatorname{tr}(T_i T_j Y_a) \\
&\quad + \delta_{ij}\operatorname{tr}(Y_a)\left[16\kappa_1^{VV} + \frac{d_{m0}}{d_m}\frac{F^2 M_V^2(1 + \delta_A)}{3 F_V^2(M_P^2 - m_a^2)}\right].
\end{aligned}}
$$

Using $T_\rho = \operatorname{diag}(1,-1,0)/\sqrt{2}$, $T_\omega = \cos\theta_V T_{\omega_I} - \sin\theta_V T_{\phi_I}$, and $T_\phi = \sin\theta_V T_{\omega_I} + \cos\theta_V T_{\phi_I}$, the flavor traces across all single-vector and double-vector channels ($\rho\rho, \omega\omega, \phi\phi, \rho\omega, \rho\phi, \omega\phi$) are:

| Channel | $\operatorname{tr}(T_i Q)$ or $\operatorname{tr}(T_i T_j)$ | $\operatorname{tr}(T_i Q U_a)$ or $\operatorname{tr}(T_i T_j U_a)$ |
|---|---|---|
| $\rho$ | $\frac{1}{\sqrt{2}}$ | $\frac{\sqrt{2}}{6}(2 U_{a,u} + U_{a,d})$ |
| $\omega$ | $\frac{\sqrt{2}}{6}\cos\theta_V + \frac{1}{3}\sin\theta_V$ | $\frac{\sqrt{2}}{6}(2 U_{a,u} - U_{a,d})\cos\theta_V + \frac{1}{3} U_{a,s}\sin\theta_V$ |
| $\phi$ | $\frac{\sqrt{2}}{6}\sin\theta_V - \frac{1}{3}\cos\theta_V$ | $\frac{\sqrt{2}}{6}(2 U_{a,u} - U_{a,d})\sin\theta_V - \frac{1}{3} U_{a,s}\cos\theta_V$ |
| $\rho\rho$ | $1$ | $\frac{1}{2}(U_{a,u} + U_{a,d})$ |
| $\omega\omega$ | $1$ | $\frac{1}{2}(U_{a,u} + U_{a,d})\cos^2\theta_V + U_{a,s}\sin^2\theta_V$ |
| $\phi\phi$ | $1$ | $\frac{1}{2}(U_{a,u} + U_{a,d})\sin^2\theta_V + U_{a,s}\cos^2\theta_V$ |
| $\rho\omega$ | $0$ | $\frac{1}{2}(U_{a,u} - U_{a,d})\cos\theta_V$ |
| $\rho\phi$ | $0$ | $\frac{1}{2}(U_{a,u} - U_{a,d})\sin\theta_V$ |
| $\omega\phi$ | $0$ | $\left[\frac{1}{2}(U_{a,u} + U_{a,d}) - U_{a,s}\right]\sin\theta_V\cos\theta_V$ |

(The same table with $U_a \to Y_a$ gives $\operatorname{tr}(T_i Q Y_a)$ and $\operatorname{tr}(T_i T_j Y_a)$.) Because $\operatorname{tr}(T_i T_j) = \delta_{ij} = 0$ for $i \neq j$ and the $Z_a\mathbf{1}$ piece of $Y_a$ excites only $T_{P_3} = \mathbf{1}/\sqrt{3}$, all $Z_a$, $\kappa_1^{VV}$, and $d_{m0}$ terms vanish identically in the mixed channels $B_{\rho\omega}^{U(3)}$, $B_{\rho\phi}^{U(3)}$, and $B_{\omega\phi}^{U(3)}$, even for split $M_{P_k}$.

### (d) Exact real-photon limit $F_{a\gamma\gamma}^{U(3)}(0, 0)$ and diagnostic bare-$Y_a$ spurious shift

At $s_1 = s_2 = 0$, $M_i = M_V$, universal $R_i = F_V \operatorname{tr}(T_i Q)$, degenerate $M_P$, and OZI $= 0$, the $\pm\frac{2 F^2\delta_{\mathrm{BL}}}{M_V^2}\operatorname{tr}(Q^2 U_a)$ terms cancel identically and the excited-$P$ terms from $A_i^{U(3)}$ and $B_{ij}^{U(3)}$ combine into $(\delta_A - \delta_{\mathrm{BL}})$:
$$
\boxed{
F_{a\gamma\gamma}^{U(3)}(0, 0)
= \frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a}
- \frac{N_C}{4\pi^2}\operatorname{tr}(Q^2 U_a)
+ \frac{F^2 m_a^2}{M_V^4}\operatorname{tr}(Q^2 U_a)
+ \frac{F^2(\delta_A - \delta_{\mathrm{BL}})}{M_V^2(M_P^2 - m_a^2)}\operatorname{tr}(Q^2 Y_a).
}
$$
- For $\delta_A = \delta_{\mathrm{BL}}$ (in particular $\delta_A = \delta_{\mathrm{BL}} = 0$), **all excited-pseudoscalar $P$ shifts cancel identically at $(s_1, s_2) = (0, 0)$ for all $m_a$ and all diagonal $Y_a$**, including the $m_a \to 0$ gluophilic limit $Y_a(0) = 2 Z_a(0)\mathbf{1}$, where $F_{a\gamma\gamma}^{U(3)}(0, 0)\big|_{m_a=0,\,\delta_A=\delta_{\mathrm{BL}}} = +\frac{\widehat c_\gamma(0)}{4\pi^2 f_a}$ reproduces the exact low-energy theorem without any resonance shift.
- For auditability, the exact spurious difference between bare-$Y_a$ insertion in $\mathcal{O}_{14}^V, \mathcal{O}_2^{VV}$ and the $U(3)$-EOM prescription is
$$
\Delta A_i^{\mathrm{spurious}} = \frac{N_C Z_a}{8\pi^2 F_V}\operatorname{tr}(T_i Q), \qquad
\Delta B_{ij}^{\mathrm{spurious}} = Z_a\delta_{ij}\left[\frac{N_C M_V^2}{8\pi^2 F_V^2} - \frac{F^2(1 - \delta_{\mathrm{BL}})}{F_V^2}\right],
$$
$$
\Delta F_{\mathrm{spurious}}(0, 0)\Big|_{M_i=M_V} = Z_a\left[\frac{N_C}{4\pi^2 M_V^2} - \frac{2 F^2(1 - \delta_{\mathrm{BL}})}{3 M_V^4}\right].
$$

## 5. Chiral-limit $\pi^0$ benchmarks, low-$m_a$ gluophilic limit, and `Alda:2026nrd` meson pole residues

1. **Chiral-limit $\pi^0$ pole ($m_a \to 0$, $Y_a \to 0$, $Z_a = 0$, $U_a \to -\frac{\sqrt{2}}{F} T_{\pi^0}$, $M_i = M_V$, $R_i = F_V\operatorname{tr}(T_i Q)$, OZI $= 0$):**
   SymPy reproduces `Kampf:2011ty` Eq. (43) (canonical sign $F_{\pi^0}(0,0) = +\frac{N_C}{12\pi^2 F}$):
$$
F_{\pi^0}(s_1, s_2)
= -\frac{F}{3}\frac{(s_1 + s_2)\left(1 - \frac{32\sqrt{2} d_m F_V}{F^2}\kappa_3^{PV}\right) - \frac{N_C M_V^4}{4\pi^2 F^2}}{(M_V^2 - s_1)(M_V^2 - s_2)},
$$
   reducing identically to LMD (`Kampf:2011ty` Eq. (44)) at $\kappa_3^{PV} = 0$ and to pure VMD (`Kampf:2011ty` Eq. (45)) at $\delta_{\mathrm{BL}} = 0$. For off-shell $m_a \neq 0$ with $Y_a = -2 m_a^2 U_a$ and degenerate $M_P$, the difference against `Kampf:2011ty` Eq. (36) is identically zero.

2. **Low-$m_a$ purely gluophilic ALP limit ($c_q^{AP} = c_\gamma = 0$, $m_a \to 0$):**
   Solving $\mathbb{M}_0 S(0) = -(m_0^2/3) c_G \mathbf{1}$ gives $Y_a(0) = 2 Z_a(0)\mathbf{1}$, hence $H_{\rho I}(0) = \operatorname{tr}(T_\rho T_I Y_a(0)) = 0$ identically while $E_{\rho I}(0) = \operatorname{tr}(T_\rho T_I U_a(0)) \neq 0$ for $m_u \neq m_d$. On `Alda:2026nrd`'s central fit ($B_0 m_u = 6568$, $B_0 m_d = 11740$, $B_0 m_s = 235921\,\mathrm{MeV}^2$, $m_0^2 = 0.67124\,\mathrm{GeV}^2$):
   - Finite dynamical $\eta'$ mass ($m_0^2 = 0.67124\,\mathrm{GeV}^2$): $\widehat c_\gamma(0)/c_G = -1.8580$.
   - Decoupled-$\eta'$ ($m_0^2 \to \infty$) limit: $\widehat c_\gamma(0)/c_G = -1.9267$.

3. **Numerical `Alda:2026nrd` neutral-meson pole audit ($\delta_{\mathrm{BL}} = \delta_A = 0$, OZI $= 0$, $F = 0.093\,\mathrm{GeV}$, $M_V = 0.77526\,\mathrm{GeV}$, $M_P = 1.3\,\mathrm{GeV}$, split $M_{\rho,\omega,\phi} = 0.77526, 0.78266, 1.01946\,\mathrm{GeV}$ at $\theta_V = 0$):**

| State | $m_P$ [GeV] | $Z_P$ [GeV] | $F_{\mathrm{WZW}}$ [$\mathrm{GeV}^{-1}$] | $F^{U(3)}(0,0)$ (deg $M_V$) [$\mathrm{GeV}^{-1}$] | $F^{U(3)}(0,0)$ (split $M_i$) [$\mathrm{GeV}^{-1}$] | $F^{\mathrm{bare\text{-}Y_a}}(0,0)$ (deg $M_V$) [$\mathrm{GeV}^{-1}$] |
|---|---:|---:|---:|---:|---:|---:|
| $\pi^0$ | $0.13498$ | $-0.0556$ | $+0.2791$ | $+0.2775$ | $+0.2776$ | $+0.2714$ |
| $\eta$ | $0.49410$ | $-1.9871$ | $+0.2929$ | $+0.2703$ | $+0.2689$ | $+0.0508$ |
| $\eta'$ | $0.95778$ | $-5.5478$ | $+0.3648$ | $+0.2593$ | $+0.2739$ | $-0.3535$ |

The $U(3)$-EOM prescription removes the unphysical $\mathcal{O}(N_C Z_P / M_V^2)$ distortion completely and yields positive, physically sized $F_{\pi^0\gamma\gamma}(0,0)$, $F_{\eta\gamma\gamma}(0,0)$, and $F_{\eta'\gamma\gamma}(0,0)$ across the entire neutral nonet (with remaining $\eta'$ normalization sensitivity residing cleanly in the OZI / singlet decay-constant parameters $\kappa_{13}^V, \kappa_1^{VV}, d_{m0}$).

# Verification summary

Executed both commands cleanly:
```text
.venv/bin/python scripts/derive_alp_kampf_tff_mapping.py
.venv/bin/python scripts/derive_alp_kampf_tff_mapping.py --test
```
All 11 deterministic unit tests pass (10.2 s total; main derivation printout 9.8 s):
1. Canonical orientation conversion, $E = -R$, and canonical `Kampf:2011ty` Eq. (35).
2. Electromagnetic Ward identities ($\varepsilon_1 \to q_1$, $\varepsilon_2 \to q_2$) on all unnormalized single-vector and two-vector Lorentz contractions.
3. Exact vanishing of $\mathcal{O}_4^{VV}$.
4. Excited-pseudoscalar completeness $\mathcal{P}_a(m_a^2) \to \mathcal{P}_a^{\mathrm{deg}}(m_a^2)$ at $M_{P_k} = M_P$.
5. Exact $U(3)$-EOM dictionary ($c_3 = d_2 = 0$, $d_1 = 8\kappa_2^{VV}$, $d_3 = \kappa_3^{VV}$) matching [`scripts/derive_alp_doubly_virtual_tff.py`](../../../scripts/derive_alp_doubly_virtual_tff.py) and `Ruiz-Femenia:2003jdx` OPE at $\kappa_3^{PV} = 0$.
6. Exact partial-fraction identity (vanishing $s_2 W_i(s_1)$ terms, full symbolic pole-reduction proof, rational-point evaluation) and Bose symmetry $F(s_1, s_2) = F(s_2, s_1)$.
7. Exact UV constant cancellation $C_{\mathrm{UV}} = 0$ for $c_\gamma(\mu_{\mathrm{had}}) = 0$ and universal $R_i$ (both degenerate $M_P$ and split $M_{P_k}$), plus exact nonzero residual for $\Delta R_i \neq 0$.
8. Exact clean separated $A_i^{U(3)}$, $B_{ij}^{U(3)}$, symmetric $1/Q^2$ tail $2\sum_i R_i A_i^{U(3)}$, absence of spurious $\mathcal{O}(N_C Z_a)$ terms, exact real-photon cancellation of excited-$P$ shifts at $\delta_A = \delta_{\mathrm{BL}}$ (all $m_a$ and $Y_a$), and exact vanishing of $Z_a, \kappa_1^{VV}, d_{m0}$ in mixed channels ($\rho\omega, \rho\phi, \omega\phi$) even for split $M_{P_k}$.
9. Exact reproduction of `Kampf:2011ty` Eqs. (36), (43), (44), and (45) on the chiral-limit $\pi^0$ pole.
10. Exact low-$m_a$ gluophilic identities ($Y_a(0) = 2 Z_a(0)\mathbf{1}$, $H_{\rho I}(0) = 0$, $E_{\rho I}(0) \neq 0$) and numerical $\widehat c_\gamma(0)/c_G$ checks.
11. Numerical `Alda:2026nrd` $\pi^0, \eta, \eta'$ pole-residue audit confirming exact LO EOM and positive, physically sized $F_{P\gamma\gamma}(0,0)$ under $U(3)$-EOM vs the negative $\eta'$ flip in the bare-$Y_a$ diagnostic.
