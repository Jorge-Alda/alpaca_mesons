---
title: LO U(3) ChPT ALP axial-current matrix elements and massive asymptotic TFF
status: derived
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Messerli:2025rnv, Bali:2021qem, Hoferichter:2018kwz, Gerardin:2019vio, Ecker:1988te, ParticleDataGroup:2024cfk]
provenance: analytical-derivation
---

# Scope, conventions, and assumptions

This record executes the symbolic high-energy asymptotics derivation for Work Package 2 of [the `alps_Bfield` technical plan](alp-gluophilic-tff-branch-plan.md). Using the executable SymPy script [`scripts/derive_alp_axial_asymptotics.py`](../../../scripts/derive_alp_axial_asymptotics.py), it derives:

1. The leading-order (LO) $U(3)$ ChPT vacuum-to-ALP quark axial-current matrix elements $\langle 0 | \bar q_f \gamma_\sigma \gamma_5 q_f | a(p) \rangle$ in the no-mixing basis of `Alda:2026nrd`, with explicit sign and $\sqrt{2}$ verification against the neutral and charged pion decay constants.
2. The exact source-linear symmetric high-energy asymptotic coefficient $\bar F_{\mathrm{asym}}^a(m_a; \mu)$ from substituting those matrix elements into the local electromagnetic-current OPE of [the hard-current OPE record](alp-hard-current-ope.md), decomposed into isovector ($I=1$), octet ($8$), and flavor-singlet ($0$) channels, together with $\pi^0, \eta, \eta'$ pole-residue checks.
3. The 2-loop QCD flavor-singlet axial-current renormalization group (RG) evolution factor (`Bali:2021qem`) with $N_f = 3 \to 4 \to 5$ flavor thresholds at $m_c, m_b$ applied exclusively to the $I=0$ singlet component, plus the explicit source-linear heavy-quark slot for nonzero $c_{c,b}$.
4. Symbolic and numerical verification of `Messerli:2025rnv`'s unnormalized massive asymptotic double-spectral transition form factor $F_a^{\mathrm{asym}}(s_1, s_2; s_m, m_a)$ (Eq. (4.7)) across its massless, small-virtuality, symmetric deep-Euclidean, unequal-virtuality fixed-$w$, singly-virtual, Bose-symmetry, and analyticity-threshold properties.

## Units and conventions

- Natural units ($\hbar = c = 1$); masses and decay constants in $\mathrm{GeV}$, transition form factor $F_{a\gamma^*\gamma^*}$ in $\mathrm{GeV}^{-1}$, asymptotic coefficient $\bar F_{\mathrm{asym}}^a$ in $\mathrm{GeV}$.
- Metric $g_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$, Levi-Civita tensor $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$), and $\gamma_5 = i\gamma^0\gamma^1\gamma^2\gamma^3$.
- Chiral building blocks and no-mixing ALP basis of `Alda:2026nrd` [@Alda:2026nrd]:
  $$
  u = \exp\!\left(i\frac{\Phi}{2 f_\pi}\right), \qquad \Phi = \sum_P \lambda_P P, \qquad \operatorname{tr}(\lambda_i \lambda_j) = 2\delta_{ij},
  $$
  with $S = \mathbb{M}_a^{-1}(C)$, $\widehat c_q^A = -S$, $U_a = -2 S / f_a$, and $Y_a = 2\{c_q^{AP}+S, \chi\}/f_a$.
- Unnormalized TFF convention of `Messerli:2025rnv` Eq. (2.4) and [the tree TFF record](alp-doubly-virtual-tff.md):
  $$
  i\mathcal{M} = i e^2 R\, F_{a\gamma^*\gamma^*}(s_1, s_2), \qquad R = \epsilon_{\mu\nu\rho\sigma}\varepsilon_1^\mu \varepsilon_2^\nu q_1^\rho q_2^\sigma,
  $$
  where the on-shell $\pi^0$ anomaly normalization is positive, $F_{\pi^0\gamma\gamma} = +1/(4\pi^2 f_\pi) > 0$, and the symmetric deep-Euclidean limit satisfies $\lim_{Q^2\to\infty} Q^2 F_{a\gamma^*\gamma^*}(-Q^2, -Q^2) = +\bar F_{\mathrm{asym}}^a / 3$ for $c_\gamma(\mu_{\mathrm{had}}) = 0$.
- Incoming one-particle plane-wave convention: $\langle 0 | \phi(x) | \phi(p) \rangle = e^{-i p\cdot x}$, hence $\langle 0 | \partial_\sigma \phi(0) | \phi(p) \rangle = -i p_\sigma$.

## Assumptions and declared approximations

- Leading-order $U(3)$ large-$N_c$ ChPT for the hadronic axial-current matrix elements at the matching scale $\mu_0$: OZI-suppressed NLO kinetic mixing $\Lambda_1 \operatorname{tr}(u_\mu)\operatorname{tr}(u^\mu)$ is absent at LO ($\Lambda_1 = 0$), so $F_8 = F_0 = f_\pi$ at $\mu_0$ prior to QCD singlet RG evolution.
- Leading-order ($\alpha_s^0$) massless hard-quark OPE coefficient and asymptotic leading-twist light-cone distribution amplitude $\phi(u) = 6 u (1-u)$; higher Gegenbauer moments, $\mathcal{O}(\alpha_s)$ Wilson-coefficient corrections, and higher-twist power corrections beyond `Messerli:2025rnv` Eq. (4.7) are omitted.
- Continuous leading-order flavor-threshold matching of $\alpha_s$ and the singlet axial current across $m_c$ and $m_b$; the $\mathcal{O}(\alpha_s^2)$ finite threshold matching and gluon-induced heavy-quark axial matrix elements are omitted.
- Hadronic-scale matching assumes $c_\gamma(\mu_{\mathrm{had}}) = 0$ when isolating the $1/Q^2$ hadronic falloff; a nonzero UV local photon coupling $c_\gamma$ adds a separate constant term $+c_\gamma/(4\pi^2 f_a)$.

# Inputs and provenance

- `Alda:2026nrd` CCWZ expansion and no-mixing basis: [appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md), [lo-topological-action.md](../../extracts/Alda:2026nrd/lo-topological-action.md), [neutral-meson-generators.md](../../extracts/Alda:2026nrd/neutral-meson-generators.md) [@Alda:2026nrd].
- Chiral building blocks with external left/right vector sources: [rcht-basics.md](../../rcht/foundations/rcht-basics.md) [@Ecker:1988te].
- Local electromagnetic-current OPE and scalar projection: [alp-hard-current-ope.md](alp-hard-current-ope.md) and [`scripts/derive_alp_hard_current_ope.py`](../../../scripts/derive_alp_hard_current_ope.py).
- Signed unnormalized TFF and no-mixing photon normalization: [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md) and [alp-photon-invariant-from-mixing.md](../photon/alp-photon-invariant-from-mixing.md).
- Massive asymptotic TFF, normalization conventions, and $\eta, \eta'$ superconvergence inputs: [doubly-virtual-tff-decomposition.md](../../extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md), [bsm-local-and-gluonic-matching.md](../../extracts/Messerli:2025rnv/bsm-local-and-gluonic-matching.md) [@Messerli:2025rnv; @ParticleDataGroup:2024cfk].
- Singlet axial-current anomalous dimension, RG evolution, and lattice octet/singlet TFF inputs: [eta-eta-prime-tff-hard-inputs.md](../../extracts/Bali:2021qem/eta-eta-prime-tff-hard-inputs.md) and archived source `memory/sources/Bali:2021qem/etaetapr.tex` (Sec. 4.1.2, Sec. 6.1, Eq. (5.80)) [@Bali:2021qem].
- Asymptotic double-spectral construction and unequal-virtuality leading-twist convolution: [pion-tff-dispersive-asymptotic-representation.md](../../extracts/Hoferichter:2018kwz/pion-tff-dispersive-asymptotic-representation.md) [@Hoferichter:2018kwz] and [pion-tff-unequal-virtuality-asymptotics.md](../../extracts/Gerardin:2019vio/pion-tff-unequal-virtuality-asymptotics.md) [@Gerardin:2019vio].

# Step 1: LO $U(3)$ ChPT axial-current matrix elements

Couple an external Hermitian quark axial source $a_{\mathrm{ext},\sigma}$ to the quark axial current via
$$
\mathcal{L}_{\mathrm{QCD}} \supset \bar q \gamma^\sigma (v_{\mathrm{ext},\sigma} + a_{\mathrm{ext},\sigma}\gamma_5) q = \bar q_R \gamma^\sigma r_\sigma q_R + \bar q_L \gamma^\sigma l_\sigma q_L,
$$
with $r_\sigma = v_{\mathrm{ext},\sigma} + a_{\mathrm{ext},\sigma}$ and $l_\sigma = v_{\mathrm{ext},\sigma} - a_{\mathrm{ext},\sigma}$. Including the ALP quark derivative couplings of `Alda:2026nrd` in the no-mixing basis ($\widehat c_q^A = -S$) and setting $v_{\mathrm{ext},\sigma} = 0$, the external chiral sources are
$$
r_\sigma = a_{\mathrm{ext},\sigma} + \frac{\partial_\sigma a}{f_a}(\widehat c_q^V + \widehat c_q^A), \qquad
l_\sigma = -a_{\mathrm{ext},\sigma} + \frac{\partial_\sigma a}{f_a}(\widehat c_q^V - \widehat c_q^A).
$$
Expanding the CCWZ vielbein $u_\sigma = i[u^\dagger(\partial_\sigma - i r_\sigma)u - u(\partial_\sigma - i l_\sigma)u^\dagger]$ to linear order in $\Phi$, $a$, and $a_{\mathrm{ext},\sigma}$ yields
$$
u_\sigma = -\frac{\partial_\sigma \Phi}{f_\pi} + 2\frac{\partial_\sigma a}{f_a}\widehat c_q^A + 2 a_{\mathrm{ext},\sigma} + \mathcal{O}(\text{fields}^2),
$$
matching `Alda:2026nrd` Eq. (A.13). The LO $U(3)$ ChPT Lagrangian is
$$
\mathcal{L}_2 = \frac{f_\pi^2}{4}\operatorname{tr}(u_\sigma u^\sigma) + \frac{f_\pi^2}{4}\operatorname{tr}(\chi_+) - \frac{f_\pi^2 m_0^2}{4 N_f} X_{TC}^2,
$$
where neither $\chi_+$ nor $X_{TC}$ depends on $a_{\mathrm{ext},\sigma}$. Differentiating $\mathcal{L}_2$ with respect to the entries of $a_{\mathrm{ext},\sigma}$ at $a_{\mathrm{ext},\sigma}=0$ gives the flavor-diagonal and charged axial currents:
$$
J_{A,f}^\sigma \equiv \bar q_f \gamma^\sigma \gamma_5 q_f = \left.\frac{\partial \mathcal{L}_2}{\partial (a_{\mathrm{ext},\sigma})_{ff}}\right|_{a_{\mathrm{ext}}=0} = -f_\pi \partial^\sigma \Phi_{ff} + 2\frac{f_\pi^2}{f_a}(\widehat c_q^A)_{ff}\,\partial^\sigma a,
$$
$$
J_{A,du}^\sigma \equiv \bar d \gamma^\sigma \gamma_5 u = \left.\frac{\partial \mathcal{L}_2}{\partial (a_{\mathrm{ext},\sigma})_{21}}\right|_{a_{\mathrm{ext}}=0} = -\sqrt{2} f_\pi \partial^\sigma \pi^+,
$$
where $\Phi_{12} = \sqrt{2}\pi^+$ follows from $\operatorname{tr}(\lambda_{\pi^+}\lambda_{\pi^-}) = 2$.

## Sign and $\sqrt{2}$ check on neutral and charged pions

Applying $\langle 0 | \partial_\sigma P(0) | P(p) \rangle = -i p_\sigma$ with $\lambda_{\pi^0} = \lambda^3 = \operatorname{diag}(1,-1,0)$ in the isospin limit gives
$$
\langle 0 | \bar u \gamma_\sigma \gamma_5 u | \pi^0(p) \rangle = +i f_\pi p_\sigma, \qquad
\langle 0 | \bar d \gamma_\sigma \gamma_5 d | \pi^0(p) \rangle = -i f_\pi p_\sigma,
$$
$$
\langle 0 | \bar u \gamma_\sigma \gamma_5 u - \bar d \gamma_\sigma \gamma_5 d | \pi^0(p) \rangle = +2 i f_\pi p_\sigma, \qquad
\langle 0 | \bar q \frac{\lambda^3}{2}\gamma_\sigma \gamma_5 q | \pi^0(p) \rangle = +i f_\pi p_\sigma,
$$
and for the charged pion,
$$
\langle 0 | \bar d \gamma_\sigma \gamma_5 u | \pi^+(p) \rangle = +i\sqrt{2} f_\pi p_\sigma \equiv +i F_\pi^{\mathrm{PDG}} p_\sigma.
$$
This confirms the exact normalization dictionary across the consulted papers:

- `Alda:2026nrd` ($f_\pi = 93\,\mathrm{MeV}$), `Messerli:2025rnv` ($F_\pi = 92.32(10)\,\mathrm{MeV}$), `Hoferichter:2018kwz` ($F_\pi = 92.28(9)\,\mathrm{MeV}$), `Bali:2021qem`, and `Ecker:1988te` ($F = f_\pi$) all use the same $f_\pi \approx 92.3\,\mathrm{MeV}$ normalization (no $\sqrt{2}$ difference between $f_\pi$ and $F_\pi$ in these references), whereas the charged-pion convention of `ParticleDataGroup:2024cfk` is $F_\pi^{\mathrm{PDG}} = \sqrt{2} f_\pi \approx 130.4\,\mathrm{MeV}$.
- The meson field conversion to `Ecker:1988te` is $\Phi_R = \Phi/\sqrt{2}$ ($T_P = \lambda_P/\sqrt{2}$, $\operatorname{tr}(T_i T_j) = \delta_{ij}$), keeping $u = \exp(i\Phi/(2f_\pi)) = \exp(i\Phi_R/(\sqrt{2}F))$ identical.
- Matching `Messerli:2025rnv` Eq. (6.2), $\langle 0 | \bar q \gamma_\sigma \gamma_5 q | P(p) \rangle = i b_q f_P^q p_\sigma$ ($b_u=b_d=1/\sqrt{2}$, $b_s=1$), gives $f_{\pi^0}^u = -f_{\pi^0}^d = \sqrt{2} f_\pi$, matching Eq. (6.5) of `Messerli:2025rnv` in both magnitude and sign.

## Vacuum-to-ALP axial-current matrix element and basis independence

In the no-mixing basis of `Alda:2026nrd`, $\langle 0 | \Phi | a(p) \rangle = 0$ and $\widehat c_q^A = -S = -\mathbb{M}_a^{-1}(C)$, while $U_a = -2S/f_a$. Using $\langle 0 | \partial_\sigma a(0) | a(p) \rangle = -i p_\sigma$, SymPy obtains
$$
\boxed{
\langle 0 | \bar q_f \gamma_\sigma \gamma_5 q_f | a(p) \rangle
= -2 i \frac{f_\pi^2}{f_a} (\widehat c_q^A)_{ff}\, p_\sigma
= +2 i \frac{f_\pi^2}{f_a} S_{ff}\, p_\sigma
= -i f_\pi^2 (U_a)_{ff}\, p_\sigma.
}
$$
In an arbitrary chiral basis before the no-mixing rotation, the direct contact coupling $c_q^A$ gives $-2i (f_\pi^2/f_a)(c_q^A)_{ff} p_\sigma$, while the physical-ALP meson overlap $\sum_i w_i^{(a)}\lambda_i = (2 f_\pi/f_a)(c_q^A + S)$ gives $+2i (f_\pi^2/f_a)(c_q^A + S)_{ff} p_\sigma$. SymPy verifies that $c_q^A$ cancels identically in the sum, leaving the basis-invariant result $+2i(f_\pi^2/f_a) S_{ff} p_\sigma$.

# Step 2: OPE substitution, $\bar F_{\mathrm{asym}}^a(m_a; \mu)$, and $U(3)$ decomposition

From the boxed scalar OPE formula of [alp-hard-current-ope.md](alp-hard-current-ope.md) (same metric, $\epsilon^{0123}=+1$, and $T^{\mu\nu} = \epsilon^{\mu\nu\rho\sigma}q_{1\rho}q_{2\sigma}F_{a\gamma^*\gamma^*}$ convention as `Messerli:2025rnv` Eq. (2.4) and [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md)):
$$
F_{a\gamma^*\gamma^*} \supset \frac{2 i}{(q^2 + i0) m_a^2} \sum_f Q_f^2\, p^\sigma \langle 0 | \bar q_f \gamma_\sigma \gamma_5 q_f | a(p) \rangle,
$$
where $q = (q_1 - q_2)/2$ and $p = q_1 + q_2$. For symmetric spacelike virtualities $s_1 = s_2 = -Q^2$, $q^2 = -Q^2 - m_a^2/4$ and $p^\sigma p_\sigma = m_a^2$. Substituting the LO ChPT matrix element gives
$$
F_{a\gamma^*\gamma^*}(-Q^2, -Q^2)
\supset \frac{4 f_\pi^2}{f_a \left(Q^2 + \frac{m_a^2}{4}\right)} \operatorname{tr}(Q^2 S)
= \frac{16 f_\pi^2 (4 S_{uu} + S_{dd} + S_{ss})}{9 f_a (4 Q^2 + m_a^2)}.
$$
Matching to `Messerli:2025rnv` Eq. (4.1), $\lim_{Q^2\to\infty} Q^2 F_{a\gamma^*\gamma^*}(-Q^2, -Q^2) = \bar F_{\mathrm{asym}}^a / 3$ (for $c_\gamma(\mu_{\mathrm{had}}) = 0$), gives the bare ($N_f = 3$, un-evolved) asymptotic coefficient:
$$
\boxed{
\bar F_{\mathrm{asym}}^{a,(0)}(m_a)
= 12 \frac{f_\pi^2}{f_a}\operatorname{tr}(Q^2 S)
= -12 \frac{f_\pi^2}{f_a}\operatorname{tr}(Q^2 \widehat c_q^A)
= -6 f_\pi^2 \operatorname{tr}(Q^2 U_a)
= \frac{4 f_\pi^2}{3 f_a}(4 S_{uu} + S_{dd} + S_{ss}).
}
$$

## Isovector, octet, and flavor-singlet decomposition

Introduce the normalized diagonal $U(3)$ generators ($\operatorname{tr}(\lambda^a \lambda^b) = 2\delta^{ab}$),
$$
\lambda^3 = \operatorname{diag}(1, -1, 0), \qquad
\lambda^8 = \frac{1}{\sqrt{3}}\operatorname{diag}(1, 1, -2), \qquad
\lambda^0 = \sqrt{\frac{2}{3}}\operatorname{diag}(1, 1, 1),
$$
and the corresponding axial currents $A_\sigma^a = \bar q \frac{\lambda^a}{2}\gamma_\sigma \gamma_5 q$ with ALP decay-constant projections $\langle 0 | A_\sigma^a | a(p) \rangle = i F_a^a p_\sigma$:
$$
F_a^a = \frac{f_\pi^2}{f_a}\operatorname{tr}(\lambda^a S) = -\frac{f_\pi^2}{f_a}\operatorname{tr}(\lambda^a \widehat c_q^A) = -\frac{f_\pi^2}{2}\operatorname{tr}(\lambda^a U_a), \qquad a \in \{3, 8, 0\}.
$$
Decomposing $Q^2 = \frac{1}{6}\lambda^3 + \frac{1}{6\sqrt{3}}\lambda^8 + \frac{\sqrt{2}}{3\sqrt{3}}\lambda^0$ separates $\bar F_{\mathrm{asym}}^a$ cleanly into non-singlet (scale-invariant) and flavor-singlet (RG-evolving) pieces, plus a source-linear heavy-quark slot $\Delta\bar F_{\mathrm{asym}}^{a,\mathrm{heavy}}$:
$$
\boxed{
\bar F_{\mathrm{asym}}^a(m_a; \mu)
= \bar F_{\mathrm{asym}}^{a,(I=1)}
+ \bar F_{\mathrm{asym}}^{a,(8)}
+ \bar F_{\mathrm{asym}}^{a,(0)}(\mu)
+ \Delta\bar F_{\mathrm{asym}}^{a,\mathrm{heavy}},
}
$$
where
$$
\begin{aligned}
\bar F_{\mathrm{asym}}^{a,(I=1)} &= 2 F_a^3 = 2\frac{f_\pi^2}{f_a}(S_{uu} - S_{dd}),\\
\bar F_{\mathrm{asym}}^{a,(8)} &= \frac{2}{\sqrt{3}} F_a^8 = \frac{2 f_\pi^2}{3 f_a}(S_{uu} + S_{dd} - 2 S_{ss}),\\
\bar F_{\mathrm{asym}}^{a,(0)}(\mu) &= \frac{4\sqrt{2}}{\sqrt{3}} E_0(\mu; \mu_0) F_a^0(\mu_0) = \frac{8 f_\pi^2}{3 f_a} E_0(\mu; \mu_0)(S_{uu} + S_{dd} + S_{ss}),\\
\Delta\bar F_{\mathrm{asym}}^{a,\mathrm{heavy}} &= 6 Q_c^2 F_a^c + 6 Q_b^2 F_a^b = \frac{8}{3} F_a^c + \frac{2}{3} F_a^b.
\end{aligned}
$$
At $E_0 = 1$ and $F_a^{c,b} = 0$, the sum reproduces $\bar F_{\mathrm{asym}}^{a,(0)}(m_a)$ identically.

## Pole-residue checks on $\pi^0$, $\eta$, and $\eta'$

Near any neutral meson pole $P \in \{\pi^0, \eta, \eta'\}$, the spectral representation $S = \mathbb{M}_a^{-1}(C) = \frac{1}{2}\sum_P \frac{\operatorname{tr}(C\lambda_P)}{m_P^2 - m_a^2}\lambda_P$ and mixing overlap $w_P^{(a)} = \frac{f_\pi}{f_a}\frac{\operatorname{tr}(C\lambda_P)}{m_P^2 - m_a^2} + \text{reg.}$ obey
$$
\lim_{m_a \to m_P} (m_P^2 - m_a^2) S = \frac{1}{2}\operatorname{tr}(C\lambda_P)\lambda_P = \frac{1}{2}\frac{f_a}{f_\pi}\left[\lim_{m_a\to m_P}(m_P^2 - m_a^2) w_P^{(a)}\right]\lambda_P.
$$

1. **Exact isospin-limit $\pi^0$ pole ($\lambda_{\pi^0} = \lambda^3$):**
   $$
   \lim_{m_a \to m_{\pi^0}} (m_{\pi^0}^2 - m_a^2) \bar F_{\mathrm{asym}}^a(m_a; \mu)
   = \left[\frac{f_\pi}{f_a}\operatorname{tr}(C\lambda^3)\right] \cdot (+2 f_\pi)
   = \left[\lim_{m_a\to m_{\pi^0}}(m_{\pi^0}^2 - m_a^2) w_{\pi^0}^{(a)}\right] \cdot \bar F_{\mathrm{asym}}^{\pi^0},
   $$
   yielding $\bar F_{\mathrm{asym}}^{\pi^0} = +2 f_\pi$, independent of $E_0(\mu; \mu_0)$ and matching both the sign and normalization of `Messerli:2025rnv` (where $F_{\pi^0\gamma\gamma} = +1/(4\pi^2 f_\pi) > 0$ and $\bar F_{\mathrm{asym}}^{\pi^0} = +2 f_\pi > 0$) and [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md) (where $F_{a\gamma\gamma}(0,0) = +\widehat c_\gamma/(4\pi^2 f_a) \sim +w_{\pi^0}^{(a)}/(4\pi^2 f_\pi)$).

2. **Octet--singlet pole residue ($\lambda_P = \cos\theta_P \lambda^8 + \sin\theta_P \lambda^0$):**
   $$
   \lim_{m_a \to m_P} \frac{\bar F_{\mathrm{asym}}^a(m_a; \mu)}{w_P^{(a)}(m_a)}
   = \frac{2}{\sqrt{3}}\left[f_\pi \cos\theta_P + 2\sqrt{2}\, E_0(\mu; \mu_0)\, f_\pi \sin\theta_P\right]
   = \frac{2}{\sqrt{3}}\left[F_{P,\mathrm{LO}}^8 + 2\sqrt{2}\, F_{P,\mathrm{LO}}^0(\mu)\right],
   $$
   matching `Bali:2021qem` Eq. (5.80) exactly in structure, relative coefficient $2\sqrt{2}$, and overall positive sign.

3. **Numerical LO `Alda:2026nrd` benchmarks ($B_0 m_u = 6568$, $B_0 m_d = 11740$, $B_0 m_s = 235921\,\mathrm{MeV}^2$, $m_0^2 = 0.67124\,\mathrm{GeV}^2$, $f_\pi = 92.32\,\mathrm{MeV}$):**

| Pole $P$ | $m_P^{\mathrm{LO}}$ [MeV] | $F_{P,\mathrm{LO}}^3, F_{P,\mathrm{LO}}^8, F_{P,\mathrm{LO}}^0$ [MeV] | $\bar F_{\mathrm{asym}}^{P,\mathrm{LO}}$ (bare) [MeV] | $\bar F_{\mathrm{asym}}^{P,\mathrm{LO}}$ (2-loop RG, $1\to\infty$) [MeV] | `Messerli:2025rnv` Eq. (4.2) [MeV] | `Bali:2021qem` Eq. (5.80) [MeV] |
|---|---:|---|---:|---:|---:|---:|
| $\pi^0$ | $134.98$ | $+92.30, +1.53, +0.87$ | $189.21$ | $188.81$ | $184.64(20)$ ($2 F_\pi$) | — |
| $\eta$ | $494.10$ | $-1.73, +86.90, +31.13$ | $198.54$ | $184.05$ | $186(13)$ | $160.5(10.0)$ |
| $\eta'$ | $957.78$ | $-0.30, -31.14, +86.91$ | $247.28$ | $206.83$ | $264(13)$ | $230.5(10.1)$ |

All signs agree with `Messerli:2025rnv` and `Bali:2021qem`. The $\sim 10\text{--}20\%$ differences on $\eta$ and $\eta'$ reflect LO $U(3)$ ChPT ($F_8 = F_0 = f_\pi$, single mixing angle) versus NLO/lattice ($F_8 \approx 1.25 f_\pi$, two mixing angles $\theta_8 = -25.8^\circ$, $\theta_0 = -8.1^\circ$).

# Step 3: 2-loop QCD singlet RG evolution and heavy-quark thresholds

In `Bali:2021qem` Sec. 4.1.2 conventions with $a_s(\mu) = \alpha_s(\mu)/\pi$,
$$
\beta(a_s) = \mu^2\frac{\mathrm{d}a_s}{\mathrm{d}\mu^2} = -\beta_0 a_s^2 - \beta_1 a_s^3 - \cdots, \qquad
\gamma_A^s(a_s) = \mu^2\frac{\mathrm{d}\ln Z_A^s}{\mathrm{d}\mu^2} = -\gamma_{A0}^s a_s - \gamma_{A1}^s a_s^2 - \gamma_{A2}^s a_s^3 - \cdots,
$$
with $C_A = 3$, $C_F = 4/3$:
$$
\beta_0 = \frac{1}{4}\left(\frac{11}{3}C_A - \frac{2}{3}N_f\right) = \frac{33 - 2 N_f}{12}, \qquad
\beta_1 = \frac{1}{16}\left[\frac{34}{3}C_A^2 - \left(\frac{10}{3}C_A + 2 C_F\right)N_f\right] = \frac{153 - 19 N_f}{24},
$$
$$
\gamma_{A0}^s = 0, \qquad
\gamma_{A1}^s = \frac{3}{8} C_F N_f = \frac{N_f}{2}, \qquad
\gamma_{A2}^s = \frac{1}{64}\left[\left(\frac{142}{3}C_F C_A - 18 C_F^2\right)N_f - \frac{4}{3}C_F N_f^2\right] = \frac{N_f(177 - 2 N_f)}{72}.
$$
(Note: the printed expression for $\beta_1$ in `Bali:2021qem` Sec. 4.1.2 displays a typographical sign/coefficient $-5/2\,C_F$ in place of $+2 C_F$; the exact QCD coefficient above matches `Bali:2021qem`'s numerical evaluations.)

Because $\gamma_{A0}^s = 0$, integrating $\int_{a_s(\mu_0)}^{a_s(\mu_1)} \frac{\gamma_A^s(a)}{\beta(a)}\,\mathrm{d}a$ gives a finite limit as $\mu_1 \to \infty$ ($a_s \to 0$). At 2-loop anomalous-dimension order (leading nontrivial order),
$$
E_{0,\text{2-loop}}^{(N_f)}(\mu_1, \mu_0)
= \frac{Z_A^{s,(N_f)}(\mu_1)}{Z_A^{s,(N_f)}(\mu_0)}
= \exp\!\left\{ r_1^{(N_f)}\big[a_s^{(N_f)}(\mu_1) - a_s^{(N_f)}(\mu_0)\big] \right\}, \qquad
r_1^{(N_f)} = \frac{\gamma_{A1}^s}{\beta_0} = \frac{6 N_f}{33 - 2 N_f},
$$
with exact rational values $r_1^{(3)} = \frac{2}{3}$, $r_1^{(4)} = \frac{24}{25}$, $r_1^{(5)} = \frac{30}{23}$. Matching continuously across the charm and bottom thresholds $N_f = 3 \to 4$ at $m_c$ and $N_f = 4 \to 5$ at $m_b$ gives, for $\mu > m_b$,
$$
\boxed{
E_{0,\text{2-loop}}^{\mathrm{thr}}(\mu; \mu_0)
= \exp\!\left[ -\frac{2}{3} a_s(\mu_0) - \frac{22}{75} a_s(m_c) - \frac{198}{575} a_s(m_b) + \frac{30}{23} a_s(\mu) \right],
}
$$
and in the asymptotic limit $\mu \to \infty$ ($a_s(\infty) = 0$),
$$
E_{0,\text{2-loop}}^{\mathrm{thr}}(\infty; \mu_0)
= \exp\!\left[ -\frac{2}{3} a_s(\mu_0) - \frac{22}{75} a_s(m_c) - \frac{198}{575} a_s(m_b) \right].
$$
For $\alpha_s^{(5)}(M_Z) = 0.1180$, $m_c = 1.27\,\mathrm{GeV}$, $m_b = 4.18\,\mathrm{GeV}$ (`ParticleDataGroup:2024cfk`), 2-loop $\alpha_s$ running gives $E_{0,\text{2-loop}}^{\mathrm{thr}}(\infty; 1.0\,\mathrm{GeV}) = 0.8575$ and $E_{0,\text{2-loop}}^{\mathrm{thr}}(\infty; 2.0\,\mathrm{GeV}) = 0.8860$. Cross-checking `Bali:2021qem`'s 3-loop $N_f = 3 \to 4$ setup ($\mu_0 = 2\,\mathrm{GeV}$, $\mu_c = 1.51\,\mathrm{GeV}$) yields $E_0 = 0.8971$, reproducing `Bali:2021qem` Eq. (5.80) ($160.5(10.0)\,\mathrm{MeV}$ for $\eta$ and $230.5(10.1)\,\mathrm{MeV}$ for $\eta'$) within $0.3\sigma$.

## Heavy-quark contributions for $c_{c,b}(\mu_{\mathrm{had}}) = 0$ versus $c_{c,b} \neq 0$

For a hadronic-scale purely gluophilic ALP with $c_c(\mu_{\mathrm{had}}) = c_b(\mu_{\mathrm{had}}) = 0$, there is no tree-level ALP--heavy-quark vertex, so the $\mathcal{O}(\alpha_s^0)$ heavy-quark triangle $a \to Q\bar Q \to \gamma^*\gamma^*$ vanishes identically ($F_a^c = F_a^b = 0$ at $\mathcal{O}(\alpha_s^0)$). Gluon-induced heavy-quark axial matrix elements enter only at $\mathcal{O}(\alpha_s^2)$ (and are additionally suppressed by $1/m_Q^2$ below $4 m_Q^2$ and by $1/s_m$ in the dilepton loop). For general UV inputs with nonzero $c_c$ or $c_b$, the linear slot $\Delta\bar F_{\mathrm{asym}}^{a,\mathrm{heavy}} = \frac{8}{3} F_a^c + \frac{2}{3} F_a^b$ records the active-flavor asymptotic weight above $4 m_Q^2$, while finite-mass heavy-quark triangles enter linearly as separate perturbative contributions.

# Step 4: Symbolic verification of `Messerli:2025rnv` Eq. (4.7)

The unnormalized massive asymptotic double-spectral TFF of `Messerli:2025rnv` Eq. (4.7) is
$$
F_a^{\mathrm{asym}}(s_1, s_2; s_m, m_a)
= -\frac{\bar F_{\mathrm{asym}}^a}{m_a^4} \int_{2 s_m}^\infty \mathrm{d}v \left[ \frac{s_2}{v - s_1}\left(\frac{1}{v - s_1 - s_2} - \frac{1}{s_1 - s_2}\right) f_a^{\mathrm{asym}}(v, s_1) + (s_1 \leftrightarrow s_2) \right],
$$
$$
f_a^{\mathrm{asym}}(v, s) = \frac{(v - 2s)^2 - m_a^2 v}{\sqrt{(v - 2s)^2 - 2 m_a^2 v + m_a^4}} + 2s - v.
$$
SymPy establishes all five properties analytically (and unit tests cross-check each against numerical quadrature):

- **(a) Exact massless reduction ($m_a \to 0$):** For $v - 2s > 0$, expanding $f_a^{\mathrm{asym}}(v, s)$ in $m_a$ cancels $\mathcal{O}(m_a^0)$ and $\mathcal{O}(m_a^2)$ identically, giving
  $$
  f_a^{\mathrm{asym}}(v, s) = \frac{2 m_a^4\, s(v - s)}{(v - 2s)^3} + \mathcal{O}(m_a^6).
  $$
  The $m_a^4$ cancels the prefactor, the $(v - s_i)$ denominators cancel, and the integrand reduces to $\frac{8 s_1 s_2}{(v - 2s_1)^2(v - 2s_2)^2}$. Substituting $v = 2x$ ($\mathrm{d}v = 2\,\mathrm{d}x$) reproduces `Messerli:2025rnv` Eq. (4.5) and `Hoferichter:2018kwz` Eq. (4.9) identically:
  $$
  \lim_{m_a \to 0} F_a^{\mathrm{asym}}(s_1, s_2; s_m, m_a) = \bar F_{\mathrm{asym}}^a \int_{s_m}^\infty \mathrm{d}x\,\frac{s_1 s_2}{(x - s_1)^2(x - s_2)^2}.
  $$

- **(b) Exact vanishing at $s_1 = 0$ or $s_2 = 0$ and $\mathcal{O}(s_1 s_2)$ Taylor expansion:** For $v > m_a^2$ (satisfied across $v \ge 2 s_m$ whenever $m_a^2 < 2 s_m$), $f_a^{\mathrm{asym}}(v, 0) = 0$ identically, so
  $$
  F_a^{\mathrm{asym}}(s_1, 0; s_m, m_a) = F_a^{\mathrm{asym}}(0, s_2; s_m, m_a) = 0, \qquad F_a^{\mathrm{asym}}(0, 0; s_m, m_a) = 0.
  $$
  Thus $F_a^{\mathrm{asym}}$ induces zero shift to $F_{a\gamma\gamma}(0, 0)$ and zero shift to all pure singly-virtual derivatives $\partial_{s_1}^n F_{a\gamma^*\gamma^*}(0,0)$ and $\partial_{s_2}^n F_{a\gamma^*\gamma^*}(0,0)$. Its leading small-virtuality expansion is strictly $\mathcal{O}(s_1 s_2)$:
  $$
  F_a^{\mathrm{asym}}(s_1, s_2; s_m, m_a) = \bar F_{\mathrm{asym}}^a\, c_{11}(s_m, m_a)\, s_1 s_2 + \mathcal{O}(s_i^3),
  $$
  with integrand density $\frac{2(4 v^2 - m_a^4)}{v^2(v - m_a^2)^4}$ and exact closed-form integral
  $$
  c_{11}(s_m, m_a) = \frac{m_a^6 - 4 m_a^4 s_m + 2 m_a^2(m_a^2 - 2 s_m)^2 - 4(m_a^2 - 2 s_m)^3}{m_a^4 s_m (m_a^2 - 2 s_m)^3} + \frac{8}{m_a^6}\ln\!\left(\frac{2 s_m}{2 s_m - m_a^2}\right),
  $$
  satisfying $\lim_{m_a \to 0} c_{11}(s_m, m_a) = \frac{1}{3 s_m^3}$.

- **(c) Symmetric deep-Euclidean limit ($s_1 = s_2 = -Q^2$):** Writing the integrand as $-[h(s_1, s_2) - h(s_2, s_1)]/[m_a^4(s_1 - s_2)]$ proves that $s_1 = s_2$ is a removable singularity. Rescaling $v = Q^2 t$ and taking $Q^2 \to \infty$ (uniformly on $t \ge 2 s_m / Q^2$) yields the dimensionless integrand $8/(t + 2)^4$, whose integral over $(0, \infty)$ is $1/3$:
  $$
  \lim_{Q^2 \to \infty} Q^2 F_a^{\mathrm{asym}}(-Q^2, -Q^2; s_m, m_a) = \frac{1}{3}\bar F_{\mathrm{asym}}^a.
  $$

- **(d) Unequal fixed-$w$ deep-Euclidean limit and singly-virtual non-commutativity:** Setting $s_1 = -Q^2\frac{1+w}{2}$ and $s_2 = -Q^2\frac{1-w}{2}$ with fixed $w \in (-1, 1)$ and rescaling $v = Q^2 t$ gives the $Q^2 \to \infty$ integrand $\frac{8\alpha_1\alpha_2}{(t + 2\alpha_1)^2(t + 2\alpha_2)^2}$ ($\alpha_{1,2} = (1 \pm w)/2$). Integrating over $t \in (0, \infty)$ yields exact agreement with the leading-twist Brodsky--Lepage convolution for $\phi(u) = 6 u(1 - u)$ (`Messerli:2025rnv` Eq. (4.1), `Hoferichter:2018kwz` Eq. (4.3), `Gerardin:2019vio` Eq. (69)):
  $$
  \lim_{Q^2 \to \infty} Q^2 F_a^{\mathrm{asym}}\!\left(-Q^2\frac{1+w}{2}, -Q^2\frac{1-w}{2}; s_m, m_a\right)
  = \bar F_{\mathrm{asym}}^a\left[\frac{1}{w^2} - \frac{1 - w^2}{2 w^3}\ln\!\left(\frac{1+w}{1-w}\right)\right]
  = \frac{\bar F_{\mathrm{asym}}^a}{3}\int_0^1 \mathrm{d}u\,\frac{6 u (1-u)}{u\frac{1+w}{2} + (1-u)\frac{1-w}{2}}.
  $$
  The $w \to 0$ limit gives $\frac{2}{3}\bar F_{\mathrm{asym}}^a$ (consistent with $s_1 = s_2 = -Q^2/2$) and the formal endpoint $w \to \pm 1$ after $Q^2 \to \infty$ gives $\bar F_{\mathrm{asym}}^a$ (matching `Messerli:2025rnv` Eq. (4.3) and the unsubtracted massive light-cone formula Eq. (4.6)). However, taking $s_2 = 0$ first at fixed $s_m > 0$ gives $F_a^{\mathrm{asym}}(-Q^2, 0; s_m, m_a) = 0$ identically: the limits $s_2 \to 0$ and $Q^2 \to \infty$ do not commute, because the boundary subtraction at $s_m > 0$ reserves the singly-virtual asymptotic tail for $F_a^{\mathrm{low}} + F_a^{\mathrm{eff}}$.

- **(e) Exact Bose symmetry and analyticity threshold:** The integrand is manifestly symmetric under $s_1 \leftrightarrow s_2$ (symbolic difference identically zero). The rational denominators $v - s_1$, $v - s_2$, $v - s_1 - s_2$ remain strictly positive for all $s_1, s_2 < s_m$ ($v \ge 2 s_m$). The square-root radicand factors as
  $$
  (v - 2s)^2 - 2 m_a^2 v + m_a^4 = 4\big(s_+(v) - s\big)\big(s_-(v) - s\big), \qquad s_\pm(v) = \frac{v \pm m_a\sqrt{2v - m_a^2}}{2}.
  $$
  Since $\mathrm{d}s_-/\mathrm{d}v = \frac{1}{2}(1 - m_a/\sqrt{2v - m_a^2}) > 0$ for $v > m_a^2$, the lowest branch point over $v \in [2 s_m, \infty)$ is shifted below $s_m$ at finite $m_a > 0$:
  $$
  \boxed{
  s_{\mathrm{thr}}(s_m, m_a) = s_-(2 s_m) = s_m - \frac{m_a}{2}\sqrt{4 s_m - m_a^2}.
  }
  $$
  This reduces to $s_{\mathrm{thr}}(s_m, 0) = s_m$ in the massless limit, remains strictly positive whenever $m_a^2 < 2 s_m$ (for example, $s_{\mathrm{thr}}(1.4\,\mathrm{GeV}^2, 1.0\,\mathrm{GeV}) = 0.328\,\mathrm{GeV}^2 > 0$ at the top of the $m_a \le 1\,\mathrm{GeV}$ window), and guarantees analyticity throughout the spacelike quadrant $s_1, s_2 \le 0$ and for all $s_1, s_2 < s_{\mathrm{thr}}(s_m, m_a)$.

# Verification and reproducibility

Run the deterministic derivation and unit-test suite in `.venv`:

```text
.venv/bin/python scripts/derive_alp_axial_asymptotics.py
.venv/bin/python scripts/derive_alp_axial_asymptotics.py --test
```

All 5 unit tests pass:
1. `test_pion_decay_constant_and_alp_axial_matrix_element`: verifies neutral and charged pion decay constants ($f_\pi$ vs $\sqrt{2} f_\pi$), ALP axial matrix elements in $(\widehat c_q^A, S, U_a)$, and exact basis independence.
2. `test_ope_substitution_u3_decomposition_and_pole_residues`: verifies OPE matching to $\bar F_{\mathrm{asym}}^{a,(0)}$, isovector/octet/singlet decomposition, exact $+2 f_\pi$ $\pi^0$ pole residue, octet--singlet residue matching `Bali:2021qem` Eq. (5.80), and LO `Alda:2026nrd` $\pi^0, \eta, \eta'$ numerical benchmarks.
3. `test_singlet_rg_evolution_and_bali_benchmark`: verifies exact rational 2-loop exponent ratios $r_1^{(3,4,5)} = (2/3, 24/25, 30/23)$, exact QCD $\beta_1$ and 3-loop $\gamma_{A2}^s$, threshold monotonicity, and numerical reproduction of `Bali:2021qem` Eq. (5.80) for $\eta$ and $\eta'$.
4. `test_massive_asymptotic_tff_symbolic_properties`: verifies symbolic properties (a)–(e) of `Messerli:2025rnv` Eq. (4.7).
5. `test_massive_asymptotic_tff_numerical_crosschecks`: verifies `scipy.integrate.quad` evaluations of Eq. (4.7) against the closed-form $\mathcal{O}(s_1 s_2)$ coefficient $c_{11}(s_m, m_a)$, the massless limit Eq. (4.5), Bose symmetry, the symmetric deep-Euclidean limit $1/3$, the unequal fixed-$w$ Brodsky--Lepage formula at multiple $w$ values, and exact vanishing at $s_2 = 0$.

## Singly virtual coefficient and asymptotic branch point

The zero-external-mass, isospin-limit $\pi^0$ form factor in the degenerate, narrow-vector Hypothesis 3 prescription follows from [the mapping](alp-kampf-tff-mapping.md). The unevolved axial coefficient and massive branch-point formula follow from the derivation above [@Messerli:2025rnv]. The [sensitivity calculation](../../../scripts/derive_u3_vvp_coupling_sensitivity.py) takes the large-$Q^2$ limit at zero second virtuality and divides by the axial coefficient, giving

$$
F_{\pi^0\gamma^*\gamma}(-Q^2,0)
=\frac{N_c}{12\pi^2f_\pi}\frac{M_V^2}{M_V^2+Q^2},\qquad
\frac{\lim_{Q^2\to\infty}Q^2F_{\pi^0\gamma^*\gamma}(-Q^2,0)}{\bar F^{\pi^0}_{\rm asym}}
=\frac{N_cM_V^2}{24\pi^2f_\pi^2},\qquad
\bar F^{\pi^0}_{\rm asym}=2f_\pi.
$$

For $N_c=3$ and $M_V=0.77526\,\mathrm{GeV}$, the ratio is $0.880114$ for $f_\pi=0.093\,\mathrm{GeV}$ and $0.893127$ for $f_\pi=0.09232\,\mathrm{GeV}$. The comparison assumes the unevolved axial coefficient and has no dressing or singlet evolution. A dressed calculation or an evolved singlet contribution needs its own normalization comparison.

For the massive asymptotic prescription,

$$
s_{\rm thr}^{\rm asym}=s_m-\frac{m_a}{2}\sqrt{4s_m-m_a^2}.
$$

At $m_a=1\,\mathrm{GeV}$, $\sqrt{s_{\rm thr}^{\rm asym}}=0.524695\,\mathrm{GeV}$ for $s_m=1.3\,\mathrm{GeV}^2$ and $0.618034\,\mathrm{GeV}$ for $s_m=1.5\,\mathrm{GeV}^2$. Both lie below $M_\rho$. The excess of $s_m$ above the lower bound $5m_a^2/4$, divided by that bound, is $4\%$ and $20\%$, respectively. At equality the branch point is $m_a^2/4$.

Run `.venv/bin/python scripts/derive_u3_vvp_coupling_sensitivity.py` for the symbolic expressions and numerical values. The `--test` option checks both limits.
