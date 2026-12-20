---
title: NNLO axion-meson mixing and doubly virtual TFF formulas in Li:2026xhe
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Li:2026xhe]
provenance: literature
---

# NNLO diagonalization of the quadratic axion--meson Lagrangian

In Sec. III.A and Appendix A of `memory/sources/Li:2026xhe/draft.tex`, `Li:2026xhe` diagonalizes the coupled four-state neutral sector $(\pi^0, \eta_8, \eta_0, a)^T$ through NNLO in $\delta$, keeping $\mathcal{O}(\epsilon)$, $\mathcal{O}(F_0/f_a)$, and mixed $\mathcal{O}(\epsilon F_0/f_a)$ terms in mixing (and $\mathcal{O}(F_0^2/f_a^2)$ in the axion mass).

## Leading-order diagonalization

First, $(\eta_8,\eta_0)^T$ is rotated to $(\mathring\eta,\mathring\eta')^T$ by $\tan 2\theta = -\frac{4\sqrt{2}\Delta^2}{3M_0^2 - 2\Delta^2}$ with $\bar m_\pi^2=2B\hat m$, $\bar m_K^2=B(\hat m+m_s)$, $\Delta^2=\bar m_K^2-\bar m_\pi^2$, and $\bar m_{\eta,\eta'}^2 = \bar m_K^2 + \frac{M_0^2}{2}\mp\frac{1}{2}\sqrt{M_0^4-\frac{4}{3}M_0^2\Delta^2+4\Delta^4}$ [@Li:2026xhe, Eqs. (28), (33)--(35)]. Next, the four-state LO diagonal basis $\eta_A \equiv \bar\Phi = (\bar\pi^0,\bar\eta,\bar\eta',\bar a)^T = V^{(0)}(\pi^0,\mathring\eta,\mathring\eta',a)^T$ is introduced with orthogonal $V^{(0)}$ containing quadratic mixing terms $[V^{(0)}]_{14}=-v_{14}+\frac{1}{2}(v_{12}v_{24}+v_{13}v_{34})$ and $[V^{(0)}]_{41}=v_{14}+\frac{1}{2}(v_{12}v_{24}+v_{13}v_{34})$ [@Li:2026xhe, Eqs. (29)--(32)]. For $m_{a,0}=0$, the LO QCD axion mass squared is [@Li:2026xhe, Eq. (36) (`eq:LO_axion_mass`)]:
$$
\bar m_a^2 = \frac{M_0^2 F_0^2}{6 f_a^2}\left(1 - \frac{c_\theta^2 M_0^2}{\bar m_{\eta'}^2} - \frac{s_\theta^2 M_0^2}{\bar m_\eta^2}\right) + \mathcal{O}(\epsilon^2).
$$

## Three-step NLO+NNLO diagonalization

In the LO basis $\eta_A$, the bilinear Lagrangian through NNLO includes kinetic, mass, and NNLO four-derivative matrices [@Li:2026xhe, Eqs. (38)--(41) (`eq:bilinear_NNLO`)]:
$$
\mathcal{L}_{\mathrm{bil}} = \frac{1}{2}\partial_\mu\eta_A^T\mathcal{K}_A\partial^\mu\eta_A - \frac{1}{2}\eta_A^T\mathcal{M}_A^2\eta_A + \frac{1}{2}\Box\eta_A^T\mathcal{C}_A\Box\eta_A,
$$
where $\mathcal{C}_A \propto \frac{32 C_{12}}{F_0^2}$ enters first at NNLO (Appendix A.1, Eqs. (A.6)--(A.11)), while $\mathcal{K}_A = \mathds{1}+\delta_k^{\mathrm{NLO+NNLO}}$ and $\mathcal{M}_A^2 = \bar{\mathcal{M}}^2 + \delta_{m^2}^{\mathrm{NLO+NNLO}}$ combine NLO tree, NNLO local, mass-re-expression products of NLO LECs, and one-loop $A_0(m^2)=-m^2\log(m^2/\mu^2)$ chiral logs (Appendices A.2--A.3, Eqs. (A.12)--(A.56)).

Diagonalization proceeds in three steps [@Li:2026xhe, Eqs. (42)--(62)]:
1. **Elimination of $\mathcal{C}_A\Box$**: $\eta_A = (\mathds{1}+\frac{1}{2}\mathcal{C}_A\Box)\tilde\eta_A$ shifts the kinetic matrix to $\mathcal{K}_B = \mathcal{K}_A + \frac{1}{2}\{\mathcal{C}_A, \bar{\mathcal{M}}^2\}$ through NNLO (Eqs. (42)--(45)).
2. **Kinetic normalization**: $\eta_B = \sqrt{Z}\tilde\eta_A$ with $\sqrt{Z} = \mathds{1} - D^{(1)} - D^{(2)}$ satisfies $(\sqrt{Z}^{-1})^T\mathcal{K}_B\sqrt{Z}^{-1}=\mathds{1}+\mathcal{O}(\delta^3)$, giving (Eqs. (46)--(50)):
$$
d_{ij}^{(1)} = -\frac{1}{2}\delta_k^{ij,\mathrm{NLO}},
\qquad
d_{ij}^{(2)} = \frac{1}{8}\sum_{\ell=1}^4 \delta_k^{i\ell,\mathrm{NLO}}\delta_k^{\ell j,\mathrm{NLO}} - \frac{1}{2}\delta_k^{ij,\mathrm{NNLO}} - \frac{1}{4}(\bar m_i^2 + \bar m_j^2)\delta_{ij}^\prime.
$$
   The transformed mass matrix $\mathcal{M}_B^2 = (\sqrt{Z}^{-1})^T\mathcal{M}_A^2\sqrt{Z}^{-1} = \bar{\mathcal{M}}^2 + \Delta\mathcal{M}_B^{2,(1)} + \Delta\mathcal{M}_B^{2,(2)}$ receives (Eqs. (51)--(54)):
$$
\Delta\mathcal{M}_B^{2,(1)} = \Delta\mathcal{M}_A^{2,(1)} + \{D^{(1)},\bar{\mathcal{M}}^2\},
$$
$$
\Delta\mathcal{M}_B^{2,(2)} = \Delta\mathcal{M}_A^{2,(2)} + \{D^{(2)}+(D^{(1)})^2,\bar{\mathcal{M}}^2\} + D^{(1)}\bar{\mathcal{M}}^2 D^{(1)} + \{D^{(1)},\Delta\mathcal{M}_A^{2,(1)}\}.
$$
3. **Orthogonal mass diagonalization**: $\eta_P = (\pi^0,\eta,\eta',a)^T = O\eta_B$ with $O = e^\Omega = \mathds{1} + \Omega^{(1)} + \Omega^{(2)} + \frac{1}{2}(\Omega^{(1)})^2 + \mathcal{O}(\delta^3)$ and antisymmetric $\Omega_{ij}=-\omega_{ij}^{(1)}-\omega_{ij}^{(2)}$ ($i<j$) fixes (Eqs. (55)--(60)):
$$
\omega_{ij}^{(1)} = \frac{(\Delta\mathcal{M}_B^{2,(1)})_{ij}}{\bar m_j^2 - \bar m_i^2},
\qquad
\omega_{ij}^{(2)} = \frac{1}{\bar m_j^2 - \bar m_i^2}\left\{(\Delta\mathcal{M}_B^{2,(2)})_{ij} + \big[\Omega^{(1)},\Delta\mathcal{M}_B^{2,(1)}\big]_{ij} + \frac{1}{2}\big[\Omega^{(1)},[\Omega^{(1)},\bar{\mathcal{M}}^2]\big]_{ij}\right\}.
$$

The resulting physical masses squared (Eq. (62)) and full backward transformation $(\pi^0,\eta_8,\eta_0,a)^T = \mathcal{T}\eta_P$ (Eqs. (61), (83)--(84)) are:
$$
m_i^2 = \bar m_i^2 + (\Delta\mathcal{M}_B^{2,(1)})_{ii} + (\Delta\mathcal{M}_B^{2,(2)})_{ii} + \big[\Omega^{(1)},\Delta\mathcal{M}_B^{2,(1)}\big]_{ii} + \frac{1}{2}\big[\Omega^{(1)},[\Omega^{(1)},\bar{\mathcal{M}}^2]\big]_{ii},
$$
$$
\mathcal{T} = R_{\mathrm{LO}}^T\left(\mathds{1}+\frac{1}{2}\mathcal{C}_A\Box\right)\sqrt{Z}^{-1}O^T = \mathcal{T}^{(0)} + \mathcal{T}^{(1)} + \mathcal{T}^{(2)},
$$
$$
\mathcal{T}^{(0)} = R_{\mathrm{LO}}^T, \qquad
\mathcal{T}^{(1)} = R_{\mathrm{LO}}^T\big[D^{(1)}-\Omega^{(1)}\big], \qquad
\mathcal{T}^{(2)} = R_{\mathrm{LO}}^T\Big[D^{(2)}+(D^{(1)})^2 - D^{(1)}\Omega^{(1)} - \Omega^{(2)} + \tfrac{1}{2}(\Omega^{(1)})^2 - \tfrac{1}{2}\mathcal{C}_A\bar{\mathcal{M}}^2\Big],
$$
where applying $\mathcal{C}_A\Box$ to on-shell fields evaluates at NNLO to $-\frac{1}{2}\mathcal{C}_A\bar{\mathcal{M}}^2$. Meson decay constants follow $F_P = F_0[1 + d_P^{(1)} + d_P^{(2)}]$ with $d_P^{(1)}=4L_5 m_P^2/F_0^2$, and $\eta$--$\eta'$ decay constants/angles follow the two-angle parameterization in Eqs. (63)--(66).

# Bare-basis doubly virtual TFFs through NNLO

## Tree-level TFFs (LO + NLO + NNLO local)

From Eqs. (22)--(25), expanding to $\mathcal{O}(\epsilon)$ in the bare basis $(\pi^0,\eta_8,\eta_0,a)^T$ gives [@Li:2026xhe, Sec. IV.A, Eqs. (74)--(78) (`eq:tff_bare_pi_tree`--`eq:tff_bare_axion_tree`)]:
$$
\begin{aligned}
\mathcal{G}_{\pi^0}^{\mathrm{tree}}(q_1^2,q_2^2) &= \frac{1}{4\pi^2 F_0}\left[1 - \frac{1024\pi^2}{9}(3\bar m_\pi^2 + 5\epsilon)L_8^{6,\epsilon} - \frac{512\pi^2}{3}(q_1^2+q_2^2)L_{19}^{6,\epsilon} - \frac{4096\pi^2}{3}\epsilon L_9^{6,\epsilon}\right],\\
\mathcal{G}_{\eta_8}^{\mathrm{tree}}(q_1^2,q_2^2) &= \frac{1}{4\sqrt{3}\pi^2 F_0}\left[1 + \frac{1024\pi^2}{9}(4\bar m_K^2 - 7\bar m_\pi^2 - 3\epsilon)L_8^{6,\epsilon} - \frac{512\pi^2}{3}(q_1^2+q_2^2)L_{19}^{6,\epsilon} + \frac{8192\pi^2}{3}(\bar m_K^2-\bar m_\pi^2)L_9^{6,\epsilon}\right],\\
\mathcal{G}_{\eta_0}^{\mathrm{tree}}(q_1^2,q_2^2) &= \frac{1}{\sqrt{6}\pi^2 F_0}\Bigg[1 - \frac{512\pi^2}{9}(2\bar m_K^2 + 4\bar m_\pi^2 + 3\epsilon)L_8^{6,\epsilon} - 16\pi^2(\tilde L_2 + 2\tilde L_3) - \frac{512\pi^2}{3}(q_1^2+q_2^2)L_{19}^{6,\epsilon}\\
&\qquad\qquad - \frac{1024\pi^2}{3}(2\bar m_K^2 + \bar m_\pi^2)L_9^{6,\epsilon} + 32\pi^2(q_1^2+q_2^2)L_{239} - \frac{128\pi^2}{3}(2\bar m_K^2 + 4\bar m_\pi^2 + 3\epsilon)\Lambda_{442}\Bigg],\\
\mathcal{G}_a^{\mathrm{tree}}(q_1^2,q_2^2) &= -\frac{8}{3 f_a}(\tilde L_2 + 2\tilde L_3) - \frac{64}{9 f_a}(2\bar m_K^2 + 4\bar m_\pi^2 + 3\epsilon)\Lambda_{442}.
\end{aligned}
$$
Order assignment in $\delta$:
- **LO ($\delta=1$, $\boldsymbol{\mathcal{G}}^{(\delta=1)}$)**: WZW constant terms ($1$ inside each meson bracket, $0$ for $a$).
- **NLO ($\delta=2$, $\boldsymbol{\mathcal{G}}^{(\delta=2)}$)**: terms proportional to $L_8^{6,\epsilon}$, $L_{19}^{6,\epsilon}$, and $(\tilde L_2 + 2\tilde L_3)$.
- **NNLO local ($\delta=3$, in $\boldsymbol{\mathcal{G}}^{(\delta=3)}$)**: terms proportional to $L_9^{6,\epsilon}$, $L_{239}$, and $\Lambda_{442}$, plus NNLO shifts from re-expressing NLO tree masses in terms of physical masses. All $\mathcal{O}(N_C p^8)$ local operators are **explicitly neglected** for lack of independent data constraints [@Li:2026xhe, Sec. IV.A, after Eq. (78)].

## One-loop TFFs (NNLO, $\delta=3$)

Including external-field loop wave-function renormalization (with common kaon mass $m_K$, neglecting charged--neutral kaon splitting), the one-loop amplitudes are [@Li:2026xhe, Eqs. (79)--(82) (`eq:tff_bare_loops`)]:
$$
\begin{aligned}
\mathcal{G}_{\pi^0}^{\mathrm{loop}}(q_1^2,q_2^2) &= \frac{1}{1152\pi^4 F_0^3}\left\{3\sum_{i=1}^2\sum_{M=\pi,K}(q_i^2-4m_M^2)B_0(q_i^2;m_M^2,m_M^2) + 15A_0(m_K^2) + 6A_0(m_\pi^2) + 4\big[q_1^2+q_2^2-6(m_K^2+m_\pi^2)\big]\right\},\\
\mathcal{G}_{\eta_8}^{\mathrm{loop}}(q_1^2,q_2^2) &= \frac{1}{1152\sqrt{3}\pi^4 F_0^3}\left\{3\sum_{i=1}^2\sum_{M=\pi,K}(q_i^2-4m_M^2)B_0(q_i^2;m_M^2,m_M^2) - 3A_0(m_K^2) + 24A_0(m_\pi^2) + 4\big[q_1^2+q_2^2-6(m_K^2+m_\pi^2)\big]\right\},\\
\mathcal{G}_{\eta_0}^{\mathrm{loop}}(q_1^2,q_2^2) &= \frac{1}{576\sqrt{6}\pi^4 F_0^3}\left\{3\sum_{i=1}^2\sum_{M=\pi,K}(q_i^2-4m_M^2)B_0(q_i^2;m_M^2,m_M^2) + 24A_0(m_K^2) + 24A_0(m_\pi^2) + 4\big[q_1^2+q_2^2-6(m_K^2+m_\pi^2)\big]\right\},\\
\mathcal{G}_a^{\mathrm{loop}}(q_1^2,q_2^2) &= 0.
\end{aligned}
$$
Here $A_0(m^2)=-m^2\log(m^2/\mu^2)$ (Eq. (A.12)) and $B_0(q^2;m^2,m^2)$ are the finite scalar one- and two-point loop functions.

# Physical TFF assembly and $(q_1^2,q_2^2)$ momentum structure

Denoting by $\mathcal{T}_{\mathrm{rem}}^{(2)}$ the NNLO transformation $\mathcal{T}^{(2)}$ with the external-field loop wave-function renormalization removed (retaining loop-induced mass and mixing shifts), the physical TFF vector $\boldsymbol F = (F_{\pi^0\gamma^*\gamma^*}, F_{\eta\gamma^*\gamma^*}, F_{\eta'\gamma^*\gamma^*}, F_{a\gamma^*\gamma^*})^T$ is assembled order by order as [@Li:2026xhe, Sec. IV.B, Eq. (85) (`eq:tff_physical_orders`)]:
$$
\begin{aligned}
\boldsymbol F^{\mathrm{LO}} &= \mathcal{T}^{(0)T}\boldsymbol{\mathcal{G}}^{(\delta=1)},\\
\boldsymbol F^{\mathrm{NLO}} &= \mathcal{T}^{(0)T}\boldsymbol{\mathcal{G}}^{(\delta=2)} + \mathcal{T}^{(1)T}\boldsymbol{\mathcal{G}}^{(\delta=1)},\\
\boldsymbol F^{\mathrm{NNLO}} &= \mathcal{T}^{(0)T}\boldsymbol{\mathcal{G}}^{(\delta=3)} + \mathcal{T}^{(1)T}\boldsymbol{\mathcal{G}}^{(\delta=2)} + \mathcal{T}_{\mathrm{rem}}^{(2)T}\boldsymbol{\mathcal{G}}^{(\delta=1)}.
\end{aligned}
$$

Key structural properties of $F_{a\gamma^*\gamma^*}(q_1^2,q_2^2)$ in `Li:2026xhe`:
- **Real-photon point $(0,0)$**: receives LO axion--meson mixing, NLO mixing plus bare $L_8^{6,\epsilon}$ and $(\tilde L_2+2\tilde L_3)$ terms, and NNLO mixing plus $L_9^{6,\epsilon}$, $\Lambda_{442}$, and one-loop $A_0(m_M^2)$ / $B_0(0;m_M^2,m_M^2)$ terms.
- **Linear slope in $(q_1^2+q_2^2)$**: generated by $L_{19}^{6,\epsilon}$ (NLO, universal across $\pi^0,\eta_8,\eta_0$), $L_{239}$ (NNLO, $\eta_0$ only), and the one-loop polynomial $+4(q_1^2+q_2^2)$ plus $\mathcal{O}(q_i^2)$ expansion of $(q_i^2-4m_M^2)B_0(q_i^2;m_M^2,m_M^2)$. Notice $\mathcal{G}_a^{\mathrm{tree}}$ and $\mathcal{G}_a^{\mathrm{loop}}$ are completely $q_1^2,q_2^2$-independent, so all virtuality dependence of $F_{a\gamma^*\gamma^*}$ arises from mixing with $\pi^0,\eta_8,\eta_0$.
- **Quadratic $(q_1^2)^2+(q_2^2)^2$ and $q_1^2 q_2^2$ terms**: there are **no local $(q_1^2)^2+(q_2^2)^2$ or $q_1^2 q_2^2$ counterterms** because $\mathcal{O}(N_C p^8)$ operators are omitted. The one-loop amplitude Eqs. (79)--(81) is strictly additive in $q_1^2$ and $q_2^2$, producing nonlinear $(q_1^2)^n+(q_2^2)^n$ dependence and single-photon $\pi\pi/KK$ cuts, but **zero** non-factorizable $q_1^2 q_2^2$ cross-terms. Two-loop chiral logarithms do not occur at NNLO in the large-$N_C$ $\delta$ counting.
