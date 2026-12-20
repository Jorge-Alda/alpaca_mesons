---
title: Doubly virtual TFF dispersive decomposition and asymptotic matching
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Messerli:2025rnv, ParticleDataGroup:2024cfk, Omnes:1958hv, CLEO:1997fho, Bali:2021qem]
provenance: literature
---

# Four-component TFF decomposition

The auditable source is `memory/sources/Messerli:2025rnv/Eta_etap_dilepton_v2.tex` (with section-based equation numbering from `jheppub_mod.sty`). `Messerli:2025rnv` decomposes the normalized transition form factor $\tilde F_{\eta^{(\prime)}\gamma^*\gamma^*}(q_1^2,q_2^2) = F_{\eta^{(\prime)}\gamma^*\gamma^*}(q_1^2,q_2^2)/F_{\eta^{(\prime)}\gamma\gamma}$ (defined with $\epsilon^{0123}=+1$ in Eq. (2.4)) into four pieces [@Messerli:2025rnv, Sec. 3, Eq. (3.1) (`Eq:tff_compl`)]:
$$
\tilde F_{\eta^{(\prime)}\gamma^*\gamma^*}(q_1^2,q_2^2) = \tilde F_{\eta^{(\prime)}}^{(I=1)}(q_1^2,q_2^2) + \tilde F_{\eta^{(\prime)}}^{(I=0)}(q_1^2,q_2^2) + \tilde F_{\eta^{(\prime)}}^{\text{eff}}(q_1^2,q_2^2) + \tilde F_{\eta^{(\prime)}}^{\text{asym}}(q_1^2,q_2^2),
$$
with experimental on-shell normalizations [@Messerli:2025rnv, Eq. (3.2) (`F_etagg_etapgg`); `ParticleDataGroup:2024cfk`]:
$$
F_{\eta\gamma\gamma}^{\text{exp}} = 0.2736(48)\,\mathrm{GeV}^{-1}, \qquad F_{\eta'\gamma\gamma}^{\text{exp}} = 0.3437(55)\,\mathrm{GeV}^{-1}.
$$

# Isovector $2\pi$ double-spectral representation

The dominant isovector component is reconstructed via $2\pi$ intermediate states starting from $\eta^{(\prime)}\to 2(\pi^+\pi^-)$ partial-wave amplitudes $f_1(s,t)$ constrained to $\mathcal{O}(p^6)$ chiral scaling, including $a_2(1320)$ tensor-meson exchange as a factorization-breaking left-hand cut and pairwise $\pi\pi$ $P$-wave final-state rescattering via the Omn\`es function $\Omega(s)$ (`Omnes:1958hv`). The resulting $\eta^{(\prime)}\to\pi^+\pi^-\gamma^*$ partial-wave amplitude is written as an unsubtracted dispersion relation [@Messerli:2025rnv, Sec. 3.1, Eq. (3.3) (`Eq:etapipig`)]:
$$
\mathcal{F}_{\eta^{(\prime)}\pi\pi\gamma}(t,k^2) = \frac{1}{96\pi^2}\int_{4M_\pi^2}^{\Lambda^2}\mathrm{d}x\,\frac{x\sigma_\pi^3(x)\big[F_\pi^V(x)\big]^*}{x - k^2 - i\epsilon}\Big[f_1(t,x)\Omega(x) + f_1(x,t)\Omega(t)\Big],
$$
where $\sigma_\pi(s)=\sqrt{1-4M_\pi^2/s}$ and $F_\pi^V(s)=P(s)\Omega(s)$ is the pion vector form factor. The two free parameters (overall normalization/momentum scale and $a_2$-exchange strength) are fitted to real-photon $\eta^{(\prime)}\to\pi^+\pi^-\gamma$ spectra. Because the dispersion relation is kept unsubtracted to preserve asymptotic falloff, the normalization sum rule for $F_{\eta^{(\prime)}\gamma\gamma}$ is violated at the $\sim 10\%$ level and is restored by $\tilde F_{\eta^{(\prime)}}^{\text{eff}}$ [@Messerli:2025rnv, Sec. 3.1].

Applying a second dispersion relation in $t$ and symmetrizing in photon virtualities yields the double-spectral representation enhanced in the $\rho$-resonance region [@Messerli:2025rnv, Eqs. (3.4)--(3.5) (`Eq:TFF_I1`, `Eq:doubspecdens`)]:
$$
\tilde F_{\eta^{(\prime)}}^{(I=1)}(q_1^2,q_2^2) = \frac{1}{\pi^2}\int_{4M_\pi^2}^{\Lambda^2}\mathrm{d}x\int_{4M_\pi^2}^{\Lambda^2}\mathrm{d}y\,\frac{\tilde\rho_{\eta^{(\prime)}}(x,y)}{(x-q_1^2)(y-q_2^2)} + (q_1\leftrightarrow q_2),
$$
$$
\tilde\rho_{\eta^{(\prime)}}(x,y) = \frac{x\sigma_\pi^3(x)}{192\pi F_{\eta^{(\prime)}\gamma\gamma}}\operatorname{Im}\Big\{\big[F_\pi^V(x)\big]^*\mathcal{F}_{\eta^{(\prime)}\pi\pi\gamma}(x,y)\Big\}.
$$
In Sec. 3.1 the dispersive cutoff is noted as $\Lambda^2\in\{1.5, 2.5\}\,\mathrm{GeV}^2$; in Sec. 5.1, `Messerli:2025rnv` notes that in the TFF construction the inner $4\pi$-amplitude cutoff is varied between $2.25\,\mathrm{GeV}^2$ and $6.25\,\mathrm{GeV}^2$, while for the dilepton loop integral the outer double-spectral cutoff must be extended to $4\text{--}10\,\mathrm{GeV}^2$ using the continuation [@Messerli:2025rnv, Sec. 5.1, Eq. (5.3)]:
$$
\tilde\rho_P(x,y)\to \tilde\rho_P(\Lambda^2,y)\frac{\Lambda^2}{x}\quad (x>\Lambda^2),
\qquad
\tilde\rho_P(x,y)\to \tilde\rho_P(\Lambda^2,\Lambda^2)\frac{\Lambda^2(x+\Lambda^2)(y+\Lambda^2)}{2xy(x+y)}\quad (x,y>\Lambda^2),
$$
with effective-pole parameters refitted so that both the TFF normalization and the $L(0,0)$ two-photon imaginary part are reproduced accurately.

# Isoscalar component: narrow poles versus dispersive finite-width check

For the subdominant isoscalar ($I=0$) contribution, `Messerli:2025rnv` uses a zero-width VMD ansatz for $V\in\{\omega,\phi\}$ [@Messerli:2025rnv, Sec. 3.2, Eqs. (3.7)--(3.8) (`Eq:TFF_I0`, `Eq:isosc_weights_values`)]:
$$
\tilde F_{\eta^{(\prime)}\gamma^*\gamma^*}^{(I=0)}(q_1^2,q_2^2) = \sum_{V\in\{\omega,\phi\}}\frac{w_{\eta^{(\prime)}V\gamma}M_V^4}{(M_V^2-q_1^2)(M_V^2-q_2^2)},
$$
with phenomenological weights from $V\to\eta^{(\prime)}\gamma$, $\eta'\to\omega\gamma$, and $V\to e^+e^-$ widths (`ParticleDataGroup:2024cfk`) and signs fixed by $U(3)$ symmetry:
$$
w_{\eta\omega\gamma} = 0.099(7), \qquad w_{\eta\phi\gamma} = -0.188(5), \qquad
w_{\eta'\omega\gamma} = 0.071(2), \qquad w_{\eta'\phi\gamma} = 0.155(4).
$$

To test finite-width effects, `Messerli:2025rnv` replaces each propagator factor by a dispersively improved Breit--Wigner function [@Messerli:2025rnv, Eqs. (3.10)--(3.14)]:
$$
\frac{M_V^2}{M_V^2 - q_i^2} \to \frac{P_V^{\text{disp}}(q_i^2)}{P_V^{\text{disp}}(0)},
\qquad
P_V^{\text{disp}}(k^2) = \frac{1}{\pi}\int_{s_{\text{thr}}}^\infty\mathrm{d}x\,\frac{\operatorname{Im}P_V^{\text{disp}}(x)}{x - k^2 - i\epsilon},
\qquad
\operatorname{Im}P_V^{\text{disp}}(k^2) = \operatorname{Im}\frac{1}{M_V^2 - k^2 - i\sqrt{k^2}\Gamma_V(k^2)}.
$$
Explicitly implemented for the $\phi$ using $\mathcal{D}=\{K^+K^-, K_S^0 K_L^0, \rho\pi\}$ partial widths ($\Gamma_{\phi\to K^+K^-}=2.12\,\mathrm{MeV}$, $\Gamma_{\phi\to K_S^0 K_L^0}=1.43\,\mathrm{MeV}$, $\Gamma_{\phi\to 3\pi+\rho\pi}=0.63\,\mathrm{MeV}$), phase-space factors $\gamma_{\phi\to\rho\pi}(k^2)=\lambda^{3/2}(k^2,M_\rho^2,M_\pi^2)/(k^2)^{3/2}$, $\gamma_{\phi\to\bar KK}(k^2)=(k^2-4M_K^2)^{3/2}/k^2$, and centrifugal barrier scale $p_R=202.4\,\mathrm{MeV}$ for $\bar KK$, the finite-width evaluation is numerically indistinguishable from the narrow-width approximation at the achieved precision, justifying the infinitely narrow treatment of both $\omega$ and $\phi$ [@Messerli:2025rnv, Sec. 3.2].

# Effective higher-state poles

To saturate the exact normalization sum rule $\tilde F_{\eta^{(\prime)}\gamma^*\gamma^*}(0,0)=1$ and describe higher hadronic states above $\sim 1\,\mathrm{GeV}^2$, `Messerli:2025rnv` uses two variants fitted to singly-virtual space-like data ($Q^2\geq 5\,\mathrm{GeV}^2$, including `CLEO:1997fho`) [@Messerli:2025rnv, Sec. 3.3, Eq. (3.16) (`Eq:TFF_eff`)]:
$$
\begin{aligned}
\tilde F_{\eta^{(\prime)}}^{\text{eff}\,(A)}(q_1^2,q_2^2) &= \frac{g_{\text{eff}}M_{\text{eff}}^4}{(M_{\text{eff}}^2-q_1^2)(M_{\text{eff}}^2-q_2^2)},\\
\tilde F_{\eta^{(\prime)}}^{\text{eff}\,(B)}(q_1^2,q_2^2) &= \sum_{V\in\{\rho',\rho''\}}\frac{g_V M_V^4}{(M_V^2-q_1^2)(M_V^2-q_2^2)}.
\end{aligned}
$$
In variant $(A)$, $g_{\text{eff}}$ restores the normalization ($|g_{\text{eff}}|\lesssim 10\%$, negative for $\eta$ and positive for $\eta'$) and $M_{\text{eff}}\in(1.3\text{--}2.2)\,\mathrm{GeV}$ is fitted; in variant $(B)$, $\rho(1450)$ and $\rho(1700)$ masses are fixed from `ParticleDataGroup:2024cfk`, one coupling restores normalization, and the other is fitted [@Messerli:2025rnv, Secs. 3.3, 5.1].

# Asymptotic OPE / light-cone contribution with finite-$M_P^2$ corrections

Starting from the leading conformal light-cone expansion ($\phi_P(u)=6u(1-u)$) [@Messerli:2025rnv, Sec. 4.1, Eqs. (4.1)--(4.3) (`F_asym_BL`, `barF_asym_num`)]:
$$
F_{P\gamma^*\gamma^*}(q_1^2,q_2^2) = -\frac{\bar F_{\text{asym}}^P}{3}\int_0^1\mathrm{d}u\,\frac{\phi_P(u)}{u q_1^2 + (1-u)q_2^2},
$$
which implies $\lim_{Q^2\to\infty} Q^2 F_{P\gamma^*\gamma^*}(-Q^2,-Q^2)=\frac{1}{3}\bar F_{\text{asym}}^P$ and $\lim_{Q^2\to\infty} Q^2 F_{P\gamma^*\gamma^*}(-Q^2,0)=\bar F_{\text{asym}}^P$, `Messerli:2025rnv` uses the superconvergence-sum-rule determinations:
$$
\begin{aligned}
\bar F_{\text{asym}}^\eta &= 0.186(7)_{\text{norm}}(7)_{\text{disp}}(9)_{\text{BL}}[13]_{\text{tot}}\,\mathrm{GeV},\\
\bar F_{\text{asym}}^{\eta'} &= 0.264(5)_{\text{norm}}(5)_{\text{disp}}(11)_{\text{BL}}[13]_{\text{tot}}\,\mathrm{GeV}.
\end{aligned}
$$
In the massless ($M_P\to 0$) limit, rewriting the light-cone formula via the double-spectral density $\rho^{\text{asym}}(q_1^2,q_2^2)=-\pi^2\bar F_{\text{asym}}^P q_1^2 q_2^2\delta''(q_1^2-q_2^2)$ with lower matching scale $s_m$ and boundary subtraction enforcing vanishing singly-virtual limit gives [@Messerli:2025rnv, Eqs. (2.15), (4.4)--(4.5) (`asym`, `double_spectral_density`, `Fasym_massless`)]:
$$
F_{P\gamma^*\gamma^*}^{\text{asym}}(q_1^2,q_2^2) = \bar F_{\text{asym}}^P\int_{s_m}^\infty\mathrm{d}x\,\frac{q_1^2 q_2^2}{(x-q_1^2)^2(x-q_2^2)^2}.
$$
When $M_P^2$ is non-negligible compared to $s_m$ (especially for $\eta'$), keeping the full kinematic denominator in the light-cone integral gives [@Messerli:2025rnv, Eq. (4.6) (`F_asym_BL_mass`)]:
$$
F_{P\gamma^*\gamma^*}(q_1^2,q_2^2) = -\frac{\bar F_{\text{asym}}^P}{3}\int_0^1\mathrm{d}u\,\frac{\phi_P(u)}{u q_1^2 + (1-u)q_2^2 - u(1-u)M_P^2}.
$$
Introducing subtractions that preserve $F_P^{\text{asym}}(q_1^2,q_2^2)=\mathcal{O}(q_1^2 q_2^2)$ at small virtualities produces the massive asymptotic TFF used in the dilepton calculation [@Messerli:2025rnv, Eq. (4.7) (`Eq:TFF_asym`)]:
$$
\begin{aligned}
F_P^{\text{asym}}(q_1^2,q_2^2) &= -\frac{\bar F_{\text{asym}}^P}{M_P^4}\int_{2s_m}^\infty\mathrm{d}v\left[\frac{q_2^2}{v-q_1^2}\left(\frac{1}{v-q_1^2-q_2^2} - \frac{1}{q_1^2-q_2^2}\right)f_P^{\text{asym}}(v,q_1^2) + (q_1^2\leftrightarrow q_2^2)\right],\\
f_P^{\text{asym}}(v,q^2) &= \frac{(v-2q^2)^2 - M_P^2 v}{\sqrt{(v-2q^2)^2 - 2M_P^2 v + M_P^4}} + 2q^2 - v.
\end{aligned}
$$

# Matching scale $s_m$ and uncertainty prescription

`Messerli:2025rnv` fixes the asymptotic matching scales to [@Messerli:2025rnv, Secs. 4.1, 5.1]:
$$
s_m^\eta = 1.4(4)\,\mathrm{GeV}^2, \qquad s_m^{\eta'} = 1.5(3)\,\mathrm{GeV}^2
$$
(with $s_m^{\pi^0}=1.7\,\mathrm{GeV}^2$ used in Table 1 for comparison). Uncertainties are grouped into four quadrature-combined categories [@Messerli:2025rnv, Sec. 5.1, Tables 2--3]:
1. **Dispersive (`disp`)**: maximal deviation from the mean over dispersive variants, including independent variations of the $4\pi$-amplitude cutoff ($2.25\text{--}6.25\,\mathrm{GeV}^2$), the double-spectral loop cutoff ($4\text{--}10\,\mathrm{GeV}^2$ with Eq. (5.3)), the $f_1$ asymptotic matching parameter $s_c\in[1,1.5]\,\mathrm{GeV}^2$, and (for $\eta$) $U(3)$-breaking variation of the left-hand-cut strength.
2. **Brodsky--Lepage (`BL`)**: fit errors on $M_{\text{eff}}$ (variant $(A)$) or the fitted $g_V$ (variant $(B)$, holding normalization fixed), plus the spread between variants $(A)$ and $(B)$.
3. **Asymptotic (`asym`)**: variation of $s_m$ within its assigned range plus variation of $\bar F_{\text{asym}}^P$ between the superconvergence value Eq. (4.2) and the lattice-QCD determination of `Bali:2021qem` (affects only $\operatorname{Re}\mathcal{A}_\ell$).
4. **Isoscalar (`$\omega,\phi$`)**: variation of $w_{\eta^{(\prime)}V\gamma}$ within Eq. (3.8), readjusting effective-pole parameters to keep total TFF normalization fixed.
