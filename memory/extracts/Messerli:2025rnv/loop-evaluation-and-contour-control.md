---
title: Dilepton loop evaluation, momentum integration, and hadronic cuts
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Messerli:2025rnv]
provenance: literature
---

# Passarino--Veltman dispersive integral kernel and contour treatment

The auditable source is `memory/sources/Messerli:2025rnv/Eta_etap_dilepton_v2.tex` (section-based equation numbering). Rather than performing a manual Wick rotation with pole-crossing subtractions in the complex $k_0$ plane, `Messerli:2025rnv` casts every component of the transition form factor into a dispersive (propagator) form so that the Minkowski loop integral in Eq. (2.1) reduces analytically to standard one-loop scalar Passarino--Veltman functions ($B_0, C_0$) whose Feynman-parameter / analytic definitions encode the causal $+i\epsilon$ prescription directly.

For the double-spectral TFF Eq. (2.11) / (3.4), the reduced amplitude becomes [@Messerli:2025rnv, Eqs. (2.12)--(2.14), (3.6) (`Al_disp`, `Eq:kernel_func`, `loop_functions`, `Eq:A_disp`)]:
$$
\mathcal{A}_\ell^{\text{disp}}(q^2) = \frac{2}{\pi^2}\int_{4M_\pi^2}^{\Lambda^2}\mathrm{d}x\int_{4M_\pi^2}^{\Lambda^2}\mathrm{d}y\,\frac{\tilde\rho_P(x,y)}{xy}K_\ell^{\text{disp}}(x,y),
$$
where the symmetric integral kernel $K_\ell^{\text{disp}}(x,y)$ is
$$
\begin{aligned}
K_\ell^{\text{disp}}(x,y) &= \frac{2i}{\pi^2 q^2}\int\mathrm{d}^4k\,\frac{q^2 k^2 - (q\cdot k)^2}{k^2(q-k)^2[(p-k)^2-m_\ell^2]}\frac{xy}{(k^2-x)[(q-k)^2-y]}\\
&= \frac{1}{2q^2}\Big(x\bar B_0(y,m_\ell) + y\bar B_0(x,m_\ell)\Big) + L(x,y) - L(x,0) - L(0,y) + L(0,0),
\end{aligned}
$$
with $L(x,y) = \frac{\lambda(x,y,q^2)}{2q^2}C_0(q^2,m_\ell,x,y)$, $\lambda(x,y,z) = x^2+y^2+z^2-2(xy+xz+yz)$, and standard Minkowski scalar integrals
$$
\begin{aligned}
\bar B_0(x,m_\ell) &= \frac{1}{i\pi^2}\int\frac{\mathrm{d}^4k}{(k^2-x)[(p-k)^2-m_\ell^2]} - (x\to 0)\\
&= -\int_0^1\mathrm{d}u\,\log\!\left[1 + \frac{x}{m_\ell^2}\frac{1-u}{u^2}\right] = \frac{x}{2m_\ell^2}\left[\log\frac{m_\ell^2}{x} - \sigma_\ell(x)\log\big[y_\ell(x)\big]\right],\\
C_0(q^2,m_\ell,x,y) &= \frac{1}{i\pi^2}\int\frac{\mathrm{d}^4k}{(k^2-x)[(q-k)^2-y][(p-k)^2-m_\ell^2]} = -\int_0^1\mathrm{d}u\int_0^{1-u}\mathrm{d}v\,\big[\Delta(x,y,u,v)\big]^{-1},\\
\Delta(x,y,u,v) &= u x + v y - u v q^2 + (1-u-v)^2 m_\ell^2,
\end{aligned}
$$
with $q^2 = M_P^2$, $\sigma_\ell(x)=\sqrt{1-4m_\ell^2/x}$, and $y_\ell(x)=\frac{1-\sigma_\ell(x)}{1+\sigma_\ell(x)}$.

For narrow VMD poles ($\tilde\rho(x,y)=\pi^2 x\delta(x-M_V^2)y\delta(y-M_V^2)$), this collapses to algebraic evaluations of the same integral kernel [@Messerli:2025rnv, Eqs. (3.9), (3.17) (`Eq:AI0_zerow`)]:
$$
\mathcal{A}_\ell^{(I=0)}(q^2) = \sum_{V\in\{\omega,\phi\}} w_{\eta^{(\prime)}V\gamma}K_\ell^{\text{disp}}(M_V^2,M_V^2),
$$
$$
\mathcal{A}_\ell^{\text{eff}\,(A)}(q^2) = g_{\text{eff}}K_\ell^{\text{disp}}(M_{\text{eff}}^2,M_{\text{eff}}^2),
\qquad
\mathcal{A}_\ell^{\text{eff}\,(B)}(q^2) = \sum_{V\in\{\rho',\rho''\}} g_V K_\ell^{\text{disp}}(M_V^2,M_V^2).
$$
For the finite-width dispersive $\phi$ test, the amplitude is evaluated via the spectral double integral [@Messerli:2025rnv, Eq. (3.15)]:
$$
\mathcal{A}_\ell^\phi(q^2) = \frac{w_{\eta^{(\prime)}\phi\gamma}}{(\pi P_\phi^{\text{disp}}(0))^2}\int_{(M_\rho+M_\pi)^2}^\infty\mathrm{d}x\int_{(M_\rho+M_\pi)^2}^\infty\mathrm{d}y\,\frac{K_\ell^{\text{disp}}(x,y)}{xy}\operatorname{Im}\big[P_\phi^{\text{disp}}(x)\big]\operatorname{Im}\big[P_\phi^{\text{disp}}(y)\big].
$$

# Asymptotic loop evaluation: massless and finite-$M_P^2$ forms

## Massless asymptotic integral ($M_P\to 0$ in TFF)

Inserting the massless asymptotic TFF Eq. (2.15) into Eq. (2.1) yields the Feynman-parameter form [@Messerli:2025rnv, Eq. (2.16) (`A_ell_asym`)]:
$$
\mathcal{A}_\ell^{\text{asym}}(q^2) = -\frac{\bar F_{\text{asym}}^P}{F_{P\gamma\gamma}}\int_{s_m}^\infty\mathrm{d}x\int_0^1\mathrm{d}u\int_0^{1-u}\mathrm{d}v\, uv\left[\frac{3}{[\Delta(x,x,u,v)]^2} + \frac{(1-u-v)^2(q^2-4m_\ell^2)}{[\Delta(x,x,u,v)]^3}\right].
$$
Passarino--Veltman and IBP reduction expresses this in terms of Package-X scalar functions $C_0(M_P^2,m_\ell,x,x)=\texttt{ScalarC0}[m_\ell^2,m_\ell^2,M_P^2,\sqrt{x},m_\ell,\sqrt{x}]$ and $\tilde B_0(p^2,m_1^2,m_2^2)=\texttt{DiscB}[p^2,m_1,m_2]$ [@Messerli:2025rnv, Sec. 4.2, Eqs. (4.8)--(4.9) (`F_P_asym_standard_loop`)]:
$$
\begin{aligned}
\mathcal{A}_\ell^{\text{asym}} &= -\frac{\bar F_{\text{asym}}^P}{2M_P^2 F_{P\gamma\gamma}}\int_{s_m}^\infty\mathrm{d}x\Bigg\{2C_0(M_P^2,m_\ell,x,x) + \frac{1}{m_\ell^2}\log\frac{x}{m_\ell^2}\\
&\quad - \frac{x^4 - 2x^2 m_\ell^2(5x-M_P^2) + 2m_\ell^4(16x^2-6xM_P^2+M_P^4) - 8m_\ell^6(4x-M_P^2)}{(x-4m_\ell^2)[x^2-m_\ell^2(4x-M_P^2)]^2}\,2\tilde B_0(m_\ell^2,m_\ell^2,x)\\
&\quad + \frac{4x^3(x-M_P^2) - m_\ell^2(4x-M_P^2)(4x^2-6xM_P^2+M_P^4)}{(4x-M_P^2)[x^2-m_\ell^2(4x-M_P^2)]^2}\,\tilde B_0(M_P^2,x,x)\\
&\quad + \frac{8x^2-6xM_P^2+M_P^4}{(4x-M_P^2)[x^2-m_\ell^2(4x-M_P^2)]}\Bigg\},
\end{aligned}
$$
with $\tilde B_0(m_\ell^2,m_\ell^2,x)=-\frac{x}{2m_\ell^2}\sigma_\ell(x)\log[y_\ell(x)]$ and $\tilde B_0(M_P^2,x,x)=2\sqrt{\frac{4x}{M_P^2}-1}\left(\arctan\sqrt{\frac{4x}{M_P^2}-1}-\frac{\pi}{2}\right)$.

## Finite-$M_P^2$ asymptotic loop integral

To evaluate the massive asymptotic TFF Eq. (4.7) inside the loop integral, `Messerli:2025rnv` recasts the square-root function $f_P^{\text{asym}}(v,q^2)$ into propagator form [@Messerli:2025rnv, Eq. (4.10)]:
$$
f_P^{\text{asym}}(v,q^2) = 2q^2 - v + \frac{1}{2\pi}\int_{-1}^1\frac{\mathrm{d}x}{\sqrt{1-x^2}}\frac{(v-2q^2)^2 - M_P^2 v}{v_x^+ - q^2},
\qquad
v_x^\pm = \frac{v \pm M_P x\sqrt{2v-M_P^2}}{2}.
$$
Substituting into Eq. (2.1) and reducing yields [@Messerli:2025rnv, Eqs. (4.11)--(4.13) (`A_asym_massive`, `coefficients`)]:
$$
\begin{aligned}
\mathcal{A}_{\ell,P}^{\text{asym}} &= \frac{\bar F_{\text{asym}}^P}{64\pi M_P^4 F_{P\gamma\gamma}}\int_{2s_m}^\infty\mathrm{d}v\int_{-1}^1\frac{\mathrm{d}x}{\sqrt{1-x^2}}\Bigg\{b(x,v)B_0(m_\ell^2,m_\ell^2,v_x^+)\\
&\quad + c_1(x,v)C_0\!\left(m_\ell^2,\frac{M_P^2}{4},m_\ell^2-\frac{M_P^2}{4},m_\ell^2,v_x^+,\frac{2v-M_P^2}{4}\right)
+ c_2(x,v)C_0\big(m_\ell^2,m_\ell^2,M_P^2,v_x^+,m_\ell^2,v_x^+\big)\\
&\quad + c(v)\Bigg[2C_0\big(m_\ell^2,m_\ell^2,M_P^2,0,m_\ell^2,v\big)
- C_0\!\left(m_\ell^2,\frac{M_P^2}{4},m_\ell^2-\frac{M_P^2}{4},m_\ell^2,0,\frac{2v-M_P^2}{4}\right)\\
&\qquad\qquad - C_0\!\left(m_\ell^2,\frac{M_P^2}{4},m_\ell^2-\frac{M_P^2}{4},m_\ell^2,v,\frac{2v-M_P^2}{4}\right)\Bigg]\Bigg\},
\end{aligned}
$$
with $C_0(p_1^2,p_2^2,p_3^2,m_1^2,m_2^2,m_3^2)=\texttt{ScalarC0}[p_1^2,p_2^2,p_3^2,m_1,m_2,m_3]$ and
$$
\begin{aligned}
b(x,v) &= -\frac{32x M_P}{v_x^+ v_x^-}\sqrt{2v-M_P^2}\big[v(1-2x^2)+x^2 M_P^2\big],\\
c_1(x,v) &= \frac{16 M_P^2}{v_x^+ v_x^-}(x^2-1)(2v-M_P^2)\big[v(1-2x^2)+x^2 M_P^2\big],\\
c_2(x,v) &= \frac{16 M_P^2}{v_x^+ v_x^-}\sqrt{2v-M_P^2}\big(\sqrt{2v-M_P^2}+2M_P x\big)\big[v(1-2x^2)+x^2 M_P^2\big],\\
c(v) &= \frac{32 v^3 - 308 M_P^2 v^2 + 32 M_P^4 v + M_P^6}{v^2}.
\end{aligned}
$$
Because $b(x,v)$ is odd in $x$, all $x$-independent UV terms in $B_0$ cancel, allowing the replacement $B_0(m_\ell^2,m_\ell^2,v_x^+)\to\texttt{DiscB}[m_\ell^2,m_\ell,\sqrt{v_x^+}] - (1-\frac{v_x^+}{2m_\ell^2})\log\frac{m_\ell^2}{v_x^+} + \log\frac{v}{v_x^+}$ (Eq. (4.13)). Numerically, the substitution $x=\sin t$ removes the endpoint square-root singularities at $x=\pm 1$. As a validation against small-$m_\ell$ cancellations (where $c(v)$ cancels identically at $m_\ell\to 0$ and the $1/M_P^4$ prefactor cancels), `Messerli:2025rnv` derives the analytical $m_\ell=0$ expansion [@Messerli:2025rnv, Eq. (4.14) (`expansion`)]:
$$
\mathcal{A}_{\ell,P}^{\text{asym}}\Big|_{m_\ell=0} = -\frac{\bar F_{\text{asym}}^P}{F_{P\gamma\gamma}}\frac{1}{s_m}\left[\frac{1}{4} + \frac{49 M_P^2}{360 s_m} + \frac{23 M_P^4}{288 s_m^2} + \frac{1427 M_P^6}{28800 s_m^3} + \frac{4363 M_P^8}{134400 s_m^4} + \mathcal{O}\!\left(\frac{M_P^{10}}{s_m^5}\right)\right].
$$
For representative parameters ($s_m^\eta=1.4\,\mathrm{GeV}^2$, $s_m^{\eta'}=1.5\,\mathrm{GeV}^2$, upper cutoff $\Lambda^2=10^3\,\mathrm{GeV}^2$ in $v$), including $M_P^2$ shifts $\mathcal{A}^{\text{asym}}$ from $-0.1278\to -0.1374$ ($\eta\to e^+e^-$), $-0.1264\to -0.1358$ ($\eta\to\mu^+\mu^-$), $-0.1487\to -0.1957$ ($\eta'\to e^+e^-$), and $-0.1466\to -0.1913$ ($\eta'\to\mu^+\mu^-$) [@Messerli:2025rnv, Table 1 (`tab:asymptotic`)].

# Hadronic cuts beyond $\gamma\gamma$, $Z$-exchange, and final SM amplitudes

Because the dispersive representation retains timelike singularities ($2\pi\gamma$, $3\pi\gamma$ intermediate states), $K_\ell^{\text{disp}}(x,y)$ automatically generates non-$\gamma\gamma$ absorptive parts whenever $x<M_P^2$ or $y<M_P^2$. The two-photon cut $\operatorname{Im}_{\gamma\gamma}\mathcal{A}_\ell(q^2)$ (Eqs. (2.8)--(2.9)) arises from the $L(0,0)$ piece of Eq. (2.13) and is fixed directly from normalization (with Eq. (5.3) ensuring numerical consistency of the double-spectral integral), while additional hadronic cuts reduce $|\operatorname{Im}\mathcal{A}_\ell|$ relative to the naive $\gamma\gamma$ unitarity bound [@Messerli:2025rnv, Sec. 5.1, Eq. (5.1) (`Im_parts`), Table 2 (`tab:ReImA`)]:

| Channel | $\operatorname{Im}_{\gamma\gamma}\mathcal{A}_\ell$ | $\operatorname{Im}\mathcal{A}_\ell$ (full) | $\operatorname{Re}\mathcal{A}_\ell$ (incl. $\mathcal{A}_\ell^Z$) | $\mathrm{Br}[P\to\ell^+\ell^-]$ (Table 3) |
|---|---|---|---|---|
| $\eta\to e^+e^-$ | $-21.92$ | $-21.836(3)$ | $31.25(15)$ | $5.37(4)\times 10^{-9}$ |
| $\eta\to\mu^+\mu^-$ | $-5.47$ | $-5.449(1)$ | $-1.21(10)$ | $4.54(4)\times 10^{-6}$ |
| $\eta'\to e^+e^-$ | $-23.68$ | $-18.865(73)$ | $46.76(24)$ | $1.80(3)\times 10^{-10}$ |
| $\eta'\to\mu^+\mu^-$ | $-7.06$ | $-5.626(22)$ | $3.11(13)$ | $1.22(3)\times 10^{-7}$ |

The small SM $Z$-boson tree-level contribution is included in $\operatorname{Re}\mathcal{A}_\ell$ with $\mathcal{A}_\ell^Z[\eta]=-0.032$ and $\mathcal{A}_\ell^Z[\eta']=+0.032$ [@Messerli:2025rnv, Eqs. (2.5)--(2.7) (`SM_Z`, `SM_Z_num`)].

`Messerli:2025rnv` further demonstrates that a once-subtracted dispersion relation in the decaying pseudoscalar virtuality $q^2$ (retaining only the $\gamma\gamma$ cut and evaluating $\mathcal{A}_\ell(0)$ from the diagonal spacelike TFF $\tilde F(-t,-t)$) breaks down severely for $\eta$ and $\eta'$: it shifts $\operatorname{Re}\mathcal{A}_e[\eta]: 31.25\to 27.80$, $\operatorname{Re}\mathcal{A}_\mu[\eta]: -1.21\to -2.07$, $\operatorname{Re}\mathcal{A}_e[\eta']: 46.76\to 37.59$, and $\operatorname{Re}\mathcal{A}_\mu[\eta']: 3.11\to 1.73$ [@Messerli:2025rnv, Sec. 5.2, Eqs. (5.4)--(5.5) (`Aq2`)]. Matching $\operatorname{Re}\mathcal{A}_\ell$ (minus $\mathcal{A}_\ell^Z$) to one-loop ChPT at $\mu=0.77\,\mathrm{GeV}$ (Eq. (5.6) [`Al_ChPT`]) yields strong lepton-flavor and $U(3)$ breaking in the effective counterterm $\chi^r(\mu)$: $6.23(15)$ ($\eta\to e^+e^-$), $3.64(10)$ ($\eta\to\mu^+\mu^-$), $13.57(24)$ ($\eta'\to e^+e^-$), and $5.78(13)$ ($\eta'\to\mu^+\mu^-$) [@Messerli:2025rnv, Table 6 (`tab:LEC`)].
