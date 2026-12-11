---
title: Cheng:2014rka leading-order spacelike scalar pion form factor in $k_T$ factorization
status: literature
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Cheng:2014rka]
provenance: literature
---

# Leading-order spacelike scalar pion form factor (Cheng:2014rka)

Equation numbers are those of the compiled arXiv v-latest source (`memory/sources/Cheng:2014rka/tex/cheng1504.tex`, NPB 896 (2015) 255); they were obtained by compiling the source.

## Setup

- Process: $\pi(p_2)\to\pi(p_3)$ with a scalar vertex (the symbol $\bullet$ in Fig. 1), $q^2=(p_2-p_3)^2=-2p_2\cdot p_3\equiv-Q^2<0$; antiquark momenta $k_2=(x_2p_2^+,0,\mathbf k_{2T})$, $k_3=(0,x_3p_3^-,\mathbf k_{3T})$ [Cheng:2014rka, Sect. II.A, equations before Eq. (6)]. Only the two diagrams of Fig. 1 (vertex on the quark line) are computed; the two with the vertex on the antiquark line follow by $x_2\leftrightarrow x_3$ [Cheng:2014rka, text before Eq. (17)].
- The paper does not define $F$ through a matrix element such as $\langle\pi|\bar qq|\pi\rangle$; the form factor is defined by the convolution formulas below (Eq. (14)). Its normalization is therefore fixed only by those formulas.
- Small-$x$ hierarchy assumed in the analytic calculation: $Q^2\gg x_1Q^2\sim x_2Q^2\gg x_1x_2Q^2\gg\mathbf k_{1T}^2\sim\mathbf k_{2T}^2$ [Cheng:2014rka, Eq. (6)].

## Pion wave functions with twist-2 and twist-3 parts

- Projectors [Cheng:2014rka, Eqs. (10), (11)]:
  $$\Phi_\pi(p_2,x_2)=\frac1{\sqrt6}\Big\{\not p_2\gamma_5\,\phi^A_\pi(x_2)+m_{0\pi}\gamma_5\big[\phi^P_\pi(x_2)-(\not n_-\not n_+-1)\phi^T_\pi(x_2)\big]\Big\},$$
  and the analogous $\Phi_\pi(p_3,x_3)$ with $\gamma_5\not p_3$; $\phi^A$ is twist 2, $\phi^P,\phi^T$ are twist 3. They cite the standard twist-3 literature (including [Braun:1989iv]) for these structures.
- Chiral mass $m_{0\pi}=1.74$ GeV, and $\rho_\pi=m_\pi/m_{0\pi}$ [Cheng:2014rka, text before Eq. (10) and Eq. (20)]. The paper does not write $m_{0\pi}=m_\pi^2/(m_u+m_d)$ explicitly; that identification is the standard one (see [Braun:1989iv] extract) and is not checked here against this source.
- Parametrizations [Cheng:2014rka, Eq. (19), block of three lines]: $\phi^A_\pi(x)=\frac{3f_\pi}{\sqrt6}x(1-x)[1+a_2^\pi C_2^{3/2}+a_4^\pi C_4^{3/2}]$; $\phi^P_\pi(x)=\frac{f_\pi}{2\sqrt6}[1+(30\eta_3-\frac52\rho_\pi^2)C_2^{1/2}+\dots]$; $\phi^T_\pi(x)=\frac{f_\pi}{2\sqrt6}(1-2x)[1+\dots]$. So $\phi^P_\pi\to f_\pi/(2\sqrt6)\neq0$ at the endpoints $x\to0,1$, while $\phi^A_\pi\propto x(1-x)$. Inputs $f_\pi=0.13$ GeV, $a_2^\pi=0.25\pm0.015$, $a_4^\pi=-0.015$, $\eta_3=0.015$, $\omega_3=-3.0$ [Eq. (20) and text after Eq. (19)].

## Hard-scattering amplitude and twist structure

- Leading-order amplitude for diagram (a) [Cheng:2014rka, Eq. (12)]:
  $$H^{(0)}_a(x_2,x_3,Q^2)=\frac{8\pi\alpha_sC_F\,m_{0\pi}Q^2}{(p_3-k_2)^2(k_2-k_3)^2}\Big\{2\phi^A_\pi(x_2)\phi^P_\pi(x_3)+x_2\big[\phi^P_\pi(x_2)-\phi^T_\pi(x_2)\big]\phi^A_\pi(x_3)\Big\}.$$
  Diagram (b) is Eq. (17) with $x_2\leftrightarrow x_3$.
- Statement: "The LO hard kernel $H^{(0)}$ only receive the contributions from the two cross productions of the DA's with different twists for the initial and final pion wave function, because of the nature of the scalar current in the vertex" [Cheng:2014rka, item 1 of the list after Eq. (20)]. Hence twist-2 $\times$ twist-2 ($\phi^A\phi^A$) does not appear, and there is an overall factor $m_{0\pi}$ from the twist-3 projector. The paper gives no further argument (for example in terms of chirality); the reason offered is the scalar vertex.
- The first term, $\propto\phi^A(x_2)\phi^P(x_3)$, dominates: more than 90 percent of the total for $1<Q^2<30$ GeV$^2$ (item 2 after Eq. (20), Fig. 3).

## Resummed expression

- $$Q^2F(Q^2)\big|_{\rm LO}=8\pi m_{0\pi}C_FQ^4\!\int\!dx_2dx_3\!\int\!b_2db_2\,b_3db_3\,\Big\{2\phi^A_\pi(x_2)\phi^P_\pi(x_3)S_t(x_3)+x_2[\phi^P_\pi(x_2)-\phi^T_\pi(x_2)]\phi^A_\pi(x_3)\Big\}\,\alpha_s(t)\,e^{-2S_\pi(t)}\,h(x_2,x_3,b_2,b_3)$$
  [Cheng:2014rka, Eq. (14)], with $h=K_0(\sqrt{x_2x_3}\,Qb_2)[\theta(b_2-b_3)I_0(\sqrt{x_3}Qb_3)K_0(\sqrt{x_3}Qb_2)+(b_2\leftrightarrow b_3)]$ [Eq. (15)], and scales $\mu=\mu_f=t=\max(\sqrt{x_2}Q,\sqrt{x_3}Q,1/b_2,1/b_3)$ [Eq. (16)]. $S_\pi$ is the Sudakov factor and $S_t$ the threshold-resummation function, taken from earlier work (not reproduced in this paper), with $c=0.4$ in $S_t$.
- The $\alpha_s$ used is $\alpha_s(t)$ evaluated at the scale of Eq. (16); the value of $\Lambda_{\rm QCD}$ is not stated in this paper. The main contribution comes from $x_2,x_3\sim0.1$ [text after Fig. 3].
