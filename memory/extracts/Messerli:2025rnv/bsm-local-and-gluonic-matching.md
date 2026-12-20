---
title: Local axial, pseudoscalar, and gluonic BSM operator matching in Messerli:2025rnv
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Messerli:2025rnv]
provenance: literature
---

# Effective local quark and gluonic operators

In Section 6 of `memory/sources/Messerli:2025rnv/Eta_etap_dilepton_v2.tex`, `Messerli:2025rnv` parameterizes short-distance BSM contributions to $\eta^{(\prime)}\to\ell^+\ell^-$ through octet/singlet axial-vector, pseudoscalar, and gluonic dimension-six/seven LEFT operators [@Messerli:2025rnv, Sec. 6.1, Eq. (6.1)]:
$$
\mathcal{L}_{\text{BSM}}^{(1)} = \sum_{a=0,8}\left[C_{A,\ell}^a\bar q\frac{\lambda^a}{2}\gamma^\mu\gamma_5 q\,\bar\ell\gamma_\mu\gamma_5\ell + C_{P,\ell}^a\bar q\frac{\lambda^a}{2}i\gamma_5 q\,\bar\ell i\gamma_5\ell\right] + C_{g,\ell}\frac{\alpha_s}{4\pi}G_{\mu\nu}^a\tilde G^{\mu\nu}_a\,\bar\ell i\gamma_5\ell,
$$
with $\lambda^8=\frac{1}{\sqrt{3}}\mathrm{diag}(1,1,-2)$, $\lambda^0=\sqrt{\frac{2}{3}}\mathbf{1}$, and $\lambda^3=\mathrm{diag}(1,-1,0)$.

The hadronic matrix elements and anomalous axial Ward identity are [@Messerli:2025rnv, Eqs. (6.2)--(6.3)]:
$$
\langle 0|\bar q\gamma^\mu\gamma_5 q|P(k)\rangle = i b_q f_P^q k^\mu, \qquad
\langle 0|m_q\bar q i\gamma_5 q|P(k)\rangle = \frac{b_q h_P^q}{2}, \qquad
\langle 0|\frac{\alpha_s}{4\pi}G_{\mu\nu}^a\tilde G^{\mu\nu}_a|P(k)\rangle = a_P,
$$
with $b_u=b_d=1/\sqrt{2}$, $b_s=1$, and
$$
b_q f_P^q M_P^2 = b_q h_P^q - a_P.
$$

# Matching onto the reduced dilepton amplitude $\operatorname{Re}\mathcal{A}_\ell(q^2)$

Using the Ward identity to eliminate $h_P^q$ in favor of $f_P^q$ and $a_P$ gives [@Messerli:2025rnv, Eq. (6.4)]:
$$
\begin{aligned}
\operatorname{Re}\mathcal{A}_\ell(q^2)\big|_{\text{BSM}} &= -\frac{1}{\alpha^2 F_{P\gamma\gamma}}\Bigg[\frac{C_{A,\ell}^8}{2\sqrt{3}}\left(\frac{f_P^u+f_P^d}{\sqrt{2}}-2f_P^s\right) + \frac{C_{A,\ell}^0}{2\sqrt{3}}\left(f_P^u+f_P^d+\sqrt{2}f_P^s\right)\\
&\quad + \frac{M_P^2}{8\sqrt{3}\,m_\ell}\left(C_{P,\ell}^8\left(\frac{f_P^u}{m_u\sqrt{2}}+\frac{f_P^d}{m_d\sqrt{2}}-\frac{2f_P^s}{m_s}\right) + C_{P,\ell}^0\left(\frac{f_P^u}{m_u}+\frac{f_P^d}{m_d}+\frac{\sqrt{2}f_P^s}{m_s}\right)\right)\\
&\quad + \frac{a_P}{2m_\ell}\left(C_{g,\ell} + \frac{C_{P,\ell}^8}{4\sqrt{3}}\left(\frac{1}{m_u}+\frac{1}{m_d}-\frac{2}{m_s}\right) + \frac{C_{P,\ell}^0}{2\sqrt{6}}\left(\frac{1}{m_u}+\frac{1}{m_d}+\frac{1}{m_s}\right)\right)\Bigg].
\end{aligned}
$$
Converting to octet/singlet decay constants $(F_8,\theta_8,F_0,\theta_0)$ (Eqs. (2.6), (6.6)) and introducing the quark-mass-weighted pseudoscalar operator basis $\tilde{\mathcal{L}}_{\text{BSM}}^{(1)} = \sum_{a=0,8}\tilde C_{P,\ell}^a \bar q\mathcal{M}_q\frac{\lambda^a}{2}i\gamma_5 q\,\bar\ell i\gamma_5\ell$ with $m_u=m_d\equiv\hat m$ [@Messerli:2025rnv, Eqs. (6.7)--(6.9) (`tilde_basis`, `ReAell_BSM`)]:
$$
\hat m(\tilde C_{P,\ell}^8 + \sqrt{2}\tilde C_{P,\ell}^0) = C_{P,\ell}^8 + \sqrt{2}C_{P,\ell}^0,
\qquad
m_s(\sqrt{2}\tilde C_{P,\ell}^8 - \tilde C_{P,\ell}^0) = \sqrt{2}C_{P,\ell}^8 - C_{P,\ell}^0,
$$
yields the compact expressions
$$
\begin{aligned}
\operatorname{Re}\mathcal{A}_\ell(q^2)\big|_{\text{BSM}}^\eta &= -\frac{1}{\alpha^2 F_{\eta\gamma\gamma}}\Bigg[C_{A,\ell}^8 F_8\cos\theta_8 - C_{A,\ell}^0 F_0\sin\theta_0 + \frac{a_\eta}{2m_\ell}\left(C_{g,\ell} + \frac{\sqrt{6}}{4}\tilde C_{P,\ell}^0\right)\\
&\qquad\qquad\qquad + \frac{M_\eta^2}{4m_\ell}\left(\tilde C_{P,\ell}^8 F_8\cos\theta_8 - \tilde C_{P,\ell}^0 F_0\sin\theta_0\right)\Bigg],\\
\operatorname{Re}\mathcal{A}_\ell(q^2)\big|_{\text{BSM}}^{\eta'} &= -\frac{1}{\alpha^2 F_{\eta'\gamma\gamma}}\Bigg[C_{A,\ell}^8 F_8\sin\theta_8 + C_{A,\ell}^0 F_0\cos\theta_0 + \frac{a_{\eta'}}{2m_\ell}\left(C_{g,\ell} + \frac{\sqrt{6}}{4}\tilde C_{P,\ell}^0\right)\\
&\qquad\qquad\qquad + \frac{M_{\eta'}^2}{4m_\ell}\left(\tilde C_{P,\ell}^8 F_8\sin\theta_8 + \tilde C_{P,\ell}^0 F_0\cos\theta_0\right)\Bigg].
\end{aligned}
$$
In the $\pi^0$ limit ($f_\pi^u=-f_\pi^d=\sqrt{2}F_\pi$, $f_\pi^s=a_\pi=0$), Eq. (6.4) reduces to $\operatorname{Re}\mathcal{A}_\ell|_{\text{BSM}}^\pi = -\frac{F_\pi}{\alpha^2 F_{\pi\gamma\gamma}}\left[C_{A,\ell}^3 + \frac{M_{\pi^0}^2}{8m_\ell}(\frac{1}{m_u}+\frac{1}{m_d})C_{P,\ell}^3\right]$ [@Messerli:2025rnv, Eq. (6.5)]. Both the pseudoscalar and gluonic operators enjoy $1/m_\ell$ chiral enhancement, and unless $C_{P,\ell}^a$ carries explicit quark-mass factors, $\tilde C_{P,\ell}^{8,0}\propto 1/\hat m$ at leading order in $\hat m/m_s$ [@Messerli:2025rnv, Eq. (6.10)].

# Light mediator matching and experimental bounds

For a light axial-vector $Z'$ or pseudoscalar $a$ coupling via $\mathcal{L}_{\text{BSM}}^{(2)} = \sum_{f=\ell,q}\bar f(c_A^f\gamma^\mu\gamma_5 Z'_\mu + c_P^f i\gamma_5 a)f$, tree-level exchange maps onto momentum-dependent Wilson coefficients [@Messerli:2025rnv, Sec. 6.2, Eqs. (6.15)--(6.16) (`Zprime_matching`)]:
$$
C_{A,\ell}^8 = -\frac{(c_A^u+c_A^d-2c_A^s)c_A^\ell}{\sqrt{3}\,M_{Z'}^2}, \qquad
C_{A,\ell}^0 = -\sqrt{\frac{2}{3}}\frac{(c_A^u+c_A^d+c_A^s)c_A^\ell}{M_{Z'}^2},
$$
$$
C_{P,\ell}^8 = \frac{(c_P^u+c_P^d-2c_P^s)c_P^\ell}{\sqrt{3}\,(m_a^2-q^2)}, \qquad
C_{P,\ell}^0 = \sqrt{\frac{2}{3}}\frac{(c_P^u+c_P^d+c_P^s)c_P^\ell}{m_a^2-q^2}.
$$
The $q^2$-pole cancels in the axial-vector case (reproducing the SM $Z$-boson formula Eq. (2.5) when $c_A^u=-c_A^d=-c_A^s=-c_A^\ell=g/(4\cos\theta_W)$ and $M_{Z'}=M_Z$), whereas the pseudoscalar coefficient retains the propagator pole $(m_a^2-q^2)^{-1}$.

From current experimental measurements and upper limits, `Messerli:2025rnv` quotes the $90\%$ C.L. bounds [@Messerli:2025rnv, Eqs. (6.11)--(6.13) (`eta_BSM`, `etamumu_BSM`, `etapee_BSM`)]:
$$
\big|\operatorname{Re}\mathcal{A}_\mu(q^2)\big|_{\text{BSM}}^\eta\big| < 3.2, \qquad
\big|\operatorname{Re}\mathcal{A}_e(q^2)\big|_{\text{BSM}}^\eta\big| < 435, \qquad
\big|\operatorname{Re}\mathcal{A}_e(q^2)\big|_{\text{BSM}}^{\eta'}\big| < 280.
$$
