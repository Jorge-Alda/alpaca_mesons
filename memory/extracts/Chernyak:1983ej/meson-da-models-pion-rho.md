---
title: Chernyak-Zhitnitsky model distribution amplitudes of the pion and the rho meson, with decay constants
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1983ej]
provenance: literature
---

Source: [@Chernyak:1983ej], Secs. 4.1-4.3, Eqs. (4.6)-(4.19a), (4.26)-(4.27), printed pages 231-238 (PDF pages 59-66). Model formulae and numbers checked on page images. Variable $\zeta=x_1-x_2$, $\int_{-1}^{1}d\zeta\,\varphi(\zeta)=1$ (definition in [meson-da-definition-and-moments.md](meson-da-definition-and-moments.md)). The normalization point $\mu_0\simeq500$ MeV is chosen "for definiteness"; the source states that the same amplitude can equally be normalized at $\mu_0=M_\rho$ or $1$ GeV, since the evolution between these scales is smaller than the uncertainty of the moments [@Chernyak:1983ej, p. 235].

# Pion

Constraints used: (a) $\langle\zeta^0\rangle=1$; (b) $\langle\zeta^2\rangle\approx0.46$ and (c) $\langle\zeta^4\rangle\approx0.30$ after rescaling the sum-rule moments of Eqs. (4.7)-(4.8) to $\mu_0\simeq500$ MeV [@Chernyak:1983ej, Eq. (4.9)]; (d) $\varphi\sim(1-\zeta^2)$ at the end points; (e) positivity.

Model amplitude [@Chernyak:1983ej, Eq. (4.10)]:
$$\varphi_\pi^{A}(\zeta,\mu_0)=\tfrac{15}{4}(1-\zeta^2)\,\zeta^2,\qquad\mu_0\simeq500\ {\rm MeV}.$$
Its moments: $\langle\zeta^0\rangle=1$, $\langle\zeta^2\rangle\simeq0.43$, $\langle\zeta^4\rangle\simeq0.24$ [@Chernyak:1983ej, Eq. (4.11)]; two maxima at $\zeta\simeq\pm0.7$, where about 85% of the pion momentum is carried by one quark. Asymptotic amplitude for comparison: $\varphi_{\rm as}(\zeta)=\tfrac34(1-\zeta^2)$ with $\langle\zeta^2\rangle_{\rm as}=0.20$, $\langle\zeta^4\rangle_{\rm as}=0.086$.

Convex amplitudes (including $\varphi_{\rm as}$ and $\delta(\zeta)$) are excluded by the sum rules and by data on $\chi_0\to\pi\pi$ (see [quarkonium-two-meson-decays.md](quarkonium-two-meson-decays.md)) [@Chernyak:1983ej, Sec. 4.2].

Equivalent Gegenbauer form: the model is a linear combination of the two lowest Gegenbauer polynomials,
$$\varphi_{\rm model}(\zeta,\mu)=\tfrac34(1-\zeta^2)\big[1+A(\mu)(\zeta^2-\tfrac15)\big],\qquad A(\mu_2)=A(\mu_1)\Big[\frac{\alpha_s(\mu_2)}{\alpha_s(\mu_1)}\Big]^{50/(9b_0)},\ \ b_0=11-\tfrac23n_f\quad[@Chernyak:1983ej,\text{ Eq. (4.19a)}].$$
The pion model of Eq. (4.10) corresponds to $A=5$ (this identification is arithmetic: $\tfrac{15}{4}\zeta^2(1-\zeta^2)=\tfrac34(1-\zeta^2)[1+5(\zeta^2-\tfrac15)]$). The exponent $50/(9b_0)$ is $\gamma_2/b_0$ with the anomalous dimension of [da-evolution-and-asymptotic-form.md](da-evolution-and-asymptotic-form.md). The source states that this simplest form describes the main properties of the amplitudes and uses it throughout [@Chernyak:1983ej, p. 237].

Decay constant from the same sum rule: $f_\pi=131$ MeV (best fit), experiment $133$ MeV [@Chernyak:1983ej, Eq. (4.6)]; $A_1$ residue $f_{A_1}\simeq170$-$180$ MeV.

# $\rho$ meson, longitudinal ($\rho_L$, $\lambda=0$) [@Chernyak:1983ej, Eq. (4.12)]

Definition (vector current, same structure as the pion one):
$\langle 0|\bar d(z)\gamma_\lambda\exp\{\cdots\}u(-z)|\rho_L(q)\rangle=f_\rho^V q_\lambda\int d\zeta\,e^{i\zeta(zq)}\varphi_\rho^V(\zeta,\mu)$, with $f_\rho^V\equiv f_\rho\simeq200$ MeV known from $\rho^0\to e^+e^-$.

Sum-rule results [@Chernyak:1983ej, Eq. (4.16)]: $f_\rho^V=194$ MeV, $\langle\zeta^2\rangle^V_\rho=0.26$ and $\langle\zeta^4\rangle^V_\rho=0.15$ at an intermediate scale; rescaled to $\mu_0\simeq500$ MeV: $0.29$ and $0.17$ [Eq. (4.17)]. Ratios to the pion: $\langle\zeta^2\rangle^V_\rho/\langle\zeta^2\rangle_\pi\simeq0.63$ and $\langle\zeta^4\rangle^V_\rho/\langle\zeta^4\rangle_\pi\simeq0.57$ [Eq. (4.18)]. The $\rho_L$ amplitude is narrower than the pion one but wider than $\varphi_{\rm as}$. Model [@Chernyak:1983ej, Eq. (4.19)]:
$$\varphi_\rho^V(\zeta,\mu_0)=\tfrac34(1-\zeta^2)\big[1+1.5(\zeta^2-\tfrac15)\big].$$

# $\rho$ meson, transverse ($\rho_\perp$, $|\lambda|=1$)

Definition with the tensor current $\sigma_{\lambda\rho}$: $\langle0|\bar d(z)\sigma_{\lambda\rho}\exp\{\cdots\}u(-z)|\rho_\perp(q)\rangle=f_\rho^T(\epsilon^\perp_\lambda q_\rho-\epsilon^\perp_\rho q_\lambda)\int d\zeta\,e^{i\zeta(zq)}\varphi_\rho^T(\zeta,\mu)$ [@Chernyak:1983ej, Eq. (4.13)]. Estimate from a non-diagonal correlator, valid only through spontaneous chiral symmetry breaking: $f_\rho^T\simeq-\langle0|\bar uu+\bar dd|0\rangle/(f_\rho^VM_\rho)\simeq200$ MeV [Eq. (4.23)] (relative sign to $f_\rho^V$ fixed). Sum rule [Eq. (4.26)]: $f_\rho^T=200$ MeV, $\langle\zeta^2\rangle^T_\rho=0.14$ at $\mu^2=0.5$ GeV$^2$ (narrower than the asymptotic value $0.20$), $\langle\zeta^4\rangle\lesssim0.05$. Model [Eq. (4.27)]:
$$\varphi_\rho^T(\zeta,\mu^2=0.5\ {\rm GeV}^2)=\tfrac{15}{16}(1-\zeta^2)^2,\qquad\langle\zeta^2\rangle=0.142,\ \langle\zeta^4\rangle=0.048.$$
The sum rule for the transverse case is tied to the $B$-meson channel contribution being separated out; see the source for details [@Chernyak:1983ej, Sec. 4.3.2].

# Accuracy statement of the source

Sum-rule accuracy: about 10% for $f_\pi$; 15-20% for $\langle\zeta^2\rangle$; 20-25% for $\langle\zeta^4\rangle$ (and decreasing for higher moments) [@Chernyak:1983ej, Sec. 4.1]. Errors for the models are not quoted separately.
