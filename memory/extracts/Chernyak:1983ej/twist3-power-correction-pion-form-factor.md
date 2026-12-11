---
title: Chernyak:1983ej twist-3 power correction to the pion form factor and its endpoint logarithm
status: literature
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Chernyak:1983ej]
provenance: literature
---

# Twist-3 correction $\propto1/Q^4$ to $F_\pi$ (Chernyak:1983ej, Sect. 9.3)

Page numbers: pp. 286-287 of Phys. Rept. 112 (1984) 173; equations checked on the page images.

## Statements

- There are two types of power corrections $\sim1/Q^4$ to $F_\pi(Q^2)$ (the leading term is $\sim1/Q^2$). The first uses the twist-3 two-particle pion wave functions in the $\gamma_5$ sector ($\varphi^P_\pi$, $\varphi_{3\pi}$); the total suppression $\sim1/Q^2$ arises because each of the initial and final pions gives $1/Q$, so the answer contains a product of two twist-3 wave functions. The second type, in the $\gamma_\mu\gamma_5$ sector, contains a product of twist-2 and twist-4 wave functions [Chernyak:1983ej, p. 286, Sect. 9.3].
- Contribution of $\varphi^P_\pi$ in leading logarithmic approximation [Chernyak:1983ej, Eq. (9.29)]:
  $$\Delta F_\pi(Q^2)\to\frac{128}{9q^4}\left(-\frac{2\langle0|\sqrt{\alpha_s}\,\bar uu|0\rangle}{f_\pi}\right)^2\left|\int_{-1}^{1}\frac{d\zeta}{1-\zeta}\,\varphi^P_\pi(\zeta,Q^2)\right|^2,$$
  using $f_\pi^2m_\pi^2/(m_u+m_d)\simeq-\langle0|\bar uu+\bar dd|0\rangle$.
- Asymptotic form $\varphi^P_\pi(\zeta,\mu\to\infty)=\tfrac12$ (variable $\zeta=2x-1$, so normalized to $\int_{-1}^1d\zeta\,\varphi^P=1$ by implication, not stated explicitly). The integral in Eq. (9.29) is then logarithmically divergent at $|\zeta|\to1$ and "nonleading" Sudakov logarithms are needed (Sect. 3.5): the integral is replaced by $I_P$ of Eq. (9.30), with $\sigma^2=\frac{1-\zeta_1}{2}\frac{1-\zeta_2}{2}Q^2+\mu^2$ and $S(Q^2,\sigma^2)\simeq(\sigma^2/Q^2)^{C_F\tau}$, $\tau=b_0^{-1}\ln[\alpha_s(\sigma^2)/\alpha_s(Q^2)]$ [Chernyak:1983ej, Eq. (9.30), p. 287]. Power corrections $(k_\perp^2+\mu^2/Q^2)$ in the propagators also regulate it at moderate $Q^2$ [text after Eq. (9.27), p. 286].
- Numbers at $|q^2|=10$ GeV$^2$: $F_\pi(q^2)\to\{-0.53\ {\rm GeV}^2/q^2+3\ {\rm GeV}^4/q^4\}$ [Chernyak:1983ej, Eq. (9.31)], i.e. the twist-3 term is about 60 percent of the leading-twist term for the wave function used.
- Moments of $\varphi^P_\pi$ from the equations of motion: $f_\pi\frac{m_\pi^2}{m_u+m_d}\int_{-1}^1d\zeta(\zeta^2-\tfrac13)\varphi^P_\pi(\zeta,\mu)=4f_{3\pi}(\mu)\simeq1.6\times10^{-2}$ GeV$^2$ [same page, relation before Eq. (9.31)].

## Relation to the scalar current

- The pseudoscalar matrix element $\langle0|\bar d i\gamma_5u|\pi\rangle=f_\pi m_\pi^2/(m_u+m_d)$ normalizes $\varphi^P_\pi$ (see [Braun:1989iv] extract). The correction above is for the vector current; a scalar current needs one twist-3 pion and one twist-2 pion, which is the structure found in [Cheng:2014rka, Eq. (12)].
- The $1/(1-\zeta)$ weight in Eq. (9.29) is the same endpoint structure as the $1/x_3$ weight in [Cheng:2014rka, Eq. (13)]; in both cases a constant $\varphi^P$ makes the collinear convolution logarithmically divergent, regulated by Sudakov and threshold resummation.
