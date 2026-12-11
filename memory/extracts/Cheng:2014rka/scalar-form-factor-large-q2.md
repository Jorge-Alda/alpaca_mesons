---
title: Cheng:2014rka large-$Q^2$ behaviour and endpoint structure of the scalar pion form factor
status: mixed
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Cheng:2014rka, Lepage:1980fj, Chernyak:1983ej]
provenance: literature
---

# Large-$Q^2$ behaviour of the scalar pion form factor

Part A is what [Cheng:2014rka] states or shows. Part B is my reading of its equations (labelled inference, not a result of the source).

## A. Stated by the source

- The form factor is presented as $Q^2F(Q^2)$ [Cheng:2014rka, Eq. (14), Fig. 3, Fig. 10, abstract]. No analytic large-$Q^2$ limit and no explicit power law of $F$ is stated anywhere in the paper.
- Values read off Fig. 3 (LO, diagram (a), total, solid curve; reading of the plotted curve, not tabulated): $Q^2F\approx0.26$ at $Q^2=1$ GeV$^2$, $\approx0.5$ at 8 GeV$^2$, $\approx0.77$ at 30 GeV$^2$ (vertical axis labelled "$Q^2F(Q^2)$ (GeV$^2$)"), so $Q^2F$ rises slowly and is not constant in $1\le Q^2\le30$ GeV$^2$. The NLO correction is negative and below 8 percent in $1\le Q^2\le30$ GeV$^2$ [Cheng:2014rka, item 1 after Eq. (57)].
- Endpoint behaviour of the LO amplitude [Cheng:2014rka, Eqs. (13), (18)]:
  $$H^{(0)}_a\big|_{\rm end\text{-}point}\to16\pi\alpha_sC_Fm_{0\pi}Q^2\Big\{\frac{1-x_2}{x_2x_3}+(1-x_3)\Big\},\qquad H^{(0)}_b\to16\pi\alpha_sC_Fm_{0\pi}Q^2\Big\{\frac{1-x_3}{x_2x_3}+(1-x_2)\Big\},$$
  where the second term is suppressed by $x_2x_3(1-x_3)/(1-x_2)$ relative to the first. The paper regulates the endpoint region with transverse momenta ($b$ space), the Sudakov factor $e^{-2S_\pi}$ and the threshold-resummation factor $S_t$ in Eq. (14); it does not use the words "logarithmic divergence".
- Spacelike versus timelike: the timelike amplitude is obtained from the spacelike one by $x_2\to1-x_3$ and $Q^2\to-M_B^2-i\epsilon$ [Cheng:2014rka, paragraph after Eq. (30) and Fig. 4, and Sect. IV.A]; see `timelike-continuation.md`.
- $\alpha_s$: $\alpha_s(t)$ with $t$ from Eq. (16); $\Lambda_{\rm QCD}$ not given in this paper.
- Unit mismatch noted: with $\phi^{A,P,T}$ of Eq. (19) carrying $f_\pi$ and $m_{0\pi}$ in Eq. (14), the right-hand side of Eq. (14) has mass dimension 3, while Fig. 3 labels $Q^2F$ in GeV$^2$. The paper does not discuss it; it may reflect an unstated normalization of $F$ by a mass. Unresolved.

## B. Inference from the equations (not stated in the source)

- Dimensional reading of Eq. (12): using $(p_3-k_2)^2\sim x_2Q^2$ and $(k_2-k_3)^2\sim x_2x_3Q^2$, $H^{(0)}\propto\alpha_sm_{0\pi}/Q^2$ at fixed $x_i$, so a collinear convolution with two distribution amplitudes (each $\propto f_\pi$) gives $F\propto\alpha_s(Q^2)\,m_{0\pi}f_\pi^2/Q^2$ times the endpoint integral: one overall inverse power of $Q^2$, enhanced by $m_{0\pi}$, the same $1/Q^2$ as the counting rule for $F_\pi$ [Brodsky:1973kr], [Lepage:1980fj, Eq. (4.5)], but with one twist-3 factor. Equivalent statement in the $b$-space form Eq. (14): the factor $Q^4\int b_2db_2b_3db_3\,h$ is dimensionless, so $Q^2F\propto m_{0\pi}f_\pi^2\times\alpha_s(t)e^{-2S}S_t\times$(dimensionless), i.e. $F\propto1/Q^2$ up to $\alpha_s$, Sudakov and threshold factors.
- Endpoint: in Eq. (13) the leading term $\propto\frac{1}{x_2x_3}$ multiplies $2\phi^A(x_2)\phi^P(x_3)$ (Eq. (12)). Since $\phi^A(x_2)\propto x_2$ and $\phi^P(x_3)\to f_\pi/(2\sqrt6)\ne0$ (Eq. (19)), the collinear integral $\int dx_3/x_3$ diverges logarithmically at $x_3\to0$; this is why $S_t(x_3)$ and the $b$-space Sudakov factor are needed. The slow rise of $Q^2F$ in Fig. 3 is compatible with a logarithm of this origin, but the paper does not say so.
- The same $\int d\zeta/(1-\zeta)$ structure with a constant twist-3 amplitude appears for the vector form factor at order $1/Q^4$ in [Chernyak:1983ej, Eqs. (9.29), (9.30)], where it is regulated by Sudakov logarithms; see the `Chernyak:1983ej` extracts.
- Therefore: no cited source states the large-$q^2$ power of the scalar form factor in collinear factorization. The inference above is $F\sim m_{0\pi}f_\pi^2\alpha_s/q^2$ times a logarithmically divergent (regulated) endpoint integral; it should be rederived and checked in the record, not quoted from [Cheng:2014rka].
