---
title: Exclusive two-meson decays of C-even heavy quarkonium in the hard-scattering approach
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1983ej]
provenance: literature
---

Source: [@Chernyak:1983ej], Sec. 2.2.3 (selection rules), Sec. 5.1.1 (Eqs. (5.1)-(5.8)), printed pages 193-194 and 239-241 (PDF pages 21-22 and 67-69). Eqs. (5.1)-(5.4) read from the page image. These are two-body decays of a heavy $J^{PC}$ state; they are the closest worked example in [@Chernyak:1983ej] of a width computed as hard amplitude $\otimes$ distribution amplitudes. The source has no three-meson final state.

# Selection rules for a decay into two light hadrons [@Chernyak:1983ej, Sec. 2.2.3]

- Non-suppressed decays are of two types only (quarkonium rest frame, $z$ along the meson momentum): (a) initial $S_z=0$, mesons with $\lambda_1=\lambda_2=0$; (b) initial $|S_z|=2$, mesons with $\lambda_1=-\lambda_2=\pm1$.
- Baryon pairs: for $C$ even the initial state has $|S_z|=1$ and the baryons have $\lambda_1=-\lambda_2=\pm1/2$; for $C$ odd, $|S_z|=1$ or $3$ with $\lambda_1=-\lambda_2=\pm1/2$ or $\pm3/2$ respectively.
- Naturality rule for $J<2$ and $\lambda_1=\lambda_2=0$: the naturality $\eta=(-1)^SP$ is conserved. An unnatural state would need the tensor $\epsilon_{\mu\nu\alpha\beta}$, but for $\lambda_1=\lambda_2=0$ the polarization tensors reduce to the meson momenta and nothing remains to contract it with. The source lists allowed and forbidden two-meson channels for each $^{2S+1}L_J$ state on printed page 194; that list is garbled in the text layer and is not reproduced here.
- Gluonium final states: initial $|S_z|=0,2$ and meson helicities $(0,0),(\pm2,\pm2)$ or $(0,\pm2)$ [@Chernyak:1983ej, Sec. 2.2.3].
- These rules hold in the formal limit $|q^2|\to\infty$ ($M_0\to\infty$); for charmonium ($M_c\simeq1.5$ GeV) power corrections must be checked, see [@Chernyak:1983ej, chs. 8, 9] (not extracted).

# Amplitude and width for $\chi_0(^3P_0)\to\pi^+\pi^-$

With $\bar M_c$ the $c$-quark mass, $f_{\chi_0}$ the $\chi_0$ wave function at the origin, $\bar\alpha_s$ an effective coupling:

$$M(\chi_0\to\pi^+\pi^-)=(4\pi\alpha_s)^2\,\frac{64}{27}\,f_{\chi_0}\,\frac{f_\pi^2}{4\bar M_c^2}\,I_{\chi_0}+O(1/\bar M_c^4),$$
$$I_{\chi_0}=\int_{-1}^1\frac{d\zeta_1\,\varphi_\pi^A(\zeta_1)}{1-\zeta_1^2}\int_{-1}^1\frac{d\zeta_2\,\varphi_\pi^A(\zeta_2)}{1-\zeta_2^2}\,\frac{1}{1-\zeta_1\zeta_2}\Big[1+\frac14\frac{(\zeta_1-\zeta_2)^2}{1-\zeta_1\zeta_2}\Big]\qquad[@Chernyak:1983ej,\text{ Eq. (5.1)}],$$
$$W(\chi_0\to\pi^+\pi^-)=\frac{1}{32\pi\bar M_c}|M|^2\quad[\text{Eq. (5.2)}],\qquad \frac{W}{W_{\rm tot}(\chi_0\to{\rm hadr.})}={\rm Br}=\Big|\pi\bar\alpha_s\frac{16\sqrt2}{27}\frac{f_\pi^2}{\bar M_c^2}I_{\chi_0}\Big|^2\quad[\text{Eq. (5.4)}],$$
with $W_{\rm tot}=(4\pi\alpha_s)^2f_{\chi_0}^2/(4\pi\bar M_c)$ (the Appelquist-Politzer estimate, Eq. (5.3)), which cancels $f_{\chi_0}$. The effective coupling is $\bar\alpha_s=\alpha_s(\bar q_1^2)\alpha_s(\bar q_2^2)/\alpha_s(M_c^2/4)$ where the two gluon virtualities are $q_1^2=\tfrac{1-\zeta_1}{2}\tfrac{1-\zeta_2}{2}M_\chi^2$ and $q_2^2=\tfrac{1+\zeta_1}{2}\tfrac{1+\zeta_2}{2}M_\chi^2$ ($M_\chi$ the $\chi_0$ mass), replaced by characteristic values $\bar q_{1,2}^2$ fixed by the shape of $\varphi_\pi$ [@Chernyak:1983ej, text after Eq. (5.4)].

# Sensitivity to the distribution amplitude (numerical results of the source)

For $M_c=1.5$ GeV, $f_\pi=133$ MeV:

| $\varphi_\pi^A$ | $I_{\chi_0}$ | ${\rm Br}(\chi_0\to\pi^+\pi^-)$ |
|---|---|---|
| $\delta(\zeta)$ (nonrelativistic) | $1$ | $2.5\times10^{-4}\,\%$ [@Chernyak:1983ej, Eq. (5.5)] |
| $\tfrac34(1-\zeta^2)$ (asymptotic) | $3$ | $3.5\times10^{-2}\,\%$ [Eq. (5.6)] |
| $\tfrac{15}{4}(1-\zeta^2)\zeta^2$ (model of [meson-da-models-pion-rho.md](meson-da-models-pion-rho.md)) | $14$ | $1.1\,\%$ [Eq. (5.8)] |

The coupling used is $\bar\alpha_s=0.24$ for the first two rows (Eqs. (5.5), (5.6)) and $\bar\alpha_s\simeq0.36$ for the third, where the characteristic gluon virtualities are $\bar q_1^2\simeq(500\ {\rm MeV})^2$ and $\bar q_2^2\simeq9\ {\rm GeV}^2$ (maxima of the amplitude at $\zeta=\pm0.7$) and the amplitude is taken at the low scale $\mu_0\simeq500$ MeV, set by the smaller virtuality [@Chernyak:1983ej, text around Eq. (5.8)]. For the $\Upsilon$ family ($M_b\simeq4.75$ GeV) the source finds $\Gamma({}^3P_0(b\bar b)\to\pi^+\pi^-)/\Gamma({}^3P_0\to{\rm hadr.})\simeq2\times10^{-3}\,\%$ with $I_{\chi_0}\simeq10$, using the amplitude evolved to $\mu^2=2.5$ GeV$^2$, $\tfrac{15}{4}(1-\zeta^2)(0.72\zeta^2+0.056)$.

Experiment quoted: ${\rm Br}=(0.9\pm0.2)\,\%$. The branching ratio changes by about two orders of magnitude between narrow and wide amplitudes with the same normalization [@Chernyak:1983ej, ch. 5 introduction]. Therefore a wide amplitude is needed, and exclusive widths computed with the asymptotic form underestimate the rate at charmonium scales.
