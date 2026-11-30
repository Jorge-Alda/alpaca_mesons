---
title: Leading-twist three-quark distribution amplitude of the nucleon, definition, symmetries, normalization and evolution
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1984bm]
provenance: literature
---

Source: [@Chernyak:1984bm], Secs. 1-2, Eqs. (3)-(11), pages 52-58 (PDF pages 1-7). Eqs. (1), (5)-(9) read from page images. $x_i$ ($i=1,2,3$) are the longitudinal momentum fractions of the quarks, $\sum x_i=1$, $d^3x=dx_1dx_2dx_3\,\delta(1-x_1-x_2-x_3)$; $\mu^2$ is the characteristic virtuality of the constituents.

# Definition [@Chernyak:1984bm, Eq. (5)]

Proton with momentum $p$, spinor $N$, charge-conjugation matrix $C$, colour indices $i,j,k$ (contracted with $\epsilon^{ijk}$), spinor indices $\alpha,\beta,\gamma$:
$$\langle 0|\epsilon^{ijk}u^i_\alpha(z_1)u^j_\beta(z_2)d^k_\gamma(z_3)|p\rangle=\frac{f_N}{4}\Big\{(\hat pC)_{\alpha\beta}(\gamma_5N)_\gamma V(z_ip)+(\hat p\gamma_5C)_{\alpha\beta}N_\gamma A(z_ip)-(\sigma_{\mu\nu}p_\nu C)_{\alpha\beta}(\gamma^\mu\gamma_5N)_\gamma T(z_ip)\Big\}.$$
The constant $f_N$ gives the (dimensional) value of the nucleon wave function at the origin, analogous to the pion decay constant $f_\pi$; its dimension is mass$^2$. The Fourier representation is $V(z_ip)=\int d^3x\,\exp\{-i\sum_ix_i(z_ip)\}V(x_i)$, and similarly for $A$, $T$ [Eq. (6)]. The phase-space integral is over $0\le x_i\le1$.

# Symmetries and reduction to one function

- Identity of the two $u$ quarks [Eq. (7)]: $V(1,2,3)=V(2,1,3)$, $A(1,2,3)=-A(2,1,3)$, $T(1,2,3)=T(2,1,3)$.
- Total isospin $1/2$ [Eq. (8)]: $2T(1,2,3)=\varphi_N(1,3,2)+\varphi_N(2,3,1)$, with $\varphi_N(1,2,3)\equiv V(1,2,3)-A(1,2,3)$. Hence only one independent leading-twist function, $\varphi_N(x)$.
- Normalization: $\int d^3x\,\varphi_N(x,\mu)=1$ [text after Eq. (4)].
- Moments: $\langle x_1^{n_1}x_2^{n_2}x_3^{n_3}\rangle=\int d^3x\,x_1^{n_1}x_2^{n_2}x_3^{n_3}\varphi_N(x,\mu^2)$ [Eq. (4)]; they are determined by matrix elements of local three-quark operators with $n_i$ covariant derivatives, $\langle0|V^{(n)}_\tau(0)|p\rangle=f_N(zp)^{n_1+n_2+n_3+1}N_\tau V^{(n)}$ [Eq. (10)], with $z_\mu$ a light-like projector separating the leading twist. In the proton state the three functions enter through the spin decomposition $|p^\uparrow\rangle\propto\int d^3x\{\tfrac12[V-A]|u^\uparrow(x_1)u^\downarrow(x_2)d^\uparrow(x_3)\rangle+\tfrac12[V+A]|u^\downarrow u^\uparrow d^\uparrow\rangle-T|u^\uparrow u^\uparrow d^\downarrow\rangle\}$ [Eq. (17)].

# Asymptotic amplitude and evolution [@Chernyak:1984bm, Eq. (9) and text before it]

- $\varphi_{\rm as}(x)=120\,x_1x_2x_3$ ($V,T\to\varphi_{\rm as}$, $A\to0$ at $\mu\to\infty$).
- With $\tau=\frac1{b_0}\ln\frac{\alpha_s(\mu_0)}{\alpha_s(\mu)}$ and $b_0=11-\tfrac23n_f$: $\varphi_N(x,\mu^2)=\varphi_{\rm as}(x)\sum_nf_nP_n(x)e^{-\epsilon_n\tau}$ with $\{P_n\}$ the orthogonalized Appell polynomials and $\epsilon_n$ the anomalous dimensions.
- $f_N(\mu_2)=f_N(\mu_1)\big(\alpha_s(\mu_2)/\alpha_s(\mu_1)\big)^{2/(3b_0)}$.
- First two corrections [Eq. (9)]:
$$\varphi_N(x,\mu_2)=\varphi_{\rm as}(x)\Big[1+\tfrac{21}{2}a_1(\mu_1)\Big(\tfrac{\alpha_s(\mu_2)}{\alpha_s(\mu_1)}\Big)^{20/(9b_0)}(x_1-x_3)+\tfrac72a_2(\mu_1)\Big(\tfrac{\alpha_s(\mu_2)}{\alpha_s(\mu_1)}\Big)^{24/(9b_0)}(1-3x_2)+\cdots\Big],$$
$a_1(\mu)=\int d^3x\,(x_1-x_3)\varphi_N(x,\mu)$, $a_2(\mu)=\int d^3x\,(1-3x_2)\varphi_N(x,\mu)$. For the model of [nucleon-da-cz-model-and-moments.md](nucleon-da-cz-model-and-moments.md) at $\mu=1$ GeV: $a_1\simeq0.41$, $a_2\simeq0.55$ [@Chernyak:1984bm, Sec. 6]. The coefficients $21/2$ and $7/2$ were read from the page image.
- The evolution is slow; the true amplitude approaches $\varphi_{\rm as}$ only at enormously large $\mu^2$ [@Chernyak:1984bm, Sec. 1].
