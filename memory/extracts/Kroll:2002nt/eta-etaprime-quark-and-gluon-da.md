---
title: eta and eta' quark and gluon distribution amplitudes and Gegenbauer coefficients
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Kroll:2002nt, Feldmann:1998vh]
provenance: literature
---

Source: [@Kroll:2002nt] (arXiv hep-ph/0210045); TeX in `memory/sources/Kroll:2002nt/tex/gluon.tex`. Scale convention: $\mu_F$ is a factorization scale and the initial scale is $\mu_0^2=1$ GeV$^2$; $f_\pi=0.131$ GeV in this paper.

# Distribution amplitudes

- Quark-flavour basis for decay constants: $f_\eta^q=f_q\cos\varphi$, $f_\eta^s=-f_s\sin\varphi$, $f_{\eta'}^q=f_q\sin\varphi$, $f_{\eta'}^s=f_s\cos\varphi$, with $|\eta_q\rangle=\cos\varphi|\eta\rangle+\sin\varphi|\eta'\rangle$ and $|\eta_s\rangle=-\sin\varphi|\eta\rangle+\cos\varphi|\eta'\rangle$ [@Kroll:2002nt, Eqs. (`qsbasis`), (`mixqs`)]. OZI-rule violations are taken to be a few percent; $SU(3)_F$ breaking is $10$-$20\%$.
- Valence Fock components of $\eta_q$, $\eta_s$ include a two-gluon term [@Kroll:2002nt, Eq. (`qsfock`)]; with $\phi_q=\tfrac13(\phi_8+2\phi_1)$, $\phi_s=\tfrac13(2\phi_8+\phi_1)$, $\phi_{\rm opp}=\tfrac{\sqrt2}3(\phi_1-\phi_8)$.
- Quark and gluon amplitudes [@Kroll:2002nt, Eq. (`eq:solphi`)]:

$$
\phi_{Pq}(x,\mu_F)=6x(1-x)\Big[1+\sum_{n=2,4,\dots}B_{Pn}^q(\mu_F)\,C_n^{3/2}(2x-1)\Big],\qquad
\phi_{Pg}(x,\mu_F)=x^2(1-x)^2\sum_{n=2,4,\dots}B_{Pn}^g(\mu_F)\,C_{n-1}^{5/2}(2x-1).
$$

The octet amplitude $\phi_{P8}$ has the same form as $\phi_{Pq}$ with coefficients $B^8_{Pn}$ that evolve multiplicatively [@Kroll:2002nt, Eqs. (`eq:phi8`), (`eq:Bn8muF`)]; singlet quark coefficients $B^1_{Pn}\equiv B^q_{Pn}$ mix with the gluon coefficients $B^g_{Pn}$ under evolution; the gluon amplitude is antisymmetric under $x\to1-x$ and is quoted for the normalization $\sigma=\sqrt{n_f/C_F}$.

# Octet-singlet decay constants

$f_8=1.26f_\pi$, $\theta_8=-21.2^\circ$, $f_1=1.17f_\pi$, $\theta_1=-9.2^\circ$ [@Kroll:2002nt, Eq. (`eq:num81`)], derived from the quark-flavour scheme of [@Feldmann:1998vh].

# Fit of the lowest Gegenbauer coefficients

A fit to the CLEO and L3 $\eta,\eta'\gamma$ transition form factor data for $Q^2>2$ GeV$^2$ with the series truncated at $n=2$ gives (at $\mu_0^2=1$ GeV$^2$, factorization scale $\mu_F=Q^2$) [@Kroll:2002nt, Eq. (`eq:fit81g`)]:

$$
B_2^8(\mu_0)=-0.04\pm0.04,\qquad B_2^1(\mu_0)=-0.08\pm0.04,\qquad B_2^g(\mu_0)=9\pm12 .
$$

- $B_2^1$ and $B_2^g$ are strongly correlated; $B_2^1$ and $B_2^8$ agree with each other within errors and with $B_2^\pi(\mu_0)=-0.06\pm0.03$ quoted from another analysis, so the three quark amplitudes are very similar. This supports the quark-flavour scheme and indicates no substantial OZI-rule violation in the amplitudes [@Kroll:2002nt, Sec. on the fit].
- Truncation at $n=4$ does not give reliable results with the available data ("in contrast to the simpler case of the pion"), so no $B_4$ is provided [@Kroll:2002nt, Sec. on the fit].
