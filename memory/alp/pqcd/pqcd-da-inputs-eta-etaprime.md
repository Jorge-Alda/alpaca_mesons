---
title: eta and eta' distribution amplitude inputs: mixing, decay constants and Gegenbauer coefficients
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Feldmann:1998vh, Feldmann:1998sh, Kroll:2002nt, Agaev:2014wna, RQCD:2019osh]
provenance: literature
---

Definitions and conventions: [pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md). All decay constants below use $f_\pi\simeq131$ MeV.

# Quark-flavour basis and decay constants

States $\eta_q=(u\bar u+d\bar d)/\sqrt2$ and $\eta_s=s\bar s$ mix with the angle $\phi$ [@Feldmann:1998vh, Eqs. (`qsb`), (`uni`)]; the decay constants are $f^q_\eta=f_q\cos\phi$, $f^s_\eta=-f_s\sin\phi$, $f^q_{\eta'}=f_q\sin\phi$, $f^s_{\eta'}=f_s\cos\phi$, with OZI-rule violation neglected [@Feldmann:1998vh; @Kroll:2002nt, Eqs. (`qsbasis`), (`mixqs`)].

| Set | $f_q/f_\pi$ | $f_s/f_\pi$ | $\phi$ | Source |
|---|---|---|---|---|
| Phenomenology | $1.07\pm0.02$ | $1.34\pm0.06$ | $39.3^\circ\pm1.0^\circ$ | [@Feldmann:1998vh, Eqs. (`ave`), (`fvalues`)] |
| First order in SU(3) breaking | $1.00$ | $1.41$ | $42.4^\circ$ | [@Feldmann:1998vh, summary table] |
| Later analysis, fewer processes | $1.09\pm0.03$ | $1.66\pm0.06$ | $40.7^\circ\pm1.4^\circ$ | quoted in [@Agaev:2014wna, Eq. (`FKSvalues-new`)] |

Octet-singlet form: $f_8=1.26f_\pi$, $\theta_8=-21.2^\circ$, $f_1=1.17f_\pi$, $\theta_1=-9.2^\circ$ [@Kroll:2002nt, Eq. (`eq:num81`)]. Phenomenological fit: $\theta=-15.4^\circ\pm1.0^\circ$ [@Feldmann:1998vh]. The singlet constant runs only through an anomalous dimension of order $\alpha_s^2$ [@Feldmann:1998sh, footnote]; in [@Agaev:2014wna, Eq. (`eq:anomaly`)] its scale dependence is taken from the axial anomaly.

# Distribution amplitudes

Quark amplitudes $\phi_{Pq}=6x(1-x)\big[1+\sum_{n=2,4,\dots}B^q_{Pn}C_n^{3/2}(2x-1)\big]$ and gluon amplitudes $\phi_{Pg}=x^2(1-x)^2\sum_{n=2,4,\dots}B^g_{Pn}C_{n-1}^{5/2}(2x-1)$, with even $n$ only, are defined in [@Kroll:2002nt, Eq. (`eq:solphi`)]; [@Agaev:2014wna, Eqs. (`phiq`), (`phig`)] use coefficients $c_n^{(1,8)}$ and $c_n^{(g)}$ with a different normalization of the gluon amplitude ($30x^2\bar x^2$ against $x^2(1-x)^2$ and a different overall constant in the matrix element), so the gluon coefficients of the two papers must not be compared directly. Octet coefficients evolve multiplicatively; singlet quark and gluon coefficients mix. The gluon amplitude is antisymmetric under $x\to1-x$.

Coefficients at $\mu_0^2=1$ GeV$^2$ (fit to $\eta^{(\prime)}\gamma$ transition form factor data for $Q^2>2$ GeV$^2$, series truncated at $n=2$) [@Kroll:2002nt, Eq. (`eq:fit81g`)]:

$$
B_2^8=-0.04\pm0.04,\qquad B_2^1=-0.08\pm0.04,\qquad B_2^g=9\pm12 .
$$

$B_2^1$ and $B_2^g$ are strongly correlated. The three quark amplitudes (including the pion, $B_2^\pi=-0.06\pm0.03$ quoted in [@Kroll:2002nt]) agree within errors.

Model sets of [@Agaev:2014wna, Table `tab:models`] at $\mu_0=1$ GeV (choices of the source, not measurements; $c_n^{(s)}=c_n^{(q)}$ assumed):

| Model | $c_2^{(q)}=c_2^{(s)}$ | $c_4^{(q)}=c_4^{(s)}$ | $c_2^{(g)}$ |
|---|---|---|---|
| I | $0.10$ | $0.10$ | $-0.26$ |
| II | $0.20$ | $0.00$ | $-0.31$ |
| III | $0.25$ | $-0.10$ | $-0.25$ |

Lattice: the octet second moment $a_2^{\eta^8}\approx0.09$-$0.10$ at $\mu=2$ GeV, inferred from chiral constraints [@RQCD:2019osh, discussion section]; no singlet value and no gluon amplitude is given there.

# Missing inputs and cautions

- $a_4$-type coefficients for the quark amplitudes are not determined from data: [@Kroll:2002nt] states that a truncation at $n=4$ does not give reliable results and provides no $B_4$; [@Agaev:2014wna] only varies $c_4$ over sample values.
- The sign and size of $B_2^g$ differ between the two normalizations and the fit is poorly constrained ($9\pm12$); the gluon amplitude has no lattice input.
- Mixing parameters differ: $f_s/f_\pi=1.34$ against $1.66$, about $25\%$; this is a source-quoted spread.
- The $\eta'$ input at scales above $1$ GeV relies on the evolution and mixing prescriptions of the cited papers.

Related: [pqcd-da-inputs-pseudoscalar-kaon.md](pqcd-da-inputs-pseudoscalar-kaon.md).
