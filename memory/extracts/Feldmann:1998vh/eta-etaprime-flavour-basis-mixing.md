---
title: eta-eta' mixing in the quark-flavour basis and phenomenological decay constants
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Feldmann:1998vh, Feldmann:1998sh]
provenance: literature
---

Source: [@Feldmann:1998vh] (arXiv hep-ph/9802409), Secs. 1-2 and the summary table; TeX in `memory/sources/Feldmann:1998vh/tex/hep_rev.tex`. Companion: `../Feldmann:1998sh/` (same scheme, Fock-state and distribution-amplitude formulation).

# Definitions

- Octet-singlet decay constants: $\langle0|J^i_{\mu5}|P(p)\rangle=if_P^ip_\mu$ with $i=8,1$ and $P=\eta,\eta'$ [@Feldmann:1998vh, Eq. (`dec`)]. The commonly assumed pattern $f_\eta^8=f_8\cos\theta$, $f_\eta^1=-f_1\sin\theta$, $f_{\eta'}^8=f_8\sin\theta$, $f_{\eta'}^1=f_1\cos\theta$ is not correct; the general parametrization has two angles [@Feldmann:1998vh, Eq. (`newmix`)]:

$$
f_\eta^8=f_8\cos\theta_8,\quad f_\eta^1=-f_1\sin\theta_1,\quad f_{\eta'}^8=f_8\sin\theta_8,\quad f_{\eta'}^1=f_1\cos\theta_1 .
$$

- Quark-flavour basis: the states $\eta_q=(u\bar u+d\bar d)/\sqrt2$ and $\eta_s=s\bar s$ are related to the physical states by [@Feldmann:1998vh, Eqs. (`qsb`), (`uni`)]

$$
\begin{pmatrix}\eta\\\eta'\end{pmatrix}=U(\phi)\begin{pmatrix}\eta_q\\\eta_s\end{pmatrix},\qquad
U(\alpha)=\begin{pmatrix}\cos\alpha&-\sin\alpha\\\sin\alpha&\cos\alpha\end{pmatrix}.
$$

- In this basis the decay constants follow the state mixing, $f^q_\eta=f_q\cos\phi$, $f^s_\eta=-f_s\sin\phi$, $f^q_{\eta'}=f_q\sin\phi$, $f^s_{\eta'}=f_s\cos\phi$ (stated in `../Feldmann:1998sh/` Eq. (`Eq4`)); OZI-rule violation is neglected.
- Relations to the octet-singlet parameters [@Feldmann:1998sh, Eqs. after (`Eq4`)]: $\theta_8=\phi-\arctan(\sqrt2f_s/f_q)$, $f_8^2=(f_q^2+2f_s^2)/3$, $\theta_1=\phi-\arctan(\sqrt2f_q/f_s)$, $f_1^2=(2f_q^2+f_s^2)/3$.

# Numerical inputs

- Theory (first order in flavour symmetry breaking, $f_q=f_\pi$, $f_s=\sqrt{2f_K^2-f_\pi^2}$): $f_q/f_\pi=1.00$, $f_s/f_\pi=1.41$, $\phi=42.4^\circ$, $\theta=-12.3^\circ$ [@Feldmann:1998vh, summary table].
- Phenomenology (fit to $\eta,\eta'$ decays and production): $f_q=(1.07\pm0.02)f_\pi$, $f_s=(1.34\pm0.06)f_\pi$, $\phi=39.3^\circ\pm1.0^\circ$, giving $\theta=-15.4^\circ\pm1.0^\circ$ [@Feldmann:1998vh, Eqs. (`ave`), (`fvalues`) and summary table]. Here $f_\pi=131$ MeV (stated in [@Feldmann:1998sh]).
- Singlet-current scale dependence: $f_1$, and therefore $f_q$ and $f_s$, depend on the renormalization scale only through an anomalous dimension of order $\alpha_s^2$; varying $\mu$ between $M_\eta$ and $M_{\eta_c}$ changes $f_1$ by about $3\%$, which is neglected [@Feldmann:1998sh, footnote].
