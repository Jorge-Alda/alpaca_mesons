---
title: Data-driven eta-eta' decay constants and mixing angles in the two-angle scheme
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Escribano:2005qq, Feldmann:1998vh]
provenance: literature
---

Source: [@Escribano:2005qq] (arXiv hep-ph/0501072), Secs. 2 and 5, TeX `memory/sources/Escribano:2005qq/tex/main.tex`. Isospin-symmetric $\eta$-$\eta'$ system only; no $\pi^0$ mixing.

# Parametrization

Decay constants $\langle0|A_\mu^a|P(p)\rangle=if_P^ap_\mu$ with $f_\pi=130.7$ MeV [@Escribano:2005qq, Eq. `decaycon`]. Octet-singlet basis [@Escribano:2005qq, Eq. `defdecaybasisos`] and quark-flavour basis [@Escribano:2005qq, Eq. `defdecaybasisqf`]:

$$
\begin{pmatrix}f^8_\eta&f^0_\eta\\f^8_{\eta'}&f^0_{\eta'}\end{pmatrix}=\begin{pmatrix}f_8\cos\theta_8&-f_0\sin\theta_0\\f_8\sin\theta_8&f_0\cos\theta_0\end{pmatrix},\qquad
\begin{pmatrix}f^q_\eta&f^s_\eta\\f^q_{\eta'}&f^s_{\eta'}\end{pmatrix}=\begin{pmatrix}f_q\cos\phi_q&-f_s\sin\phi_s\\f_q\sin\phi_q&f_s\cos\phi_s\end{pmatrix},
$$

with $A^q=(\bar u\gamma_\mu\gamma_5u+\bar d\gamma_\mu\gamma_5d)/\sqrt2$, $A^s=\bar s\gamma_\mu\gamma_5s$. For $\phi_q=\phi_s=\phi$: $f_8^2=\tfrac13f_q^2+\tfrac23f_s^2$, $f_0^2=\tfrac23f_q^2+\tfrac13f_s^2$, $\theta_8=\phi-\arctan(\sqrt2f_s/f_q)$, $\theta_0=\phi-\arctan(\sqrt2f_q/f_s)$ [@Escribano:2005qq, Eq. `mixparosqf`]. These are the conventions of [@Feldmann:1998vh] with $\phi_q\neq\phi_s$ allowed.

# Fit (decays $\eta,\eta'\to\gamma\gamma$, $J/\psi\to\eta^{(\prime)}\gamma$, $V\to P\gamma$, $P\to V\gamma$)

Order: phenomenological, no chiral expansion; the decay constants are assumed to follow the stated parametrizations. Values [@Escribano:2005qq, Eqs. `finalresultsos`, `finalresultsqf`]:

| Basis | Values |
|---|---|
| octet-singlet | $f_8=(1.51\pm0.05)f_\pi$, $\theta_8=(-23.8\pm1.4)^\circ$, $f_0=(1.29\pm0.04)f_\pi$, $\theta_0=(-2.4\pm1.9)^\circ$ |
| quark-flavour | $f_q=(1.09\pm0.03)f_\pi$, $\phi_q=(39.9\pm1.3)^\circ$, $f_s=(1.66\pm0.06)f_\pi$, $\phi_s=(41.4\pm1.4)^\circ$ |

The source finds that the two angles differ significantly in the octet-singlet basis but not in the quark-flavour basis, so a single $\phi$ suffices at the present accuracy. It notes a tension in $f_s$ with $f_s=(1.34\pm0.06)f_\pi$ of [@Feldmann:1998vh] and attributes it to the inclusion of $\phi\to(\eta,\eta')\gamma$. With $f_8=1.34f_\pi$ imposed, the fit agrees with the large-$N_c$ prediction. Large-$N_c$ relations and the extracted $\Lambda_1=0.34\pm0.10$ (octet-singlet, from $f_0$) are in the source's discussion; the source hints at a possible disagreement with next-to-leading-order large-$N_c$ chiral perturbation theory, qualified as of limited significance.
