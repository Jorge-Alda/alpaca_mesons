---
title: Quark-flavour-basis Fock states and decay constants for eta and eta' (valence q qbar)
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Feldmann:1998sh]
provenance: literature
---

Source: [@Feldmann:1998sh] (arXiv hep-ph/9812269), Secs. 1-2; TeX in `memory/sources/Feldmann:1998sh/tex/main.tex`. Parameter values are in `../Feldmann:1998vh/eta-etaprime-flavour-basis-mixing.md`.

- Decay constants are defined with $f_\pi=131$ MeV by $\langle0|J^i_{\mu5}|P\rangle=if_P^ip_\mu$, $P=\eta,\eta'$, where $J^i_{\mu5}$ is the axial current of quark content $i=q,s$ [@Feldmann:1998sh, Eq. (`Eq3`)]. The ill-defined quantities "$f_\eta,f_{\eta'}$" should not be used.
- Light-cone wave functions do not depend on the hadron momentum, so two basic decay constants arise from $\eta_q$ and $\eta_s$: $f_i=2\sqrt6\int\frac{dx\,d^2k_\perp}{16\pi^3}\Psi_i(x,k_\perp)$ [@Feldmann:1998sh, Eq. (`origin`)]. Only the valence $q\bar q$ Fock state contributes to this decay constant.
- The decay constants then follow the pattern of state mixing in the quark-flavour basis [@Feldmann:1998sh, Eq. (`Eq4`)]:

$$
\begin{pmatrix}f_\eta^q&f_\eta^s\\f_{\eta'}^q&f_{\eta'}^s\end{pmatrix}=U(\phi)\,\mathrm{diag}[f_q,f_s],
$$

with $U(\phi)$ the rotation matrix of `../Feldmann:1998vh/eta-etaprime-flavour-basis-mixing.md`.
- The octet-singlet states are obtained from the flavour basis by a rotation with the ideal mixing angle; the decay constants in the octet-singlet basis do not follow the state mixing, with $\theta_8\neq\theta_1$ (equal only in the $SU(3)$ limit); this agrees with the chiral perturbation theory result for $\theta_8-\theta_1$ [@Feldmann:1998sh, text around Eq. (`eqrel`)]. $\theta_8$ and $\theta_1$ must not be used to write the physical states as $|\eta\rangle=\cos\theta_8|\eta_8\rangle-\sin\theta_1|\eta_1\rangle$.
- The phenomenological set used for further predictions is $f_q/f_\pi=1.07$, $f_s/f_\pi=1.34$, $\phi=39.3^\circ$ [@Feldmann:1998sh, Sec. 2].
