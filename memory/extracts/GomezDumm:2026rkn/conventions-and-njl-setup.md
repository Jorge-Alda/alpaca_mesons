---
title: Conventions, photon basis, and NJL setup in GomezDumm:2026rkn
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [GomezDumm:2026rkn, Bauer:2020jbp, Messerli:2025rnv, Alda:2026nrd]
provenance: literature
---

# Spacetime, electromagnetic, and Levi-Civita conventions

The auditable source is `memory/sources/GomezDumm:2026rkn/pi0_gam_mix.tex`.

- **Metric**: $\eta^{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1) = \eta_\parallel^{\mu\nu} + \eta_\perp^{\mu\nu}$, with $\eta_\parallel^{\mu\nu} = \mathrm{diag}(1,0,0,-1)$ and $\eta_\perp^{\mu\nu} = \mathrm{diag}(0,-1,-1,0)$ [@GomezDumm:2026rkn, Sec. II.A, after Eq. (33)]. Parallel and perpendicular four-vectors are $p_\parallel^\mu = (p^0,0,0,p^3)$ and $p_\perp^\mu = (0,p^1,p^2,0)$ [@GomezDumm:2026rkn, Eq. (13)].
- **Levi-Civita convention**: $\tilde F^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\alpha\beta} F_{\alpha\beta}$ with $\epsilon^{0123} = +1$ [@GomezDumm:2026rkn, Sec. II.B, Eq. (43)]. Both metric and Levi-Civita orientation match the repository canonical conventions of `Bauer:2020jbp`, `Messerli:2025rnv`, and `Alda:2026nrd`.
- **Electric charge and covariant derivative**: $D_\mu = \partial_\mu + i\hat Q\mathcal{A}_\mu$, where $\hat Q = \mathrm{diag}(Q_u, Q_d)$ with $Q_u = +\frac{2}{3}e$, $Q_d = -\frac{1}{3}e$, and $e>0$ is the proton electric charge (for electrons and muons, $Q = -e$) [@GomezDumm:2026rkn, Sec. II.A, Eq. (2) (`covdev`), Sec. II.B].
- **External magnetic field**: Static uniform $\vec B = B\hat z$, decomposed via $\mathcal{A}^\mu = \mathcal{A}_{cl}^\mu + a^\mu$, with $B_f = |B Q_f|$, $s_f = \mathrm{sign}(B Q_f)$ for quarks, and $B_e = |eB|$ for electrons [@GomezDumm:2026rkn, Sec. II.A, after Eq. (12), App. A].

# Photon polarization basis

In the external magnetic field along axis 3, `GomezDumm:2026rkn` uses the two transverse, gauge-invariant photon polarization vectors [@GomezDumm:2026rkn, Sec. II.B, Eqs. (41)--(42) (`polstates`)]:
$$
\epsilon^\mu(1) = \frac{(0,\, q^2,\, -q^1,\, 0)}{\sqrt{-q_\perp^2}} = \pm\frac{F^{\mu\nu}q_\nu}{\sqrt{F^{\sigma\alpha}F^{\sigma\beta}q_\alpha q_\beta}},
\qquad
\epsilon^\mu(2) = \frac{(q^3,\, 0,\, 0,\, q^0)}{\sqrt{q_\parallel^2}} = \pm\frac{\tilde F^{\mu\nu}q_\nu}{\sqrt{\tilde F^{\sigma\alpha}\tilde F^{\sigma\beta}q_\alpha q_\beta}},
$$
where $+$ ($-$) corresponds to $B>0$ ($B<0$), satisfying $q\cdot\epsilon(\lambda)=0$ and $\epsilon(\lambda)\cdot\epsilon(\lambda)=-1$. At $\vec q_\perp=0$, rotational invariance about $\hat z$ makes $S_3$ a good quantum number: $\epsilon^\mu(2)$ carries $S_3=0$ and mixes with $\pi^0$, whereas $\epsilon^\mu(1)$ is a combination of $S_3=\pm 1$ and decouples [@GomezDumm:2026rkn, Sec. II.B].

# Two-flavor NJL model and MFIR parameters

The starting two-flavor NJL Lagrangian (isospin-symmetric current quark mass $m_c$) is [@GomezDumm:2026rkn, Sec. II.A, Eq. (1)]:
$$
\mathcal{L} = \bar\psi(i\slashed{D}-m_c)\psi + g\left[(\bar\psi\psi)^2 + (\bar\psi i\gamma_5\vec\tau\psi)^2\right] - \frac{1}{4}F_{\mu\nu}F^{\mu\nu}.
$$
After bosonization with auxiliary fields $\sigma, \vec\pi$, quark loops are evaluated with magnetized Schwinger propagators $\mathcal{S}_{x,y}^{\mathrm{MF},f}$ (Eqs. (11)--(14); Schwinger phases cancel in neutral-pion and photon loops) using the magnetic-field-independent regularization (MFIR) scheme with a 3D momentum cutoff $\Lambda$ on the "$B=0$" pieces and subtraction at $q^2=0$ for the "$B=0$" photon polarization $C_{\gamma\gamma,0}^{f,0,\mathrm{reg}}(q^2)$ [@GomezDumm:2026rkn, Sec. II.A, Eqs. (15)--(20), (35)--(40)].

Numerical parameter set S350 (note: Sec. II uses lowercase $g$, while Sec. III uses uppercase $G$ for the four-quark coupling) [@GomezDumm:2026rkn, Sec. III]:
- $m_0 = 5.419\,\mathrm{MeV}$, $\Lambda = 639.5\,\mathrm{MeV}$ (literal source line 871 prints a typographical decimal error `6.395 MeV`), $G\Lambda^2 = 2.136$, giving vacuum constituent mass $M = 350\,\mathrm{MeV}$, $\langle\bar f f\rangle = (-243.3\,\mathrm{MeV})^3$, $m_{\pi^0} = 135\,\mathrm{MeV}$, and $f_\pi = 92.4\,\mathrm{MeV}$.
- To emulate inverse magnetic catalysis, `GomezDumm:2026rkn` also considers a $B$-dependent coupling [@GomezDumm:2026rkn, Eq. (57)]:
$$
G(B) = G(0)\left[c_1 + (1-c_1)e^{-c_2(eB)^2}\right], \qquad c_1 = 0.321, \qquad c_2 = 1.31\,\mathrm{GeV}^{-2}.
$$
