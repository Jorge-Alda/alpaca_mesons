---
title: Pion and pi(1300) transition form factors in Kampf:2011ty
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Kampf:2011ty, CLEO:1997fho, BaBar:2009rrj, Knecht:2001qf]
provenance: literature
---

# Off-shell and on-shell $\pi^0\to\gamma^*\gamma^*$ TFF

All expressions below are literal to `Kampf:2011ty` (`memory/sources/Kampf:2011ty/Draft9.tex`), which uses $\epsilon_{0123}=+1$ ($\epsilon^{0123}=-1$) and works in the chiral limit. In this convention, the on-shell normalization is negative: $\mathcal{F}_{\pi^0\gamma\gamma}(0,0;0) = -\frac{N_C}{12\pi^2 F}$ (compare the opposite sign in the canonical $\epsilon^{0123}=+1$ convention via [levi-civita-convention.md](../../rcht/odd-parity/levi-civita-convention.md)).

For any pseudoscalar state $\mathcal{P}\in\{\pi^0, \pi(1300)\}$, `Kampf:2011ty` defines the off-shell transition form factor from the $\langle VVP\rangle$ correlator via [@Kampf:2011ty, Eq. (41) (`FPgg`)]:
$$
\mathcal{F}_{\mathcal{P}\gamma\gamma}(p^2,q^2;r^2) = \frac{1}{\mathcal{Z}_{\mathcal{P}}}(r^2 - m_{\mathcal{P}}^2)\Pi(p^2,q^2;r^2).
$$
With $\mathcal{Z}_{\pi^0} = \frac{3}{2} B_0 F$ (written $\frac{3}{2}BF$ in the source) in the chiral limit [@Kampf:2011ty, Eq. (42) (`Fpigg`)],
$$
\mathcal{F}_{\pi^0\gamma\gamma}^{\mathrm{R}\chi\mathrm{T}}(p^2,q^2;r^2) = \frac{2}{3}\frac{1}{B_0 F} r^2 \Pi^{\mathrm{R}\chi\mathrm{T}}(p^2,q^2;r^2),
$$
where $\Pi^{\mathrm{R}\chi\mathrm{T}}$ is the OPE-constrained LMD+P correlator of Eq. (36).

Setting the pion on shell ($r^2=0$ in the chiral limit), $\kappa^{VVP}$ drops out identically (a property `Kampf:2011ty` notes is not tied to the chiral limit) and the $\pi^0\to\gamma^*\gamma^*$ TFF simplifies to [@Kampf:2011ty, Eq. (43) (`FcLMD`)]:
$$
\mathcal{F}_{\pi^0\gamma\gamma}^{\mathrm{R}\chi\mathrm{T}}(p^2,q^2;0) = \frac{F}{3}\frac{(p^2+q^2)\left(1 + 32\sqrt{2}\frac{d_m F_V}{F^2}\kappa_3^{PV}\right) - \frac{N_C}{4\pi^2}\frac{M_V^4}{F^2}}{(p^2-M_V^2)(q^2-M_V^2)}.
$$
(In the canonical convention $\epsilon^{0123}=+1$, $\kappa_3^{PV,\mathrm{canon}}=-\kappa_3^{PV,\mathrm{source}}$ flips the sign of the $\kappa_3^{PV}$ term inside the parenthesis to $1 - 32\sqrt{2}\frac{d_m F_V}{F^2}\kappa_3^{PV,\mathrm{canon}}$.)

# Asymptotic regimes and Brodsky--Lepage behavior

`Kampf:2011ty` distinguishes three parameterizations of the on-shell $\pi^0\to\gamma^*\gamma^*$ TFF:

1. **Vector-only / LMD limit ($\kappa_3^{PV}=0$)** [@Kampf:2011ty, Eq. (44) (`zmena1`)]:
$$
\mathcal{F}_{\pi^0\gamma\gamma}^{\mathrm{LMD}}(p^2,q^2;0) = \frac{F}{3}\frac{p^2+q^2 - \frac{N_C}{4\pi^2}\frac{M_V^4}{F^2}}{(p^2-M_V^2)(q^2-M_V^2)}.
$$
   - Doubly-virtual ($p^2=q^2=-Q^2\to-\infty$): behaves as $-\frac{2F}{3Q^2}$, matching the symmetric OPE Eq. (32) (consistent with `Knecht:2001qf`).
   - Singly-virtual ($p^2=0, q^2=-Q^2\to-\infty$): approaches the nonzero constant $+\frac{F}{3M_V^2}$, violating Brodsky--Lepage $1/Q^2$ falloff.

2. **Exact Brodsky--Lepage condition ($\kappa_3^{PV} = -\frac{F^2}{32\sqrt{2}d_m F_V}$, i.e. $\delta_{\mathrm{BL}}=0$)** [@Kampf:2011ty, Eqs. (45)--(48), (51), (53) (`BLc`, `VMD`, `zmena2`)]:
$$
\mathcal{F}_{\pi^0\gamma\gamma}^{\mathrm{R}\chi\mathrm{T}}(p^2,q^2;0)\Big|_{\mathrm{B\text{-}L}} = -\frac{N_C}{12\pi^2 F}\frac{M_V^4}{(p^2-M_V^2)(q^2-M_V^2)} = \mathcal{F}_{\pi^0\gamma\gamma}^{\mathrm{VMD}}(p^2,q^2;0).
$$
   - Singly-virtual ($p^2=0, q^2=-Q^2\to-\infty$): falls as $1/Q^2$, with coefficient $-Q^2\mathcal{F}(0,-Q^2;0)\to \frac{N_C M_V^2}{12\pi^2 F}$ (which numerically sits near $2F$, though not identically equal unless $M_V^2=8\pi^2 F^2/N_C$).
   - Doubly-virtual ($p^2=q^2=-Q^2\to-\infty$): falls as $1/Q^4$, explicitly violating the symmetric OPE Eq. (32) [@Kampf:2011ty, after Eq. (47)].

3. **Modified Brodsky--Lepage fit ($\delta_{\mathrm{BL}} = -0.055 \pm 0.025$)** [@Kampf:2011ty, Eqs. (54), (57) (`mBL`, `BL55`), Fig. 2]:
   Inserting $\kappa_3^{PV} = -\frac{F^2}{32\sqrt{2}d_m F_V}(1+\delta_{\mathrm{BL}})$ into Eq. (43) yields a small $-\delta_{\mathrm{BL}}$ coefficient multiplying $(p^2+q^2)$, giving a slowly growing $-Q^2\mathcal{F}(0,-Q^2;0)$ fitted to `CLEO:1997fho` and `BaBar:2009rrj` data.

The corresponding low-energy ChPT expansion up to $\mathcal{O}(p^6)$ is [@Kampf:2011ty, Eqs. (49)--(50)]:
$$
\mathcal{F}_{\pi^0\gamma\gamma}^{\mathrm{ChPT}}(p^2,q^2;0) = -\frac{N_C}{12\pi^2 F}\left[1 + \frac{p^2+q^2}{M_V^2}\left(1 - \frac{4\pi^2 F^2}{N_C M_V^2}\left(1 + 32\sqrt{2}\frac{d_m F_V}{F^2}\kappa_3^{PV}\right)\right)\right],
$$
reducing to $-\frac{N_C}{12\pi^2 F}\left(1+\frac{p^2+q^2}{M_V^2}\right)$ at exact Brodsky--Lepage ($\delta_{\mathrm{BL}}=0$).

# Related radiative decays, $\pi(1300)$ TFF, and $\pi^0$-pole HLbL

- **$\rho\to\pi\gamma$**: Defining $\frac{2e F_V}{M_V}\left|\frac{\mathcal{A}_{\rho\to\pi\gamma}}{\mathcal{A}_{\pi\to\gamma\gamma}}\right| \equiv 1+x$, `Kampf:2011ty` obtains $x = \frac{4\pi^2 F^2}{M_V^2 N_C}\delta_{\mathrm{BL}} = -0.010 \pm 0.005$ (vs updated experimental $x = -0.003 \pm 0.054$) and $\Gamma_{\rho\to\pi\gamma} = 67.0 \pm 2.3\,\mathrm{keV}$ [@Kampf:2011ty, Eqs. (58)--(66)].
- **$\pi(1300)\to\gamma^*\gamma^*$**: From Eq. (41), the on-shell $\pi(1300)$ transition form factor is [@Kampf:2011ty, Eq. (68) (`cLMDP`)]:
$$
\mathcal{F}_{P\gamma\gamma}^{\mathrm{R}\chi\mathrm{T}}(p^2,q^2;m_P^2) = \frac{8\sqrt{2}}{3}F_V\frac{\sqrt{2}\kappa_3^{PV}(2M_V^2-p^2-q^2) - F_V\kappa^{VVP}}{(p^2-M_V^2)(q^2-M_V^2)},
$$
giving $\Gamma_{\pi'\to\gamma\gamma} = \left(\frac{\alpha F^2}{6\sqrt{2}d_m M_V^2}\right)^2 \pi m_{\pi'}^3(\delta_{\mathrm{BL}}-\delta_A)^2 \approx (1514.0\,\mathrm{eV})(\delta_{\mathrm{BL}}-\delta_A)^2$ [@Kampf:2011ty, Eq. (73)] and $4\,\mathrm{keV}\lesssim \Gamma_{\pi'\to\rho\gamma} \lesssim 30\,\mathrm{keV}$ [@Kampf:2011ty, Sec. 6].
- **$\pi^0$-pole HLbL**: Using the fully off-shell $\pi^0$ form factor Eq. (42) with a $10\,\mathrm{GeV}$ cutoff yields $a_\mu^{\mathrm{LbyL};\pi^0} = (65.8 \pm 1.2)\times 10^{-11}$ (model uncertainty only; Table 8 compares VMD $57.2$, LMD $73.7$, LMD+V on-shell $58.2$, LMD+V off-shell $72\pm 12$ in units of $10^{-11}$) [@Kampf:2011ty, Eq. (78), Table 8 (`tab:g2`)].
