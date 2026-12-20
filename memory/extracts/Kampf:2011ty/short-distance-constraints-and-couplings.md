---
title: Short-distance constraints and odd-parity coupling determinations
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Kampf:2011ty, Ruiz-Femenia:2003jdx, Roig:2013baa, CLEO:1997fho, BaBar:2009rrj, Kaiser:2000gs]
provenance: literature
---

# Convention note

All equations below are quoted literally from `Kampf:2011ty` (`memory/sources/Kampf:2011ty/Draft9.tex`), which uses $\epsilon_{0123}=+1$ ($\epsilon^{0123}=-1$). To convert any odd-parity coupling $\kappa_i^X$ or LEC $C_i^W$ to the repository canonical orientation $\epsilon^{0123}=+1$ ($\epsilon_{0123}=-1$), apply $\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$ and $C_i^{W,\mathrm{canon}} = -C_i^{W,\mathrm{source}}$ while leaving even-parity parameters ($F, F_V, G_V, F_A, c_m, d_m, M_R$) unchanged; canonical-sign values are explicitly noted alongside the source values below.

# $\langle VVP\rangle$ correlator and OPE constraints

With vector current $V_\mu^a = \bar q \gamma_\mu \frac{\lambda^a}{2} q$ and pseudoscalar density $P^a = \bar q i\gamma_5 \frac{\lambda^a}{2} q$, `Kampf:2011ty` defines [@Kampf:2011ty, Eqs. (28)--(30)]:
$$
\Pi_{\mu\nu}^{abc}(p,q) = \int d^4x\,d^4y\, e^{ip\cdot x + iq\cdot y}\langle 0|T[V_\mu^a(x) V_\nu^b(y) P^c(0)]|0\rangle = d^{abc}\epsilon_{\mu\nu\alpha\beta}p^\alpha q^\beta \Pi(p^2,q^2;r^2),
$$
where $r = -(p+q)$. The three QCD OPE limits are [@Kampf:2011ty, Eqs. (31)--(33) (`ope`, `ope1`, `ope2`)]:
$$
\begin{aligned}
\Pi((\lambda p)^2, (\lambda q)^2; (\lambda r)^2) &= \frac{B_0 F^2}{2\lambda^4}\frac{p^2+q^2+r^2}{p^2 q^2 r^2} + \mathcal{O}(\lambda^{-6}),\\
\Pi((\lambda p)^2, (q-\lambda p)^2; q^2) &= \frac{B_0 F^2}{\lambda^2}\frac{1}{p^2 q^2} + \mathcal{O}(\lambda^{-3}),\\
\Pi((\lambda p)^2, q^2; (q+\lambda p)^2) &= \frac{1}{\lambda^2}\frac{1}{p^2}\Pi_{VT}(q^2) + \mathcal{O}(\lambda^{-3}).
\end{aligned}
$$

Evaluating all tree-level diagrams from $\mathcal{L}_{R\chi T}^{(6,\mathrm{odd})}$ (including $P$-resonance exchange) gives [@Kampf:2011ty, Eq. (34) (`Pirchit`)]:
$$
\begin{aligned}
\frac{1}{B_0}\Pi^{\mathrm{R}\chi\mathrm{T}}(p^2,q^2;r^2) &= \Bigg[ -\frac{N_C}{16\pi^2 r^2} + \frac{4F_V^2\kappa_3^{VV}p^2}{r^2(p^2-M_V^2)(q^2-M_V^2)} - \frac{16\sqrt{2}d_m F_V\kappa_3^{PV}}{(p^2-M_V^2)(r^2-M_P^2)} - \frac{32 d_m\kappa_5^P}{r^2-M_P^2}\\
&\quad - \frac{8 d_m F_V^2\kappa^{VVP}}{(p^2-M_V^2)(q^2-M_V^2)(r^2-M_P^2)} + \frac{2F_V^2}{(p^2-M_V^2)(q^2-M_V^2)}\left(8\kappa_2^{VV}-\kappa_3^{VV}\right)\\
&\quad - \frac{2\sqrt{2}F_V}{r^2(p^2-M_V^2)}\left(p^2(\kappa_{16}^V+2\kappa_{12}^V) - q^2(\kappa_{16}^V-2\kappa_{17}^V+2\kappa_{12}^V) - r^2(8\kappa_{14}^V+\kappa_{16}^V+2\kappa_{12}^V)\right)\Bigg]\\
&\quad + (p\leftrightarrow q).
\end{aligned}
$$

Imposing the two-momentum OPE Eq. (31) yields six short-distance constraints [@Kampf:2011ty, Eq. (35) (`opecon`), source $\epsilon_{0123}=+1$]:
$$
\begin{aligned}
\kappa_{14}^V &= \frac{N_C}{256\sqrt{2}\pi^2 F_V}, &
\kappa_{16}^V + 2\kappa_{12}^V &= -\frac{N_C}{32\sqrt{2}\pi^2 F_V}, &
\kappa_{17}^V &= -\frac{N_C}{64\sqrt{2}\pi^2 F_V}, &
\kappa_5^P &= 0,\\
\kappa_2^{VV} &= \frac{F^2 + 16\sqrt{2}d_m F_V \kappa_3^{PV}}{32 F_V^2} - \frac{N_C M_V^2}{512\pi^2 F_V^2}, &
8\kappa_2^{VV} - \kappa_3^{VV} &= \frac{F^2}{8 F_V^2}.
\end{aligned}
$$
Equivalently, in the **repository canonical convention** ($\epsilon^{0123}=+1$, $\kappa_i^{X,\mathrm{canon}}=-\kappa_i^{X,\mathrm{source}}$):
$$
\begin{aligned}
\kappa_{14}^{V,\mathrm{canon}} &= -\frac{N_C}{256\sqrt{2}\pi^2 F_V}, &
\kappa_{16}^{V,\mathrm{canon}} + 2\kappa_{12}^{V,\mathrm{canon}} &= +\frac{N_C}{32\sqrt{2}\pi^2 F_V}, &
\kappa_{17}^{V,\mathrm{canon}} &= +\frac{N_C}{64\sqrt{2}\pi^2 F_V}, &
\kappa_5^{P,\mathrm{canon}} &= 0,\\
\kappa_2^{VV,\mathrm{canon}} &= \frac{N_C M_V^2}{512\pi^2 F_V^2} - \frac{F^2}{32 F_V^2} + \frac{d_m \kappa_3^{PV,\mathrm{canon}}}{\sqrt{2}F_V}, &
8\kappa_2^{VV,\mathrm{canon}} - \kappa_3^{VV,\mathrm{canon}} &= -\frac{F^2}{8 F_V^2}.
\end{aligned}
$$
In the vector-only limit ($\kappa_3^{PV}=0$), these match `Ruiz-Femenia:2003jdx` via $\kappa_2^{VV}=\frac{d_1}{8}+d_2$ and $\kappa_3^{VV}=d_3$ as cross-checked in `Roig:2013baa`.

`Kampf:2011ty` notes in the footnote to Eq. (36) that Eq. (35) automatically satisfies the one-momentum OPE Eq. (33), whereas the symmetric high-momentum OPE Eq. (32) cannot be satisfied unless $\kappa_3^{PV}=0$, which conflicts with the Brodsky--Lepage falloff of the $\pi^0$ TFF. After inserting Eq. (35), $\Pi^{\mathrm{R}\chi\mathrm{T}}$ reduces to an LMD+P form depending on two free parameters $\kappa_3^{PV}$ and $\kappa^{VVP}$ [@Kampf:2011ty, Eq. (36)]:
$$
\begin{aligned}
\frac{1}{B_0}\Pi^{\mathrm{R}\chi\mathrm{T}}(p^2,q^2;r^2) &= \frac{F^2}{2}\frac{(p^2+q^2+r^2)-\frac{N_C M_V^4}{4\pi^2 F^2}}{(p^2-M_V^2)(q^2-M_V^2)r^2} - \frac{16 d_m F_V^2 \kappa^{VVP}}{(r^2-M_P^2)(p^2-M_V^2)(q^2-M_V^2)}\\
&\quad - \frac{16\sqrt{2} d_m F_V \kappa_3^{PV}\left[(p^2+q^2)M_P^2 - 2 r^2 M_V^2\right]}{r^2(r^2-M_P^2)(q^2-M_V^2)(p^2-M_V^2)}.
\end{aligned}
$$
Setting $\kappa^{VVP}=\kappa_3^{PV}=0$ (or $M_P\to\infty$) recovers the LMD ansatz [@Kampf:2011ty, Eq. (37)].

# $\langle VAS\rangle$ OPE constraints

For the $\langle VAS\rangle$ correlator $\Pi_{\mu\nu}^{abc}(p,q) = f^{abc}\epsilon_{\mu\nu\alpha\beta}p^\alpha q^\beta \Pi(p^2,q^2;r^2)$, matching the RChT expression [@Kampf:2011ty, Eq. (81) (`VASrcht`)] to the two-momentum OPE $\Pi((\lambda p)^2,(\lambda q)^2;(\lambda r)^2)=\frac{B_0 F^2}{2\lambda^4}\frac{p^2-q^2-r^2}{p^2 q^2 r^2}+\mathcal{O}(\lambda^{-6})$ [@Kampf:2011ty, Eq. (82)] gives [@Kampf:2011ty, Eq. (83) (`OPEvas`), source $\epsilon_{0123}=+1$]:
$$
\kappa_2^S = \kappa_{14}^A = 0, \qquad \kappa_4^V = 2\kappa_{15}^V, \qquad
\kappa_6^{VA} = \frac{F^2}{32 F_A F_V}, \qquad
F_V(2\kappa_1^{SV}+\kappa_2^{SV}) = 2F_A \kappa_1^{SA} = \frac{F^2}{16\sqrt{2} c_m},
$$
leaving only $\kappa^{VAS}$ free [@Kampf:2011ty, Eq. (84)]. (In the canonical convention $\epsilon^{0123}=+1$, the inhomogeneous right-hand sides for $\kappa_6^{VA}$, $2\kappa_1^{SV}+\kappa_2^{SV}$, and $\kappa_1^{SA}$ reverse sign.)

# Phenomenological inputs and explicit coupling values

`Kampf:2011ty` uses the following even-sector and mass inputs [@Kampf:2011ty, Eqs. (55)--(56) (`phen1`, `phen2`), Eq. (88)]:
$$
M_V = m_\rho \approx 0.775\,\mathrm{GeV}, \qquad M_P = m_{\pi'} \approx 1.3\,\mathrm{GeV}, \qquad F = F_\pi \approx 92.22\,\mathrm{MeV},
$$
$$
F_V = F_\rho = 146.3 \pm 1.2\,\mathrm{MeV}, \qquad d_m \approx 26\,\mathrm{MeV}, \qquad M_S = m_{a_0} \approx 984.7\,\mathrm{MeV}, \qquad c_m \approx 42\,\mathrm{MeV},
$$
with $M_A$ and $F_A$ fixed from the Weinberg sum rules in the $\langle VAS\rangle$ numerical evaluation [@Kampf:2011ty, after Eq. (88)].

## Brodsky--Lepage and phenomenological determinations of odd couplings

1. **$\kappa_3^{PV}$ from singly-virtual $\pi^0\to\gamma^*\gamma$**: Exact Brodsky--Lepage scaling $\mathcal{F}_{\pi^0\gamma\gamma}(0,-Q^2;m_\pi^2)\sim -1/Q^2$ requires [@Kampf:2011ty, Eq. (46) (`BLc`)]:
$$
\kappa_3^{PV} = -\frac{F^2}{32\sqrt{2} d_m F_V} \qquad \text{(source } \epsilon_{0123}=+1\text{)}.
$$
Allowing a deviation $\delta_{\mathrm{BL}}$ to accommodate `BaBar:2009rrj` and `CLEO:1997fho` data [@Kampf:2011ty, Eqs. (54), (57) (`mBL`, `BL55`)]:
$$
\kappa_3^{PV} = -\frac{F^2}{32\sqrt{2} d_m F_V}(1 + \delta_{\mathrm{BL}}), \qquad \delta_{\mathrm{BL}} = -0.055 \pm 0.025.
$$
In the canonical convention ($\epsilon^{0123}=+1$), $\kappa_3^{PV,\mathrm{canon}} = +\frac{F^2}{32\sqrt{2}d_m F_V}(1+\delta_{\mathrm{BL}})$. (Note: `Kampf:2011ty` reports the analytical formula and $\delta_{\mathrm{BL}}$, not a separate rounded numerical number for $\kappa_3^{PV}$.)

2. **$\kappa^{VVP}$ from $\pi(1300)\to\gamma\gamma$**: Parameterizing the suppression required by the Belle upper bound $\Gamma_{\pi'\to\gamma\gamma} < 72\,\mathrm{eV}$ [@Kampf:2011ty, Eqs. (67), (72), (74)--(75)]:
$$
\kappa_{VVP} = -\frac{F^2 M_V^2}{16 d_m F_V^2}(1 + \delta_A), \qquad -0.27 \lesssim \delta_A \lesssim 0.16,
$$
yielding the numerical estimate [@Kampf:2011ty, Eq. (75)]:
$$
\kappa_{VVP} \approx (-0.57 \pm 0.13)\,\mathrm{GeV} \qquad \text{(source } \epsilon_{0123}=+1\text{; canonical: } (+0.57 \pm 0.13)\,\mathrm{GeV}\text{)}.
$$

3. **$\kappa^{VAS}$ from $C_{11}^W$**: Using $C_{11}^W = (0.68 \pm 0.21)\times 10^{-3}\,\mathrm{GeV}^{-2}$ from $K^+\to\ell^+\nu\gamma$ data together with the OPE Eq. (83) and Weinberg sum rules gives [@Kampf:2011ty, Eq. (89)]:
$$
\kappa^{VAS} = (0.61 \pm 0.40)\,\mathrm{GeV} \qquad \text{(source } \epsilon_{0123}=+1\text{; canonical: } (-0.61 \pm 0.40)\,\mathrm{GeV}\text{)}.
$$

4. **Unfixed couplings**: `Kampf:2011ty` does **not** numerically determine the remaining odd-parity couplings individually. In particular, $\kappa_{12}^V$ and $\kappa_{16}^V$ are fixed only in the combination $\kappa_{16}^V+2\kappa_{12}^V$, while the $\eta'$-enhanced double-trace couplings $\kappa_{13}^V, \kappa_1^{VV}$ (and $d_{m0}$), as well as $\kappa_4^{VV}$ and the $VPPP$ couplings $\kappa_{1,2,3,9,10,18}^V$, are left undetermined [@Kampf:2011ty, Sec. 4.1 after Eq. (77), Sec. 5].

# $\mathcal{O}(p^6)$ anomalous LEC saturation

Matching the low-energy expansion of the $\langle VVP\rangle$ correlator to ChPT gives [@Kampf:2011ty, Eqs. (38)--(40) (`Pichpt`, `C7C22`, `C7C22ope`)]:
$$
\begin{aligned}
C_7^W &= \frac{F^2}{64 M_V^4} + \frac{d_m F_V(-2\sqrt{2}\kappa_3^{PV}M_V^2 + F_V\kappa^{VVP})}{2 M_P^2 M_V^4} = \frac{F^2}{64 M_V^4}\left(1 + 2\frac{M_V^2}{M_P^2}(\delta_{\mathrm{BL}}-\delta_A)\right)\\
&\approx (0.35 \pm 0.07)\times 10^{-3}\,\mathrm{GeV}^{-2},\\
C_{22}^W &= -\frac{F^2}{16 M_V^4} + \frac{N_C}{64\pi^2 M_V^2} - \frac{2\sqrt{2}d_m F_V\kappa_3^{PV}}{M_V^4}.
\end{aligned}
$$
[@Kampf:2011ty, Eq. (76) (`CW7`)]. For $C_8^W$ (dropping the numerically small $\delta_{\mathrm{BL}}$ term), [@Kampf:2011ty, Eq. (77)]:
$$
C_8^W = \frac{N_C}{768 M_0^2 \pi^2} - \frac{N_C}{512\pi^2 M_V^2} - \frac{F_V\kappa_{13}^V}{\sqrt{2}M_V^2} + \frac{F_V^2\kappa_1^{VV}}{2 M_V^4} + \frac{d_{m0}F^2}{96 d_m M_P^2 M_V^2} + \frac{d_{m0}F_V^2\kappa_{VVP}}{6 M_P^2 M_V^4},
$$
where the leading $\mathcal{O}(N_C^2)$ term comes from $\eta'$ exchange (`Kaiser:2000gs`, Appendix A). Integrating out all resonances saturates 21 of the 23 $\mathcal{O}(p^6)$ odd-parity LECs $C_1^W\dots C_{23}^W$ (with $C_3^W = C_{18}^W = 0$ at leading $1/N_C$, and $\mathcal{O}(N_C^2)$ $\eta'$ terms in $C_6^W, C_8^W, C_{10}^W$) and yields one coupling-independent relation [@Kampf:2011ty, Sec. 5, Eqs. (91)--(92) (`satCW`)]:
$$
\frac{F_V^2}{2 G_V} C_{12}^W = F_V(C_{14}^W - C_{15}^W) + G_V C_{22}^W.
$$
