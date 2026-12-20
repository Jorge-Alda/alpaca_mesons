---
title: Odd-intrinsic-parity RChT conventions and operator basis
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Kampf:2011ty, Ruiz-Femenia:2003jdx, Roig:2013baa, Ecker:1988te]
provenance: literature
---

# Metric, Levi-Civita convention, and canonical conversion

The auditable source is `memory/sources/Kampf:2011ty/Draft9.tex`. All formulas below are literal to `Kampf:2011ty` unless explicitly marked as canonical-convention conversions.

- **Metric**: $(+,-,-,-)$, fixed by the kinetic Lagrangian in [@Kampf:2011ty, Eq. (10)].
- **Levi-Civita orientation**: `Kampf:2011ty` explicitly adopts $\epsilon_{0123}=+1$ (hence $\epsilon^{0123}=-1$) [@Kampf:2011ty, Sec. 3, before Eq. (19)] and $\gamma_5 = i\gamma^0\gamma^1\gamma^2\gamma^3$ [@Kampf:2011ty, Sec. 4.1, after Eq. (29)].
- **Repository canonical conversion**: This orientation matches the original source conventions of `Ruiz-Femenia:2003jdx` and `Roig:2013baa`, and is opposite to the repository canonical choice $\epsilon^{0123}=+1$ ($\epsilon_{0123}=-1$) in the [conversion record](../../rcht/odd-parity/levi-civita-convention.md). Since every odd-intrinsic-parity monomial $\mathcal{O}_i^X$ is linear in the Levi-Civita tensor, converting to the canonical convention preserves the Lagrangian when every odd-parity coupling flips sign,
$$
\epsilon_{\mu\nu\alpha\beta}^{\mathrm{canon}} = -\epsilon_{\mu\nu\alpha\beta}^{\mathrm{source}},
\qquad
\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}},
\qquad
C_i^{W,\mathrm{canon}} = -C_i^{W,\mathrm{source}},
$$
while all even-parity couplings ($F, F_V, G_V, F_A, c_d, c_m, d_m, d_{m0}$) and resonance masses ($M_V, M_A, M_S, M_P$) remain unchanged.

# Chiral building blocks and resonance normalizations

Working in the chiral limit with the $\eta'$ integrated out into enhanced double-trace couplings (analyzed in Appendix A), `Kampf:2011ty` defines the octet Goldstone-boson matrix [@Kampf:2011ty, Eqs. (1)--(2)]:
$$
u(\phi)=\exp\!\left(i\frac{\phi}{\sqrt{2}F}\right), \qquad \phi=\frac{1}{\sqrt{2}}\lambda^a\phi^a,
$$
with standard Gell-Mann matrices $\lambda^a$ and $\phi_{11}=\frac{1}{\sqrt{2}}\pi^0+\frac{1}{\sqrt{6}}\eta_8$, $\phi_{22}=-\frac{1}{\sqrt{2}}\pi^0+\frac{1}{\sqrt{6}}\eta_8$, $\phi_{33}=-\frac{2}{\sqrt{6}}\eta_8$, $\phi_{12}=\pi^+$, $\phi_{13}=K^+$, $\phi_{23}=K^0$.

The chiral covariant building blocks are [@Kampf:2011ty, Eqs. (3)--(6)]:
$$
\begin{aligned}
u_\mu &= u_\mu^\dagger = i\left\{u^\dagger(\partial_\mu - ir_\mu)u - u(\partial_\mu - i\ell_\mu)u^\dagger\right\},\\
\chi_\pm &= u^\dagger \chi u^\dagger \pm u \chi^\dagger u, \qquad \chi = 2B_0(s+ip),\\
f_\pm^{\mu\nu} &= u F_L^{\mu\nu} u^\dagger \pm u^\dagger F_R^{\mu\nu} u,\\
h_{\mu\nu} &= \nabla_\mu u_\nu + \nabla_\nu u_\mu,
\end{aligned}
$$
with $v^\mu=\frac{1}{2}(r^\mu+\ell^\mu)$, $a^\mu=\frac{1}{2}(r^\mu-\ell^\mu)$,
$$
F_R^{\mu\nu} = \partial^\mu r^\nu - \partial^\nu r^\mu - i[r^\mu, r^\nu], \qquad
F_L^{\mu\nu} = \partial^\mu \ell^\nu - \partial^\nu \ell^\mu - i[\ell^\mu, \ell^\nu],
$$
and covariant derivative $\nabla_\mu X = \partial_\mu X + [\Gamma_\mu, X]$ (the source Eq. (5) has a typographical omission of $X$ after $\partial_\mu$), where
$$
\Gamma_\mu = \frac{1}{2}\left\{u^\dagger(\partial_\mu - ir_\mu)u + u(\partial_\mu - i\ell_\mu)u^\dagger\right\}.
$$

Massive $U(3)$ nonet resonances $R\in\{V(1^{--}), A(1^{++}), S(0^{++}), P(0^{-+})\}$ are decomposed as [@Kampf:2011ty, Eqs. (7)--(8)]:
$$
R = \frac{1}{\sqrt{3}} R_0 + \sum_{i=1}^{8}\frac{\lambda_i}{\sqrt{2}} R_i,
$$
using antisymmetric tensor fields $V_{\mu\nu}, A_{\mu\nu}$ for spin-1 states. The kinetic and leading even-parity Lagrangians are [@Kampf:2011ty, Eqs. (10), (13), (14) (`LR`)]:
$$
\mathcal{L}_{GB}^{(2)} = \frac{F^2}{4}\langle u_\mu u^\mu + \chi_+\rangle,
$$
$$
\mathcal{L}_{RR,\mathrm{kin}} = -\frac{1}{2}\langle \nabla^\mu R_{\mu\nu}\nabla_\alpha R^{\alpha\nu}\rangle + \frac{1}{4}M_R^2\langle R_{\mu\nu}R^{\mu\nu}\rangle + \frac{1}{2}\langle \nabla^\alpha R'\nabla_\alpha R'\rangle - \frac{1}{2}M_{R'}^2\langle R' R'\rangle,
$$
with $R\in\{V,A\}$ and $R'\in\{S,P\}$, and
$$
\begin{aligned}
\mathcal{L}_R^{(4)} &= c_d\langle S u^\mu u_\mu\rangle + c_m\langle S\chi_+\rangle + id_m\langle P\chi_-\rangle + i\frac{d_{m0}}{N_F}\langle P\rangle\langle\chi_-\rangle\\
&\quad + \frac{F_V}{2\sqrt{2}}\langle V_{\mu\nu}f_+^{\mu\nu}\rangle + \frac{iG_V}{2\sqrt{2}}\langle V_{\mu\nu}[u^\mu,u^\nu]\rangle + \frac{F_A}{2\sqrt{2}}\langle A_{\mu\nu}f_-^{\mu\nu}\rangle.
\end{aligned}
$$
Because $V_{\mu\nu}$ is antisymmetric, $\frac{iG_V}{2\sqrt{2}}\langle V_{\mu\nu}[u^\mu,u^\nu]\rangle = \frac{iG_V}{\sqrt{2}}\langle V_{\mu\nu}u^\mu u^\nu\rangle$, so $F_V$ and $G_V$ match the normalizations of `Ecker:1988te` and `Ruiz-Femenia:2003jdx`. All couplings in $\mathcal{L}_R^{(4)}$ scale as $\mathcal{O}(N_C^{1/2})$, including the $\eta'$-enhanced double-trace coupling $d_{m0} = \frac{d_0}{M_0^2}\frac{F\sqrt{N_F}}{2\sqrt{2}}$ [@Kampf:2011ty, Appendix A, Eq. (112) (`dm0con`)].

# Odd-intrinsic-parity $\mathcal{O}(p^6)$ operator basis

The pure Goldstone leading-order odd Lagrangian is the Wess--Zumino--Witten term $\mathcal{L}_{WZW}$ with prefactor $\frac{N_C}{48\pi^2}\epsilon^{\mu\nu\alpha\beta}$ [@Kampf:2011ty, Eq. (19)]. Using partial integration, the $\mathcal{O}(p^2)$ equation of motion $\nabla^\mu u_\mu = \frac{i}{2}(\chi_- - \frac{1}{N_F}\langle\chi_-\rangle)$, Bianchi identities, the Schouten identity, and the identity $\nabla^\mu h_{\mu\nu} = \nabla_\nu h^\mu_\mu - 2[u^\mu, i\Gamma_{\mu\nu}] - \nabla^\mu f_{-\mu\nu}$ [@Kampf:2011ty, Eqs. (20)--(23)], `Kampf:2011ty` constructs the complete large-$N_C$ odd-intrinsic-parity resonance basis contributing to $\mathcal{O}(p^6)$ chiral LECs [@Kampf:2011ty, Eqs. (24)--(25) (`reslag`)]:
$$
\mathcal{L}_{R\chi T}^{(6,\mathrm{odd})} = \sum_X \sum_i \kappa_i^X \mathcal{O}_i^X,
\qquad
\mathcal{O}_i^X = \varepsilon^{\mu\nu\alpha\beta}\widehat{\mathcal{O}}_{i\,\mu\nu\alpha\beta}^X,
$$
where $X\in\{V, A, P, S, VV, AA, SA, SV, VA, PA, PV, VVP, VAS, AAP\}$. Note on index placement: Eq. (24) writes $\varepsilon^{\mu\nu\alpha\beta}\widehat{\mathcal{O}}_{i\,\mu\nu\alpha\beta}^X$, while Tables 1--7 list the tensors with upper Lorentz indices under the column heading $\widehat{\mathcal{O}}_{i\,\mu\nu\alpha\beta}^X$; the explicit contractions in Appendices A and B (e.g. `Draft9.tex` lines 2158--2189 and 2404--2420) confirm that $\mathcal{O}_i^X$ is formed by contracting $\varepsilon_{\mu\nu\alpha\beta}$ with the upper-index tensor expressions in Tables 1--7 (equivalently $\varepsilon^{\mu\nu\alpha\beta}$ with all four indices lowered).

`Kampf:2011ty` does **not** use the $(c_1\dots c_7, d_1\dots d_4)$ basis of `Ruiz-Femenia:2003jdx`; instead, all vector, pseudoscalar, and multi-resonance odd interactions are parameterized by $\kappa_i^X$. The dictionary linking $\kappa_i^{VV}$ to $d_1\dots d_4$ is recorded from `Roig:2013baa` in [anomalous-rcht-bases-and-double-trace.md](../Roig:2013baa/anomalous-rcht-bases-and-double-trace.md).

## Single-vector monomials $\widehat{\mathcal{O}}_i^V$ ($VJP$ and $VPPP$ structures)

From [@Kampf:2011ty, Table 1 (`tab:prvni`)], with coupling dimension $[\kappa_i^V] = \mathrm{GeV}^{-1}$:

| $i$ | $\widehat{\mathcal{O}}_i^V$ (contracted with $\varepsilon_{\mu\nu\alpha\beta}$) | $i$ | $\widehat{\mathcal{O}}_i^V$ (contracted with $\varepsilon_{\mu\nu\alpha\beta}$) |
|---|---|---|---|
| 1 | $i\langle V^{\mu\nu}(h^{\alpha\sigma}u_\sigma u^\beta - u^\beta u_\sigma h^{\alpha\sigma})\rangle$ | 11 | $\langle V^{\mu\nu}\{f_+^{\alpha\rho},f_-^{\beta\sigma}\}\rangle g_{\rho\sigma}$ |
| 2 | $i\langle V^{\mu\nu}(u_\sigma h^{\alpha\sigma}u^\beta - u^\beta h^{\alpha\sigma}u_\sigma)\rangle$ | 12 | $\langle V^{\mu\nu}\{f_+^{\alpha\rho},h^{\beta\sigma}\}\rangle g_{\rho\sigma}$ |
| 3 | $i\langle V^{\mu\nu}(u_\sigma u^\beta h^{\alpha\sigma} - h^{\alpha\sigma}u^\beta u_\sigma)\rangle$ | 13 | $i\langle V^{\mu\nu}f_+^{\alpha\beta}\rangle\langle\chi_-\rangle$ |
| 4 | $i\langle [V^{\mu\nu},\nabla^\alpha\chi_+]u^\beta\rangle$ | 14 | $i\langle V^{\mu\nu}\{f_+^{\alpha\beta},\chi_-\}\rangle$ |
| 5 | $i\langle V^{\mu\nu}[f_-^{\alpha\beta}, u_\sigma u^\sigma]\rangle$ | 15 | $i\langle V^{\mu\nu}[f_-^{\alpha\beta},\chi_+]\rangle$ |
| 6 | $i\langle V^{\mu\nu}(f_-^{\alpha\sigma}u^\beta u_\sigma - u_\sigma u^\beta f_-^{\alpha\sigma})\rangle$ | 16 | $\langle V^{\mu\nu}\{\nabla^\alpha f_+^{\beta\sigma}, u_\sigma\}\rangle$ |
| 7 | $i\langle V^{\mu\nu}(u_\sigma f_-^{\alpha\sigma}u^\beta - u^\beta f_-^{\alpha\sigma}u_\sigma)\rangle$ | 17 | $\langle V^{\mu\nu}\{\nabla_\sigma f_+^{\alpha\sigma}, u^\beta\}\rangle$ |
| 8 | $i\langle V^{\mu\nu}(f_-^{\alpha\sigma}u_\sigma u^\beta - u^\beta u_\sigma f_-^{\alpha\sigma})\rangle$ | 18 | $\langle V^{\mu\nu} u^\alpha u^\beta\rangle\langle\chi_-\rangle$ |
| 9 | $\langle V^{\mu\nu}\{\chi_-, u^\alpha u^\beta\}\rangle$ | | |
| 10 | $\langle V^{\mu\nu} u^\alpha \chi_- u^\beta\rangle$ | | |

Among these, $\mathcal{O}_{12}^V$, $\mathcal{O}_{14}^V$, $\mathcal{O}_{16}^V$, $\mathcal{O}_{17}^V$ enter the $\langle VVP\rangle$ Green function and $P\to\gamma^*\gamma^*$ TFF, while the $\eta'$-enhanced double-trace operator $\mathcal{O}_{13}^V$ enters $C_8^W$ ($\eta\to\gamma\gamma$) [@Kampf:2011ty, Sec. 4.1, Eqs. (34), (77)]. Operators $\mathcal{O}_{1,2,3,9,10,18}^V$ carry $VPPP$ structures.

## Two-vector, pseudoscalar-resonance, and three-resonance monomials relevant to $P\gamma^*\gamma^*$

From [@Kampf:2011ty, Tables 3, 4, 6, 7] (asterisk $^*$ denotes operators eliminable by resonance field redefinitions for $\mathcal{O}(p^6)$ LEC saturation; see caveat below):

- **Single-$P$ monomials** ($\widehat{\mathcal{O}}_i^P$, Table 3; $[\kappa_i^P]=\mathrm{GeV}^{-1}$; row 6 is blank in the source):
  - $\widehat{\mathcal{O}}_1^P = \langle P\{f_-^{\mu\nu},f_-^{\alpha\beta}\}\rangle$, $\widehat{\mathcal{O}}_2^P = i\langle P u^\alpha f_+^{\mu\nu} u^\beta\rangle$, $\widehat{\mathcal{O}}_3^P = i\langle P\{f_+^{\mu\nu}, u^\alpha u^\beta\}\rangle$, $\widehat{\mathcal{O}}_4^P = \langle P u^\mu u^\nu u^\alpha u^\beta\rangle$,
  - $\widehat{\mathcal{O}}_5^P = \langle P\{f_+^{\mu\nu},f_+^{\alpha\beta}\}\rangle$ (enters $\langle VVP\rangle$).
- **Two-vector monomials** ($\widehat{\mathcal{O}}_i^{VV}$, Table 4; dimensionless $\kappa_i^{VV}$):
  - $1^*$: $i\langle V^{\mu\nu}V^{\alpha\beta}\rangle\langle\chi_-\rangle$ (double trace, $\eta'$-enhanced; enters $C_8^W$),
  - $2^*$: $i\langle\{V^{\mu\nu},V^{\alpha\beta}\}\chi_-\rangle$ (enters $\langle VVP\rangle$),
  - $3$: $\langle\{\nabla_\sigma V^{\mu\nu}, V^{\alpha\sigma}\}u^\beta\rangle$ (enters $\langle VVP\rangle$),
  - $4$: $\langle\{\nabla^\beta V^{\mu\nu}, V^{\alpha\sigma}\}u_\sigma\rangle$.
- **$PV$ monomials** ($\widehat{\mathcal{O}}_i^{PV}$, Table 6; dimensionless $\kappa_i^{PV}$):
  - $1^*$: $i\langle\{V^{\mu\nu},P\}u^\alpha u^\beta\rangle$,
  - $2^*$: $i\langle V^{\mu\nu} u^\alpha P u^\beta\rangle$,
  - $3^*$: $\langle\{V^{\mu\nu},P\}f_+^{\alpha\beta}\rangle$ (enters $\langle VVP\rangle$ and $\pi^0\to\gamma^*\gamma^*$).
- **Three-resonance monomials** ($\widehat{\mathcal{O}}_i^{RRR}$, Table 7; $[\kappa^{RRR}]=\mathrm{GeV}$):
  - $1^*$ ($\kappa^{VVP}$, also written $\kappa_{VVP}$): $\langle V^{\mu\nu}V^{\alpha\beta}P\rangle$ (enters $\langle VVP\rangle$ and $\pi'\to\gamma^*\gamma^*$),
  - $2^*$ ($\kappa^{VAS}$): $i\langle[V^{\mu\nu},A^{\alpha\beta}]S\rangle$ (enters $\langle VAS\rangle$),
  - $3^*$ ($\kappa^{AAP}$): $\langle A^{\mu\nu}A^{\alpha\beta}P\rangle$.

The remaining sectors in Tables 2--6 comprise 16 single-$A$ operators ($\widehat{\mathcal{O}}_{1\dots 16}^A$), 2 single-$S$ operators ($\widehat{\mathcal{O}}_{1,2}^S$), 4 $AA$ operators (same form as $VV$), 2 $SA$ ($1^*,2^*$), 2 $SV$ ($1^*,2$), 6 $VA$ ($1^*\dots 6^*$), and 2 $PA$ ($1^*,2$) operators [@Kampf:2011ty, Tables 2--6].

## Field-redefinition caveat

Redefining the resonance fields eliminates the 20 starred operators ($\mathcal{O}_{1,2}^{VV}$, $\mathcal{O}_{1,2}^{AA}$, $\mathcal{O}_{1,2}^{SA}$, $\mathcal{O}_1^{SV}$, $\mathcal{O}_{1\dots 6}^{VA}$, $\mathcal{O}_1^{PA}$, $\mathcal{O}_{1,2,3}^{PV}$, $\mathcal{O}^{VVP}$, $\mathcal{O}^{VAS}$, $\mathcal{O}^{AAP}$) up to $\mathcal{O}(p^8)$ terms, shifting their contributions into effective couplings $\overline{\kappa_i^X}$ [@Kampf:2011ty, Sec. 3, Eqs. (26)--(27), Appendix B]. While the truncated Lagrangian $\overline{\mathcal{L}_{R\chi T}^{(6,\mathrm{odd})}}$ reproduces identical $\mathcal{O}(p^6)$ ChPT LECs, `Kampf:2011ty` demonstrates that it is **not** equivalent at the resonance level: using the truncated Lagrangian makes the $\langle VVP\rangle$ OPE impossible without imposing $M_V = 4\pi F/\sqrt{N_C}$, and makes the $\langle VAS\rangle$ OPE impossible altogether [@Kampf:2011ty, Sec. 4.3].
