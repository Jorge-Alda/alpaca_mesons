---
title: Quark-flavour basis mixing matrix for pi0, eta, eta' linear in the isospin-breaking angles
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Kroll:2005sd, Feldmann:1998vh]
provenance: literature
---

Source: [@Kroll:2005sd] (arXiv hep-ph/0509031), Sec. 2 (Eqs. `matrix`, `decay`, `mix-rel`, `iso-rel`) and Sec. 5 (Eq. `angles`); TeX in `memory/sources/Kroll:2005sd/tex/isospin.tex`. The $\eta$-$\eta'$ block is the parametrization of [@Feldmann:1998vh].

# Basis and matrix

Basis states $\eta_u,\eta_d,\eta_s$ with $|\eta_a\rangle=\Psi_a|a\bar a\rangle+\cdots$; isovector and isoscalar combinations $\eta_\pm=(\eta_u\pm\eta_d)/\sqrt2$ [@Kroll:2005sd, Sec. 2]. The matrix $U$ goes from $\{\eta_-,\eta_+,\eta_s\}$ to the physical states $\{P_1=\pi^0,P_2=\eta,P_3=\eta'\}$ and is linearized in the small parameters $\beta,\psi=\mathcal O(\lambda)$, $\lambda\ll1$ [@Kroll:2005sd, Eq. `matrix`]:

$$
U(\phi,\beta,\psi)=\begin{pmatrix}
1&\beta+\psi\cos\phi&-\psi\sin\phi\\
-\psi-\beta\cos\phi&\cos\phi&-\sin\phi\\
-\beta\sin\phi&\sin\phi&\cos\phi
\end{pmatrix},\qquad UU^\dagger=1+\mathcal O(\lambda^2).
$$

Rows are $(\pi^0,\eta,\eta')$, columns are $(\eta_-,\eta_+,\eta_s)$. Here $\eta_+$ is the nonstrange isoscalar state called $\eta_q$ in [@Feldmann:1998vh] (see [eta-etaprime-flavour-basis-mixing.md](../Feldmann:1998vh/eta-etaprime-flavour-basis-mixing.md)).

# Isospin-breaking angles

The source defines the isoscalar admixtures to the pion by $|\pi^0\rangle=|\eta_-\rangle+\epsilon|\eta\rangle+\epsilon'|\eta'\rangle+\mathcal O(\lambda^2)$ and finds [@Kroll:2005sd, Eq. `angles`]

$$
\epsilon=\psi+\beta\cos\phi=\cos\phi\Big[\tfrac12\frac{m_{dd}^2-m_{uu}^2}{M_\eta^2-M_{\pi^0}^2}+z\Big],\qquad
\epsilon'=\beta\sin\phi=\sin\phi\Big[\tfrac12\frac{m_{dd}^2-m_{uu}^2}{M_{\eta'}^2-M_{\pi^0}^2}+z\Big].
$$

Here $z=(f_u-f_d)/(f_u+f_d)$ parametrizes a difference of the basic decay constants (Eq. `eq:yz`), and $m_{aa}^2=\langle0|2(m_a/f_a)\bar a i\gamma_5a|\eta_a\rangle$. The first column of $U$ reads $(1,-\epsilon,-\epsilon')$ with these definitions (arithmetic from the matrix above). The source's $\epsilon$ and $\epsilon'$ are defined through the expansion of $\pi^0$ in the physical-state coefficients of $\eta_-$; their sign relative to the $\epsilon$ of [@Gan:2020aco] has not been reconciled (the source writes the leading-order $\epsilon_0=\tfrac{\sqrt3}{4}\frac{m_d-m_u}{m_s-(m_u+m_d)/2}$ with the same sign as [@Gan:2020aco]).

The strength of the quark-mass term is estimated from $m_{dd}^2-m_{uu}^2=2[M_{K^0}^2-M_{K^+}^2-\Delta M^2_{K,\rm elm}]$ with $\Delta M^2_{K,\rm elm}$ an electromagnetic correction. The relation to the leading-order angle, valid with Dashen's theorem and Gell-Mann-Oakes-Renner relations, is $\hat\epsilon=\sqrt3\cos\phi\,\epsilon_0$, where $\hat\epsilon=\epsilon(z=0)$ [@Kroll:2005sd, Sec. 5]. In the limit $\phi=\arctan\sqrt2$ (ideal mixing, pure octet and singlet states) one has $\hat\epsilon'=0$.

# $\eta$-$\eta'$ block and relation to the octet-singlet basis

Mixing parameters from the divergences of the axial currents, with $m_{ss}^2=2M_{K^0}^2-M_{\pi^0}^2$ [@Kroll:2005sd, Eq. `mix-rel`]:

$$
\sin\phi=\sqrt{\frac{(M_{\eta'}^2-m_{ss}^2)(M_\eta^2-M_{\pi^0}^2)}{(M_{\eta'}^2-M_\eta^2)(m_{ss}^2-M_{\pi^0}^2)}}.
$$

The octet-singlet angles follow from $\phi$ and $f_s/f_+$ as $\theta_8=\phi-\arctan(\sqrt2f_s/f_+)$, $\theta_1=\phi-\arctan(\sqrt2f_+/f_s)$, and the state-mixing angle is $\theta=\phi-\arctan\sqrt2$ [@Kroll:2005sd, Sec. 4]. This is the same relation as in [@Feldmann:1998vh]. The angle $\theta$ is the rotation angle from the ideal octet-singlet basis, so a conversion of $U$ to an octet-singlet parametrization requires only the fixed rotation by $\arctan\sqrt2$ in the $(\eta_+,\eta_s)\to(\eta_8,\eta_0)$ block, plus the $\pi^0$ row and column; this conversion is not carried out here.
