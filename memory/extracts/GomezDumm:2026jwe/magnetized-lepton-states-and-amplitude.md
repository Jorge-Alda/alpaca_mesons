---
title: Magnetized lepton Landau states and pi0 to e+e- amplitude in GomezDumm:2026jwe
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [GomezDumm:2026jwe, GomezDumm:2026rkn]
provenance: literature
---

# Conventions and effective $\tilde\pi^0$--lepton interaction

The auditable source is `memory/sources/GomezDumm:2026jwe/pi0eeDGD_arXiv.tex`. It adopts the same metric $(+,-,-,-)$, magnetic field $\vec B = B\hat z$, and photon polarization basis $\epsilon^\mu(1), \epsilon^\mu(2)$ as `GomezDumm:2026rkn` [@GomezDumm:2026jwe, Sec. II.A, Eq. (1) (`polstates`)]:
$$
\epsilon^\mu(1) = \frac{(0,\,p^2,\,-p^1,\,0)}{\sqrt{-(p_\perp\cdot p_\perp)}},
\qquad
\epsilon^\mu(2) = \frac{(p^3,\,0,\,0,\,p^0)}{\sqrt{p_\parallel\cdot p_\parallel}},
$$
with $B_e = |eB|$ and $s = \mathrm{sign}(B)$. Note: the prose after Eq. (3) refers to $e$ as the electron charge, while Eqs. (4)--(6) assign charge sign $-s$ to the electron spinor $U^{-s}$ and $+s$ to the positron spinor $V^s$ with $B_e=|eB|$, so $e>0$ is the elementary charge magnitude as in `GomezDumm:2026rkn`.

Using the renormalized $\pi^0$--$\gamma^{(2)}$ mass eigenstate from `GomezDumm:2026rkn` [@GomezDumm:2026jwe, Eqs. (2)--(3) (`deftheta`)]:
$$
\tilde\pi^0 = Z_\pi^{-1/2}\big(\cos\Theta\,\pi^0 - i\sin\Theta\,a^{(2)}\big),
\qquad
\mathcal{L}_{\mathrm{int}} = -i e G_{\pi qq}\tan\Theta\,\bar l\gamma^\mu l\,\epsilon_\mu(2)\,\tilde\pi^0,
$$
where $G_{\pi qq}\equiv Z_\pi^{1/2}\cos\Theta$ and $l=e,\mu,\tau$. Since $\tan\Theta=\mathcal{O}(e)$, the effective coupling $e G_{\pi qq}\tan\Theta$ is $\mathcal{O}(\alpha)$, bypassing the vacuum $\mathcal{O}(\alpha^2)$ two-photon loop.

# Magnetized lepton states in Landau gauge L2

Outgoing electron ($e^-$: $\breve q=(n,q^2,q^3)$, spin index $\alpha=1,2$) and positron ($e^+$: $\breve k=(m,k^2,k^3)$, spin index $\beta=1,2$) states are written in Landau gauge L2 [@GomezDumm:2026jwe, Sec. II.B, Eqs. (5)--(8)]:
$$
U^{-s}(x,\breve q,\alpha) = \sum_{\lambda=\pm} E_{\breve q,\lambda}^{-s}(x)\Delta^\lambda u^{-s}(\breve q,\alpha),
\qquad
V^s(x,\breve k,\beta) = \sum_{\lambda=\pm} E_{\breve k,-\lambda}^s(x)^*\Delta^\lambda v^s(\breve k,\beta),
$$
where $\Delta^\pm = (1\pm i\gamma^1\gamma^2)/2$,
$$
E_{\breve q,\lambda}^{-s}(x) = \frac{(4\pi B_e)^{1/4}}{\sqrt{n_{-s\lambda}!}}\,e^{-i(q^0 x^0 - q^2 x^2 - q^3 x^3)}\,D_{n_{-s\lambda}}\!\left(\sqrt{2B_e}\,x^1 + s\sqrt{2/B_e}\,q^2\right),
$$
with $n_{-s\pm} = n - (1\pm s)/2$, parabolic cylinder functions $D_\ell(x) = 2^{-\ell/2}e^{-x^2/4}H_\ell(x/\sqrt{2})$ ($H_{-1}(x)=0$), and Landau-level dispersion
$$
q^0 = \sqrt{m_l^2 + 2n B_e + (q^3)^2}, \qquad k^0 = \sqrt{m_l^2 + 2m B_e + (k^3)^2}.
$$
In the lowest Landau level ($n=0$ or $m=0$), only $\lambda = -s$ is nonvanishing.

# Decay amplitude and Laguerre overlap factors

Starting from [@GomezDumm:2026jwe, Eq. (4)]:
$$
\mathcal{M}(\pi^0(p)\to e^+(\breve k,\beta)e^-(\breve q,\alpha)) = e G_{\pi qq}\tan\Theta\int d^4x\,e^{-ip\cdot x}\,\bar U^{-s}(x,\breve q,\alpha)\slashed{\epsilon}(2)V^s(x,\breve k,\beta),
$$
integrating over $x^0, x^2, x^3$ and using $\Delta^\lambda\gamma^{0,3}=\gamma^{0,3}\Delta^\lambda$, $\Delta^\lambda\Delta^{-\lambda}=0$ yields [@GomezDumm:2026jwe, Eqs. (9)--(12) (`M`, `Fs`)]:
$$
\begin{aligned}
\mathcal{M}(\pi^0(p)\to e^+(\breve k,\beta)e^-(\breve q,\alpha)) &= (2\pi)^3\,\delta(E_\pi-q^0-k^0)\prod_{i=2,3}\delta(p^i-q^i-k^i)\,e^{i s p^1(q^2-k^2)/(2B_e)}\,\widetilde{\mathcal{M}}_{i(p)\to f},\\
\widetilde{\mathcal{M}}_{i(p)\to f} &= \bar u^{-s}(\breve q,\alpha)\big(J_V\gamma^\mu\tilde p_{\parallel,\mu} - J_A\gamma^\mu\gamma_5 p_{\parallel,\mu}\big)v^s(\breve k,\beta),
\end{aligned}
$$
where $\tilde p_\parallel^\mu = (p^3,0,0,p^0)$, $J_V = \frac{e G_{\pi qq}\tan\Theta}{2\sqrt{p_\parallel^2}}(\tilde F_+^s + \tilde F_-^s)$, $J_A = \frac{e G_{\pi qq}\tan\Theta}{2\sqrt{p_\parallel^2}}(\tilde F_+^s - \tilde F_-^s)$ [@GomezDumm:2026jwe, Eqs. (14)--(16) (`mtilde`)], and the transverse overlap integral $F_\lambda^s(n,m,\vec p_\perp,q^2,k^2) = e^{i s p^1(q^2-k^2)/(2B_e)}\tilde F_\lambda^s(n,m,\vec p_\perp)$ evaluates analytically in terms of associated Laguerre polynomials [@GomezDumm:2026jwe, Eq. (12) (`Fs`)]:
$$
\tilde F_\lambda^s(n,m,\vec p_\perp) = \frac{2\pi}{\sqrt{n_{-s\lambda}!}\sqrt{m_{-s\lambda}!}}\,e^{-|\vec p_\perp|^2/(4B_e)}
\begin{cases}
n_{-s\lambda}!\left(\dfrac{i p^1 + s p^2}{\sqrt{2B_e}}\right)^{m-n} L_{n_{-s\lambda}}^{m-n}\!\left(\dfrac{|\vec p_\perp|^2}{2B_e}\right), & m \ge n,\\[10pt]
m_{-s\lambda}!\left(\dfrac{-i p^1 + s p^2}{\sqrt{2B_e}}\right)^{n-m} L_{m_{-s\lambda}}^{n-m}\!\left(\dfrac{|\vec p_\perp|^2}{2B_e}\right), & n \ge m.
\end{cases}
$$
For $\vec p_\perp = 0$, only diagonal Landau levels $n=m$ survive (with $\tilde F_\lambda^s(n,n,\vec 0) = 2\pi$ whenever $n_{-s\lambda}\ge 0$, and $0$ if $n=0$ and $\lambda=+s$).
