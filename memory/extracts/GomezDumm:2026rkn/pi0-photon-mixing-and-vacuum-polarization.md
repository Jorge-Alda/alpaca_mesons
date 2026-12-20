---
title: Magnetized pi0-photon mixing, mass, and vacuum polarization in GomezDumm:2026rkn
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [GomezDumm:2026rkn, Messerli:2025rnv]
provenance: literature
---

# Inverse propagator matrix and $\pi^0$--$\gamma^{(2)}$ mixing tensor

Expanding the bosonized functional $S_{\mathrm{bos}}$ to quadratic order in neutral fluctuations $\delta\pi^0$ and $a_\mu$ gives [@GomezDumm:2026rkn, Sec. II.A, Eq. (21) (`sbos`)]:
$$
S_{\mathrm{bos}}^{\mathrm{neut}} = -\frac{1}{2}\int\frac{d^4q}{(2\pi)^4}\left[\delta\pi^0(-q)\mathcal{G}_{\pi^0\pi^0}(q)\delta\pi^0(q) + a_\mu(-q)\mathcal{G}_{\gamma\gamma}^{\mu\nu}(q)a_\nu(q) + \delta\pi^0(-q)\mathcal{G}_{\pi^0\gamma}^\mu(q)a_\mu(q) + a_\mu(-q)\mathcal{G}_{\gamma\pi^0}^\mu(q)\delta\pi^0(q)\right],
$$
with $\mathcal{G}_{\pi^0\pi^0}(q)=\frac{1}{2g}-\sum_f\Pi^f_{\pi^0\pi^0}(q)$, $\mathcal{G}_{\gamma\gamma}^{\mu\nu}(q)=q^2\eta^{\mu\nu}-q^\mu q^\nu-\sum_f\Pi_{\gamma\gamma}^{f,\mu\nu}(q)$, and $\mathcal{G}_{\pi^0\gamma}^\mu(q)=-\sum_f\Pi_{\pi^0\gamma}^{f,\mu}(q)$ [@GomezDumm:2026rkn, Eqs. (22)--(26)].

In the polarization basis $(\gamma_1, \gamma_2, \pi^0)$, $\gamma_1$ decouples and the inverse propagator matrix is [@GomezDumm:2026rkn, Sec. II.B, Eqs. (44)--(47) (`g2g2`)]:
$$
\mathcal{G} = \begin{pmatrix} \mathcal{G}_{\gamma_1\gamma_1} & 0 & 0 \\ 0 & \mathcal{G}_{\gamma_2\gamma_2} & \mathcal{G}_{\gamma_2\pi^0} \\ 0 & \mathcal{G}_{\pi^0\gamma_2} & \mathcal{G}_{\pi^0\pi^0} \end{pmatrix},
$$
with
$$
\begin{aligned}
\mathcal{G}_{\gamma_1\gamma_1} &= -\left(1-\sum_f C_{\gamma\gamma,0}^{f,\mathrm{reg}}\right)q^2 + \sum_f C_{\gamma\gamma,2}^f\,q_\perp^2,\\
\mathcal{G}_{\gamma_2\gamma_2} &= -\left(1-\sum_f C_{\gamma\gamma,0}^{f,\mathrm{reg}}\right)q^2 + \sum_f C_{\gamma\gamma,1}^f\,q_\parallel^2,\\
\mathcal{G}_{\gamma_2\pi^0} &= -\mathcal{G}_{\pi^0\gamma_2} = i\sum_f C_{\pi\gamma}^f(q_\parallel^2,q_\perp^2)\sqrt{q_\parallel^2}.
\end{aligned}
$$
Notice the overall sign convention: for free fields, $\mathcal{G}_{\gamma_2\gamma_2} = -q^2$ and $\mathcal{G}_{\pi^0\pi^0} = -Z_{\parallel,\pi^0}^{-1}(q_\parallel^2 + u_{\pi^0}^2 q_\perp^2 - m_{\pi^0}^2)$ (Eqs. (52)--(54)).

## All-orders NJL mixing function and weak-field TFF matching

With $\Pi_{\pi^0\gamma}^{f,\mu}(q) = -\Pi_{\gamma\pi^0}^{f,\mu}(q) = -i C_{\pi\gamma}^f(q_\parallel^2,q_\perp^2) v^\mu$ and $v^\mu = (q^3,0,0,q^0) = \sqrt{q_\parallel^2}\,\epsilon^\mu(2)$, the exact all-orders NJL quark-loop mixing function is [@GomezDumm:2026rkn, Sec. II.A, Eqs. (31)--(32) (`cpigam`)]:
$$
C_{\pi\gamma}^f(q_\parallel^2,q_\perp^2) = \frac{1}{8\pi^2} N_c s_f M \kappa_f Q_f B_f \int_0^\infty dz \int_{-1}^1 d\beta\, e^{-z\omega^f(q_\parallel^2,q_\perp^2)},
$$
where $\kappa_u = +1$, $\kappa_d = -1$, $s_f Q_f B_f = Q_f^2 B$, and
$$
\omega^f(q_\parallel^2,q_\perp^2) = M^2 - \frac{1-\beta^2}{4}q_\parallel^2 - \frac{\cosh(zB_f)-\cosh(\beta z B_f)}{2 z B_f \sinh(z B_f)}q_\perp^2.
$$
At $q_\perp^2 = 0$ (pion rest frame, $q_\parallel^2 = q^2 < 4M^2$), $\omega^f$ reduces to $\omega_0(q^2)=M^2-(1-\beta^2)q^2/4$ and the integrals evaluate analytically [@GomezDumm:2026rkn, App. A, Eqs. (A.6)--(A.7)]:
$$
C_{\pi\gamma}^f(m_\pi^2,0) = \frac{N_c s_f M \kappa_f Q_f B_f}{\pi^2 m_\pi^2\sqrt{4M^2/m_\pi^2 - 1}}\arctan\!\left(\frac{1}{\sqrt{4M^2/m_\pi^2 - 1}}\right).
$$
Notice that at $q_\perp^2 = 0$, the explicit $B$-dependence of $C_{\pi\gamma}^f(m_\pi^2,0)$ is purely linear in $B$ (all higher-order $B$-dependence enters implicitly through $M(B)$, $m_\pi(B)$, $Z_{\parallel,\pi^0}(B)$, and $\mathcal{G}_{\gamma_2\gamma_2}(B)$).

**Normalization check against canonical $F_{\pi^0\gamma^*\gamma}(p^2,0)$**: Summing $f=u,d$ gives $\sum_f \kappa_f s_f Q_f B_f = (\frac{4}{9}-\frac{1}{9})e^2 B = \frac{1}{3}e^2 B$. Multiplying by the NJL wave-function factor $Z_\parallel^{1/2}\simeq G_{\pi^0 qq} = M/f_\pi$ in the heavy-quark / chiral limit ($p^2\ll 4M^2$, where the $\arctan$ factor tends to $1/(4M^2)$) gives
$$
Z_\parallel^{1/2}\sum_{f=u,d} C_{\pi\gamma}^f(p^2,0) \xrightarrow{p^2\ll 4M^2} \frac{M}{f_\pi}\frac{N_c e^2 B}{12\pi^2 M} = e^2 B\,\frac{1}{4\pi^2 f_\pi} = e^2 B\,F_{\pi^0\gamma\gamma}(0,0),
$$
matching the canonical TFF normalization of `Messerli:2025rnv` Eq. (2.4) ($F_{\pi\gamma\gamma}(0,0)=1/(4\pi^2 f_\pi)$) with exact unit prefactor:
$$
\Pi_{\pi^0\gamma}^{(2),\mathrm{ren}}(p;B)\big|_{\mathcal{O}(B)} \equiv i Z_\parallel^{1/2}\mathcal{G}_{\pi^0\gamma_2}(p)\big|_{\mathcal{O}(B)} = e^2 F_{\pi^0\gamma^*\gamma}(p^2,0)\,B\sqrt{p_\parallel^2}
$$
(up to the overall phase convention of the $\pi^0$--$a^{(2)}$ rotation).

# Mixing angle $\Theta$, pion mass $m_{\pi^0}(B)$, and effective couplings

Diagonalizing the $(\gamma_2,\pi^0)$ block via [@GomezDumm:2026rkn, Sec. II.C, Eqs. (48)--(49) (`deftheta`, `angle`)]:
$$
\tilde\pi^0 = \cos\Theta\,\delta\pi^0 - i\sin\Theta\,a^{(2)}, \qquad
\tilde a^{(2)} = -i\sin\Theta\,\delta\pi^0 + \cos\Theta\,a^{(2)}, \qquad
\tan 2\Theta = -\frac{2i\,\mathcal{G}_{\pi^0\gamma_2}}{\mathcal{G}_{\gamma_2\gamma_2}-\mathcal{G}_{\pi^0\pi^0}},
$$
gives the rest-frame pion mass condition [@GomezDumm:2026rkn, Eqs. (50)--(51) (`eqpimass`)]:
$$
\left[\mathcal{G}_{\pi^0\pi^0}\,\mathcal{G}_{\gamma_2\gamma_2} - |\mathcal{G}_{\pi^0\gamma_2}|^2\right]_{(q_\parallel^2,q_\perp^2)=(m_{\pi^0}^2,0)} = 0.
$$
Expanding the diagonalized quadratic term around the pole defines the renormalized field $\tilde\pi_R^0 = Z_{\parallel,\pi^0}^{-1/2}\tilde\pi^0$ with $Z_{\parallel,\pi^0}^{-1} = -\partial\tilde{\mathcal{G}}_{\tilde\pi^0\tilde\pi^0}/\partial q_\parallel^2$, $Z_{\perp,\pi^0}^{-1} = -\partial\tilde{\mathcal{G}}_{\tilde\pi^0\tilde\pi^0}/\partial q_\perp^2$, and $u_{\pi^0}^2 = Z_{\parallel,\pi^0}/Z_{\perp,\pi^0}$ [@GomezDumm:2026rkn, Eqs. (52)--(54) (`u_pi`)]. The resulting $\tilde\pi_R^0$--fermion vertex for any fermion $\mathcal{F}$ (with $\kappa_u=+1, \kappa_d=-1, \kappa_{\mathcal{F}\neq u,d}=0$) is [@GomezDumm:2026rkn, Sec. II.D, Eqs. (55)--(56) (`pigvertex`, `gp0qq`)]:
$$
i G_{\pi^0 qq}\,\gamma_5\,\kappa_{\mathcal{F}} + i G_{\pi^0}^{\mathrm{em}}\frac{Q_{\mathcal{F}}}{e}\slashed{\epsilon}(2),
\qquad
G_{\pi^0 qq} = Z_\parallel^{1/2}\cos\Theta, \qquad
G_{\pi^0}^{\mathrm{em}} = G_{\pi^0 qq}\,e\tan\Theta.
$$
At weak field ($\Theta\ll 1$, $\mathcal{G}_{\pi^0\pi^0}\approx 0$ on the pion pole, $\mathcal{G}_{\gamma_2\gamma_2}\approx -m_\pi^2$), Eq. (49) reduces to $\tan\Theta \approx \sum_f C_{\pi\gamma}^f(m_\pi^2,0)/m_\pi$, hence $G_{\pi^0 qq}\tan\Theta \approx e^2 B F_{\pi^0\gamma^*\gamma}(m_\pi^2,0)/m_\pi$.

Numerical results up to $eB = 1\,\mathrm{GeV}^2$ [@GomezDumm:2026rkn, Secs. III--IV, Figs. 1--2]:
- **$m_{\pi^0}(B)$**: non-monotonic for constant $G$ (minimum around $eB\simeq 0.5\,\mathrm{GeV}^2$, returning near $m_{\pi^0}(0)$ at $eB\simeq 1\,\mathrm{GeV}^2$); steadily decreasing for $G(B)$ to $\approx 0.8\,m_{\pi^0}(0)$ at $eB\simeq 1\,\mathrm{GeV}^2$. In both cases, $\pi^0$--$\gamma$ mixing raises $m_{\pi^0}(B)$ by only $10\text{--}14\%$ at $eB=1\,\mathrm{GeV}^2$ relative to the unmixed magnetized NJL mass.
- **$G_{\pi^0 qq}$ and $G_{\pi^0}^{\mathrm{em}}$**: mixing shifts $G_{\pi^0 qq}$ by at most $\sim 6\%$ (for $G(B)$); $G_{\pi^0}^{\mathrm{em}}$ grows smoothly from $0$ to $\approx 0.14$ (constant $G$) or $\approx 0.16$ ($G(B)$) at $eB=1\,\mathrm{GeV}^2$.

# Magnetized vacuum polarization $\mathcal{G}_{\gamma_2\gamma_2}$ and lepton-loop continuation

In the pion rest frame ($q_\perp^2 = 0$, $q_\parallel^2 = m_\pi^2 < 4M^2$), the quark contribution to $\mathcal{G}_{\gamma_2\gamma_2}$ simplifies to [@GomezDumm:2026rkn, App. A, Eqs. (A.13)--(A.15) (`gg2g2_quarks`)]:
$$
\mathcal{G}_{\gamma_2\gamma_2} = -m_\pi^2 + \frac{N_c m_\pi^2}{16\pi^2}\sum_f Q_f^2\left\{-\frac{4}{3}\ln\!\left(\frac{M^2}{2B_f}\right) + \int_{-1}^1 d\beta\,(1-\beta^2)\left[\psi(r_{\pi f}) + \frac{1}{2 r_{\pi f}}\right]\right\},
$$
where $r_{\pi f} = \frac{M^2 - (1-\beta^2)m_\pi^2/4}{2B_f}$ (Eq. (A.5)) and $\psi$ is the digamma function. Electron and muon loops are added to $\mathcal{G}_{\gamma_2\gamma_2}$ via $N_c\to 1$, $Q_f^2\to e^2$, $M\to m_l$ [@GomezDumm:2026rkn, Sec. II.B, App. A].

For the electron loop above threshold ($q^2 > 4m_e^2$), analytic continuation of $F(q^2)=\int_{-1}^1 d\beta\,(1-\beta^2)[\psi(r(q^2)) + \frac{1}{2r(q^2)}]$ with $r(q^2) = [4m_e^2 - (1-\beta^2)q^2]/(8B_e)$ gives [@GomezDumm:2026rkn, App. A, Eqs. (A.16)--(A.18)]:
$$
\begin{aligned}
F(q^2) &= \int_{-1}^1 d\beta\,(1-\beta^2)\,\psi\big(r(q^2)+N+1\big) + \frac{8B_e}{q^2}\sum_{n=0}^N \frac{2-\delta_{n0}}{\rho_n}\big[\rho_n + (1-\rho_n^2)\arctanh\rho_n\big]\\
&\quad - i\frac{4\pi B_e}{q^2}\sum_{n=0}^N \frac{2-\delta_{n0}}{\rho_n}(1-\rho_n^2),
\end{aligned}
$$
where
$$
\rho_n = \sqrt{1 - \frac{4(m_e^2 + 2n B_e)}{q^2}}, \qquad N = \mathrm{Floor}\!\left(\frac{q^2 - 4m_e^2}{8B_e}\right).
$$
**Numerical approximation caveat**: although `GomezDumm:2026rkn` derives $\operatorname{Im} F(q^2)$ explicitly in Eq. (A.17), Sec. II.B explicitly states that this absorptive piece is neglected in the numerical calculations of $m_{\pi^0}(B)$ and $\Theta(B)$ (citing $m_e^2/m_\pi^2$ suppression).
