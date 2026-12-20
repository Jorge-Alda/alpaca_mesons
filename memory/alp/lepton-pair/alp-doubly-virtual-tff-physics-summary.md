---
title: Physics formulas and derivation of the doubly virtual ALP transition form factor
status: derived
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Ecker:1988te, Ecker:1989yg, Ruiz-Femenia:2003jdx, Kampf:2011ty, Roig:2013baa, Bali:2021qem, Messerli:2025rnv, Hoferichter:2018kwz]
provenance: analytical-derivation
---

# Conventions, ALP couplings, and overall decomposition

We consider the transition amplitude of an on-shell axion-like particle $a(p)$ ($p^2 = m_a^2$) into two virtual photons $\gamma^*(q_1, \varepsilon_1)\gamma^*(q_2, \varepsilon_2)$ with all-incoming momenta $p + q_1 + q_2 = 0$ and virtualities $s_1 = q_1^2$, $s_2 = q_2^2$. We use natural units ($\hbar = c = 1$), metric $g_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$, Levi-Civita convention $\epsilon^{0123} = +1$ ($\epsilon_{0123} = -1$) (`Bauer:2020jbp`; `Messerli:2025rnv`), and the unnormalized scalar transition form factor $F_{a\gamma^*\gamma^*}(s_1, s_2)$ of `Messerli:2025rnv` Eq. (2.4):
$$
i\mathcal{M}\!\left(a(p) \to \gamma^*(q_1,\varepsilon_1)\gamma^*(q_2,\varepsilon_2)\right)
= i e^2 \epsilon_{\mu\nu\rho\sigma}\varepsilon_1^\mu \varepsilon_2^\nu q_1^\rho q_2^\sigma\, F_{a\gamma^*\gamma^*}(s_1, s_2).
$$
Keeping the form factor unnormalized avoids spurious singularities at ALP masses where the on-shell real-photon amplitude $F_{a\gamma^*\gamma^*}(0,0)$ passes through zero. The construction applies in the chiral and resonance-chiral domain $2 m_e < m_a \le 1.0\,\mathrm{GeV}$ (outside narrow degeneracy neighborhoods around the neutral pseudoscalar poles $m_{\pi^0}, m_\eta, m_{\eta'}$), while controlling all photon virtualities $(s_1, s_2)$ that appear inside the two-photon loop for $a\to\ell^+\ell^-$.

## No-mixing $U(3)$ ALP sources (`Alda:2026nrd`)

Following `Alda:2026nrd` Sec. III E and Appendix A [@Alda:2026nrd], the leading-order $U(3)$ chiral Lagrangian with dynamical $\eta'$ is brought into the basis without quadratic ALP--meson kinetic or mass mixing via the chiral field redefinition that yields diagonal quark couplings
$$
\widehat c_q^A = -\mathbb{M}_a^{-1}(C), \qquad
\widehat c_q^P = -c_q^{AP} - \mathbb{M}_a^{-1}(C) = -c_q^{AP} + \widehat c_q^A, \qquad
\widehat c_q^V = c_q^{VS}, \qquad
\widehat c_q^S = 0,
$$
where $N_f = 3$, $\chi_0 = 2 B_0 m_q = 2\operatorname{diag}(B_0 m_u, B_0 m_d, B_0 m_s)$, $m_0^2$ is the $U(1)_A$ anomaly mass squared, and the mixing source matrix $C$ and linear operator $\mathbb{M}_a$ are
$$
C = -B_0\{m_q, c_q^{AP}\} - \frac{m_0^2}{N_f} c_G \mathbf{1}
  = -\frac{1}{2}\{\chi_0, c_q^{AP}\} - \frac{m_0^2}{3} c_G \mathbf{1},
$$
$$
\mathbb{M}_a(X) = \frac{1}{2}\{\chi_0, X\} + \frac{m_0^2}{3}\operatorname{tr}(X)\mathbf{1} - m_a^2 X.
$$
In this basis the leading-order chiral building blocks at linear order in $a$ and zeroth order in the light pseudoscalar nonet $\Phi$ are (`Alda:2026nrd` Eqs. (A.7), (A.13)):
$$
u_\mu = \frac{2}{f_a}\widehat c_q^A\,\partial_\mu a + \mathcal{O}(\Phi), \qquad
i\chi_- = -\frac{2 a}{f_a}\{\widehat c_q^P, \chi_0\} + \mathcal{O}(\Phi), \qquad
f_+^{\mu\nu} = -2 e Q F_\gamma^{\mu\nu},
$$
with $Q = \operatorname{diag}(2/3, -1/3, -1/3)$ and $f_\pi \approx 93\,\mathrm{MeV}$. The chiral rotation shifts the local photon-operator coefficient in $\mathcal{L} \supset \frac{\alpha_{\mathrm{em}}}{4\pi f_a}\widehat c_\gamma\, a F_{\mu\nu}\widetilde F^{\mu\nu}$ (`Bauer:2020jbp`) to
$$
\widehat c_\gamma(m_a) = c_\gamma(\mu_{\mathrm{had}}) - 2 N_C \operatorname{tr}\!\left(Q^2 \widehat c_q^A\right),
$$
where $c_\gamma(\mu_{\mathrm{had}})$ is the redefinition-invariant local photon coupling at the hadronic matching scale (which absorbs the anomaly contribution of the short-distance UV theory, while $-2 N_C \operatorname{tr}(Q^2 \widehat c_q^A)$ is the rotated Wess--Zumino--Witten meson-pole contribution).

By construction of $\mathbb{M}_a(-\widehat c_q^A) = C$, the no-mixing quark couplings satisfy the exact leading-order $U(3)$ chiral equation of motion
$$
-\frac{2}{f_a}\{\widehat c_q^P, \chi_0\}
+ \frac{4 m_a^2}{f_a}\widehat c_q^A
+ \frac{4 m_0^2}{3 f_a}\!\left(c_G - \operatorname{tr}\widehat c_q^A\right)\mathbf{1} = 0.
$$
For a **purely gluophilic ALP** defined at the hadronic matching scale ($c_q^{AP} = 0$, $c_\gamma(\mu_{\mathrm{had}}) = 0$, $c_G \neq 0$), this simplifies directly to
$$
C = -\frac{m_0^2}{3} c_G \mathbf{1}, \qquad
\widehat c_q^A = \widehat c_q^P
= \frac{m_0^2}{3} c_G \left(\chi_0 + \frac{m_0^2}{3}\mathbf{1}\mathbf{1}^T - m_a^2\mathbf{1}\right)^{-1}\mathbf{1}.
$$
Even when only $c_G$ is nonzero, physical quark-mass splitting $m_u \neq m_d \neq m_s$ populates all three neutral diagonal channels ($\pi^0$, $\eta$, and $\eta'$).

## Four-component decomposition of $F_{a\gamma^*\gamma^*}(s_1, s_2)$

Guided by the dispersive plus short-distance structure of `Messerli:2025rnv`, the doubly virtual transition form factor is decomposed into four physical pieces:
$$
\boxed{
F_{a\gamma^*\gamma^*}(s_1, s_2)
= F_{a\gamma^*\gamma^*}^{\mathrm{contact}}
+ F_{a\gamma^*\gamma^*}^{\mathrm{single\text{-}V}}(s_1, s_2)
+ F_{a\gamma^*\gamma^*}^{\mathrm{double\text{-}V}}(s_1, s_2)
+ F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_1, s_2).
}
$$
Each component is manifestly Bose symmetric under $s_1 \leftrightarrow s_2$ and linear in the hadronic-scale ALP couplings $(c_G, c_q^{AP}, c_\gamma(\mu_{\mathrm{had}}))$. Below we give the explicit formula and physical derivation of every piece.

---

# 1. Direct short-distance photon contact component $F_{a\gamma^*\gamma^*}^{\mathrm{contact}}$

## Formula

$$
\boxed{
F_{a\gamma^*\gamma^*}^{\mathrm{contact}} = \frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a}.
}
$$
For a purely gluophilic ALP at the hadronic matching scale ($c_\gamma(\mu_{\mathrm{had}}) = 0$), this constant term vanishes identically: $F_{a\gamma^*\gamma^*}^{\mathrm{contact}} = 0$.

## Derivation

In the no-mixing basis, the local anomalous interaction supplies a constant tree-level contribution $+\frac{\widehat c_\gamma(m_a)}{4\pi^2 f_a} = \frac{c_\gamma(\mu_{\mathrm{had}})}{4\pi^2 f_a} - \frac{N_C}{2\pi^2 f_a}\operatorname{tr}(Q^2 \widehat c_q^A)$. Meanwhile, the odd-intrinsic-parity single-vector ($VJP$) and two-vector ($VVP$) resonance-exchange amplitudes contain terms proportional to $s_1 W_i(s_1)$, $s_2 W_i(s_2)$, and $(s_1 + s_2) W_i(s_1) W_j(s_2)$, where the tree-level neutral vector-meson photon response is (`Ecker:1988te`; `Ecker:1989yg`)
$$
W_i(s) = \frac{R_i}{M_i^2 - s}, \qquad i \in \{\rho, \omega, \phi\}.
$$
Using the exact algebraic identity $s W_i(s) = -R_i + M_i^2 W_i(s)$ to separate the constant asymptotic part ($s_1, s_2 \to -\infty$) from the pole pieces, and imposing the odd-parity operator-product-expansion constraints of `Kampf:2011ty` Eq. (35) (converted to $\epsilon^{0123} = +1$ via $\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$), the constant part generated by vector-meson exchange is $+\frac{N_C}{2\pi^2 f_a F_V}\sum_{i=\rho,\omega,\phi} R_i \operatorname{tr}(T_i Q \widehat c_q^A)$.

In the orthonormal neutral vector flavor basis ($\operatorname{tr}(T_i T_j) = \delta_{ij}$),
$$
T_\rho = \frac{1}{\sqrt{2}}\operatorname{diag}(1, -1, 0), \qquad
T_\omega = \cos\theta_V\, T_{\omega_I} - \sin\theta_V\, T_{\phi_I}, \qquad
T_\phi = \sin\theta_V\, T_{\omega_I} + \cos\theta_V\, T_{\phi_I},
$$
with $T_{\omega_I} = \frac{1}{\sqrt{2}}\operatorname{diag}(1, 1, 0)$ and $T_{\phi_I} = \operatorname{diag}(0, 0, 1)$, diagonal completeness $\sum_{i=\rho,\omega,\phi} \operatorname{tr}(T_i Q)\operatorname{tr}(T_i Q \widehat c_q^A) = \operatorname{tr}(Q^2 \widehat c_q^A)$ holds for arbitrary vector mixing angle $\theta_V$. With the universal $U(3)$ vector--photon residue $R_i = F_V \operatorname{tr}(T_i Q)$ (`Ecker:1988te`), the constant vector-exchange piece becomes $+\frac{N_C}{2\pi^2 f_a}\operatorname{tr}(Q^2 \widehat c_q^A)$ and **cancels the rotated hadronic WZW constant $-\frac{N_C}{2\pi^2 f_a}\operatorname{tr}(Q^2 \widehat c_q^A)$ identically** for all $m_a$, all split vector masses $M_{\rho,\omega,\phi}$, all excited-pseudoscalar masses, and all diagonal quark couplings.

Physically, this cancellation is mandatory: when $c_\gamma(\mu_{\mathrm{had}}) = 0$, the transition form factor is purely hadronic and must vanish at large spacelike virtualities $s_1, s_2 \to -\infty$ so that the QED two-photon loop for $a\to\ell^+\ell^-$ is ultraviolet finite without an $\mathcal{O}(\alpha_{\mathrm{em}}^2)$ counterterm. Any uncompensated $SU(3)$-breaking shift $\Delta R_i = R_i - F_V\operatorname{tr}(T_i Q)$ would leave a spurious ultraviolet constant $\frac{N_C}{2\pi^2 f_a F_V}\sum_i \Delta R_i \operatorname{tr}(T_i Q \widehat c_q^A)$, which is why universal $R_i = F_V\operatorname{tr}(T_i Q)$ is retained together with physical vector masses $M_\rho, M_\omega, M_\phi$ in the propagators.

---

# 2. Low-energy resonance exchange: two-vector component $F_{a\gamma^*\gamma^*}^{\mathrm{double\text{-}V}}(s_1, s_2)$

## Formula

In the canonical convention $\epsilon^{0123} = +1$ with degenerate excited-pseudoscalar nonet mass $M_P = 1.3\,\mathrm{GeV}$ and universal vector--photon residues $R_i = F_V \operatorname{tr}(T_i Q)$, the double-vector exchange component is
$$
\boxed{
F_{a\gamma^*\gamma^*}^{\mathrm{double\text{-}V}}(s_1, s_2)
= \sum_{i,j \in \{\rho,\omega,\phi\}} B_{ij}^{\mathrm{double}}\, W_i^{\mathrm{disp}}(s_1)\, W_j^{\mathrm{disp}}(s_2),
}
$$
where the symmetric flavor-channel coefficient for each pair $(i, j)$ is
$$
\begin{aligned}
B_{ij}^{\mathrm{double}}
&= \frac{1}{f_a}\operatorname{tr}\!\big(T_i T_j \widehat c_q^A\big)\left[
  -\left(\frac{N_C M_V^2}{4\pi^2 F_V^2} + \frac{2 f_\pi^2 \delta_{\mathrm{BL}}}{F_V^2}\right)(M_i^2 + M_j^2)
  + \frac{2 f_\pi^2 m_a^2}{F_V^2}
\right] \\
&\quad - \frac{2 f_\pi^2 M_V^2 (1 + \delta_A)}{f_a F_V^2 (M_P^2 - m_a^2)}\operatorname{tr}\!\big(T_i T_j \{\widehat c_q^P, \chi_0\}\big) \\
&\quad - \frac{1}{f_a}\,\delta_{ij}\operatorname{tr}\!\big(\{\widehat c_q^P, \chi_0\}\big)\left[
  32\,\kappa_1^{VV}
  + \frac{d_{m0}}{d_m}\frac{2 f_\pi^2 M_V^2 (1 + \delta_A)}{3 F_V^2 (M_P^2 - m_a^2)}
\right].
\end{aligned}
$$
Here $M_V = M_\rho$ is the chiral-limit vector mass scale entering the `Kampf:2011ty` short-distance relations, $\delta_{\mathrm{BL}}$ and $\delta_A$ parameterize the excited-pseudoscalar couplings of `Kampf:2011ty` Eqs. (54) and (74) (converted to canonical $\epsilon^{0123}=+1$),
$$
\kappa_3^{PV} = +\frac{f_\pi^2}{32\sqrt{2}\, d_m F_V}(1 + \delta_{\mathrm{BL}}), \qquad
\kappa^{VVP} = +\frac{f_\pi^2 M_V^2}{16\, d_m F_V^2}(1 + \delta_A),
$$
and $\kappa_1^{VV}, d_{m0}$ are OZI-suppressed ($1/N_C$) double-trace couplings set to zero in the large-$N_C$ baseline (with their systematic uncertainty bounded by the physical $\eta, \eta' \to \gamma\gamma$ widths). At exact Brodsky--Lepage scaling ($\delta_{\mathrm{BL}} = 0$), $\delta_A = 0$, and leading $1/N_C$ ($\kappa_1^{VV} = d_{m0} = 0$), the coefficient simplifies to
$$
B_{ij}^{\mathrm{double}}\Big|_{\delta_{\mathrm{BL}}=\delta_A=0,\,\mathrm{OZI}=0}
= \frac{1}{f_a}\operatorname{tr}\!\big(T_i T_j \widehat c_q^A\big)\!\left[
  -\frac{N_C M_V^2}{4\pi^2 F_V^2}(M_i^2 + M_j^2) + \frac{2 f_\pi^2 m_a^2}{F_V^2}
\right]
- \frac{2 f_\pi^2 M_V^2}{f_a F_V^2 (M_P^2 - m_a^2)}\operatorname{tr}\!\big(T_i T_j \{\widehat c_q^P, \chi_0\}\big).
$$
Notice that the sum over $(i, j)$ automatically includes both diagonal channels ($\rho\rho$, $\omega\omega$, $\phi\phi$) and the mixed isovector--isoscalar channels ($\rho\omega$, $\rho\phi$, and $\omega\phi$ for $\theta_V \neq 0$). Because $\operatorname{tr}(T_i T_j) = \delta_{ij} = 0$ for $i \neq j$, the OZI double-trace terms vanish identically in all mixed channels.

## Derivation

1. **Odd-parity resonance chiral theory (`Kampf:2011ty`; `Ruiz-Femenia:2003jdx`; `Roig:2013baa`):**
   We start from the complete $\mathcal{O}(p^6)$ odd-intrinsic-parity resonance chiral Lagrangian of `Kampf:2011ty` containing one or two antisymmetric-tensor vector fields $V_{\mu\nu}$ (`Ecker:1988te`; `Ecker:1989yg`) and the first excited $0^{-+}$ pseudoscalar nonet $P(1300)$:
   - single-vector operators $\mathcal{O}_{12}^V, \mathcal{O}_{13}^V, \mathcal{O}_{14}^V, \mathcal{O}_{16}^V, \mathcal{O}_{17}^V$ (coupling $a$ to $V\gamma^*$),
   - two-vector operators $\mathcal{O}_1^{VV}, \mathcal{O}_2^{VV}, \mathcal{O}_3^{VV}$ (coupling $a$ to $VV$, while $\mathcal{O}_4^{VV}$ vanishes identically for on-shell or virtual photons),
   - excited-pseudoscalar mixing $\mathcal{L}_{P\chi_-} = i d_m \langle P \chi_- \rangle + i \frac{d_{m0}}{3}\langle P\rangle\langle\chi_-\rangle$ (`Kampf:2011ty` Eq. (14)) together with the odd-parity couplings $\mathcal{O}_3^{PV}$ ($P \to V\gamma^*$) and $\mathcal{O}^{VVP}$ ($P \to VV$).

   Converting `Kampf:2011ty`'s convention $\epsilon_{0123} = +1$ to the canonical convention $\epsilon^{0123} = +1$ flips the sign of every odd-parity coupling ($\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$) while leaving all even-parity parameters ($f_\pi, F_V, d_m, d_{m0}, M_V, M_P$) unchanged.

2. **Consistent $U(3)$ chiral equation of motion:**
   In `Kampf:2011ty`, the derivative operator $\nabla^\mu u_\mu$ present in `Ruiz-Femenia:2003jdx`'s original basis ($\mathcal{O}_{VJP}^1$ and $\mathcal{O}_{VVP}^1$) was eliminated in favor of $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ using the **$SU(3)$ octet equation of motion** $\nabla^\mu u_\mu = \frac{i}{2}\big(\chi_- - \frac{1}{3}\langle\chi_-\rangle\big)$. In $U(3)$ chiral perturbation theory with a dynamical $\eta'$ (`Alda:2026nrd`), however, the exact leading-order equation of motion includes the $U(1)_A$ anomaly term proportional to $m_0^2$:
   $$
   \nabla^\mu u_\mu = \frac{i}{2}\chi_- - \frac{2 i m_0^2}{3 f_a}\!\left(c_G - \operatorname{tr}\widehat c_q^A\right) a\,\mathbf{1}
   = -\frac{2 m_a^2}{f_a}\widehat c_q^A\, a.
   $$
   Inserting bare $\chi_-$ into the EOM-reduced single-trace vector operators $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ omits the anomaly term and introduces a large spurious $\mathcal{O}(N_C m_0^2 / M_V^2)$ distortion that flips the sign of the $\eta' \to \gamma\gamma$ pole residue. Restoring the exact $U(3)$ EOM substitution $\chi_- \to -2i\nabla^\mu u_\mu = +\frac{4 i m_a^2}{f_a}\widehat c_q^A a$ inside $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ (equivalently working in `Ruiz-Femenia:2003jdx`'s pre-EOM derivative basis), while keeping the genuine quark-mass spurion $i\chi_- = -\frac{2 a}{f_a}\{\widehat c_q^P, \chi_0\}$ in the excited-pseudoscalar mass-mixing operator $i d_m\langle P\chi_-\rangle$ and in the OZI double-trace operators $\mathcal{O}_{13}^V, \mathcal{O}_1^{VV}$, removes this spurious term completely and yields positive, physically sized $\pi^0, \eta, \eta' \to \gamma\gamma$ pole residues.

3. **Short-distance constraints (`Kampf:2011ty` Eq. (35)):**
   Matching the three-point $\langle VVP \rangle$ Green function and the chiral-limit pion transition form factor to the QCD operator product expansion yields (in canonical $\epsilon^{0123}=+1$):
   $$
   \kappa_{14}^V = -\frac{N_C}{256\sqrt{2}\pi^2 F_V}, \qquad
   2\kappa_{12}^V + \kappa_{16}^V = +\frac{N_C}{32\sqrt{2}\pi^2 F_V}, \qquad
   \kappa_{17}^V = +\frac{N_C}{64\sqrt{2}\pi^2 F_V},
   $$
   $$
   \kappa_2^{VV} = \frac{N_C M_V^2}{512\pi^2 F_V^2} - \frac{f_\pi^2}{32 F_V^2} + \frac{d_m \kappa_3^{PV}}{\sqrt{2} F_V}, \qquad
   \kappa_3^{VV} = \frac{N_C M_V^2}{64\pi^2 F_V^2} - \frac{f_\pi^2}{8 F_V^2} + \frac{4\sqrt{2}\, d_m \kappa_3^{PV}}{F_V}.
   $$
   As emphasized in `Roig:2013baa`, retaining the $\kappa_3^{PV}$ shift in $\kappa_2^{VV}$ and $\kappa_3^{VV}$ requires retaining the explicit tree-level excited-pseudoscalar exchange $a \to P \to V\gamma^*, VV$ consistently. Integrating out $P$ at tree level produces the $1/(M_P^2 - m_a^2)$ terms in $B_{ij}^{\mathrm{double}}$ (and in the single-vector coefficient below). Substituting $s W_i(s) = -R_i + M_i^2 W_i(s)$ into $(s_1 + s_2) W_i(s_1) W_j(s_2)$ shifts the $M_i^2 + M_j^2$ piece into $B_{ij}^{\mathrm{double}}$ and feeds the remaining $-R_j W_i(s_1) - R_i W_j(s_2)$ piece into the single-vector component.

4. **Dispersive finite-width dressing of the vector propagators (`Messerli:2025rnv` Eqs. (3.10)–(3.15)):**
   Inside the two-photon loop for $a \to \ell^+\ell^-$, photon virtualities probe the timelike $\rho$, $\omega$, and $\phi$ resonance regions, and the broad $\rho$ opens the $\pi^+\pi^-\gamma$ absorptive cut above $m_a = 2 M_\pi$. Following `Messerli:2025rnv` Eqs. (3.10)–(3.15), each narrow vector propagator is replaced by its dispersively improved Breit--Wigner form normalized at $s = 0$:
   $$
   W_i(s) = \frac{R_i}{M_i^2 - s}
   \;\longrightarrow\;
   W_i^{\mathrm{disp}}(s) = \frac{R_i}{M_i^2}\frac{P_i^{\mathrm{disp}}(s)}{P_i^{\mathrm{disp}}(0)},
   \qquad
   P_i^{\mathrm{disp}}(s) = \frac{1}{\pi}\int_{s_{\mathrm{thr}, i}}^\infty \frac{\operatorname{Im} P_i^{\mathrm{disp}}(x)}{x - s - i\epsilon}\,\mathrm{d}x,
   $$
   where $\operatorname{Im} P_i^{\mathrm{disp}}(x)$ is proportional to $\frac{\sqrt{x}\,\Gamma_i(x)}{(M_i^2 - x)^2 + x\,\Gamma_i(x)^2}$ (normalized so that $\frac{1}{\pi}\int_{s_{\mathrm{thr},i}}^\infty \operatorname{Im} P_i^{\mathrm{disp}}(x)\,\mathrm{d}x = 1$, though any overall constant cancels in $P_i^{\mathrm{disp}}(s)/P_i^{\mathrm{disp}}(0)$).
   - For the broad $\rho$ meson ($s_{\mathrm{thr},\rho} = 4 M_{\pi^+}^2$), the energy-dependent $P$-wave width is damped by the $L=1$ Blatt--Weisskopf barrier factor $B_1(q(x), p_R) = [1 + (q(M_\rho^2)/p_R)^2]/[1 + (q(x)/p_R)^2]$ with $q(x) = \frac{1}{2}\sqrt{x - 4 M_{\pi^+}^2}$ ($p_R \approx M_\rho$):
     $$
     \Gamma_\rho(x) = \Gamma_\rho \frac{M_\rho^2}{x}\left(\frac{q(x)}{q(M_\rho^2)}\right)^3 B_1(q(x), p_R),
     $$
     which ensures $\operatorname{Im} P_\rho^{\mathrm{disp}}(x) \sim x^{-2}$ at large $x$ and hence a rapidly convergent spectral representation.
   - For the narrower $\omega$ and $\phi$ mesons, narrow poles ($W_i^{\mathrm{disp}}(s) \to W_i(s)$) are accurate below $M_\omega$, while for $M_\omega \lesssim m_a \le 1.0\,\mathrm{GeV}$ the $\omega$ propagator is dressed with a damped $3\pi$ phase-space width above the physical threshold $s_{\mathrm{thr},\omega} = 9 M_{\pi^+}^2$ (and optionally $\phi$ with $K^+ K^-$, $K_S K_L$ using $p_R = 202.4\,\mathrm{MeV}$, and $B_1^2$-damped $\rho\pi$ above $(M_\rho + M_{\pi^+})^2$, adapting `Messerli:2025rnv` Sec. 3.2).
   - Because $P_i^{\mathrm{disp}}(s)/P_i^{\mathrm{disp}}(0) = 1$ at $s = 0$ and the hadronic constant ultraviolet term was already cancelled before dressing, this replacement preserves both the exact real-photon normalization $F_{a\gamma\gamma}(0,0)$ and exact ultraviolet vanishing $F_{a\gamma^*\gamma^*}^{\mathrm{double\text{-}V}}(-Q^2, -Q^2) \sim 1/Q^4$ identically.

---

# 3. Single-vector and effective higher-vector component $F_{a\gamma^*\gamma^*}^{\mathrm{single\text{-}V}}(s_1, s_2)$

## Formula

After partial-fractioning the `Kampf:2011ty` amplitude under the $U(3)$ equation of motion and Eq. (35), every cross-virtuality term $s_2 W_i(s_1) + s_1 W_i(s_2)$ cancels identically, leaving single-vector coefficients
$$
\begin{aligned}
A_i^{\mathrm{single}}
&= \frac{1}{f_a}\operatorname{tr}\!\big(T_i Q \widehat c_q^A\big)\!\left[
  \frac{N_C (M_V^2 - M_i^2)}{4\pi^2 F_V} + \frac{2 f_\pi^2 \delta_{\mathrm{BL}}}{F_V}
\right]
+ \frac{f_\pi^2 (1 + \delta_{\mathrm{BL}})}{f_a F_V (M_P^2 - m_a^2)}\operatorname{tr}\!\big(T_i Q \{\widehat c_q^P, \chi_0\}\big) \\
&\quad + \frac{1}{f_a}\operatorname{tr}(T_i Q)\operatorname{tr}\!\big(\{\widehat c_q^P, \chi_0\}\big)\!\left[
  16\sqrt{2}\,\kappa_{13}^V
  + \frac{d_{m0}}{d_m}\frac{f_\pi^2 (1 + \delta_{\mathrm{BL}})}{3 F_V (M_P^2 - m_a^2)}
\right].
\end{aligned}
$$
At exact Brodsky--Lepage ($\delta_{\mathrm{BL}} = 0$) and leading $1/N_C$ ($\kappa_{13}^V = d_{m0} = 0$), only vector mass splitting ($M_i \neq M_V$) and the quark-mass-suppressed excited-pseudoscalar exchange survive:
$$
A_i^{\mathrm{single}}\Big|_{\delta_{\mathrm{BL}}=0,\,\mathrm{OZI}=0}
= \frac{N_C (M_V^2 - M_i^2)}{4\pi^2 f_a F_V}\operatorname{tr}\!\big(T_i Q \widehat c_q^A\big)
+ \frac{f_\pi^2}{f_a F_V (M_P^2 - m_a^2)}\operatorname{tr}\!\big(T_i Q \{\widehat c_q^P, \chi_0\}\big).
$$

To enforce Brodsky--Lepage $1/Q^2$ falloff in the singly virtual limit ($s_1 \to -\infty, s_2 = 0$) and avoid double counting the symmetric $1/Q^2$ QCD operator product expansion when adding the high-energy component $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}$, the second photon leg of each surviving single-vector term is softened by an effective higher vector resonance $V'$ of mass $M_{V'} \approx 1.45\,\mathrm{GeV}$ (varied over $1.3\text{--}1.7\,\mathrm{GeV}$):
$$
\boxed{
F_{a\gamma^*\gamma^*}^{\mathrm{single\text{-}V}}(s_1, s_2)
= \sum_{i \in \{\rho,\omega,\phi\}} A_i^{\mathrm{single}}\!\left[
  W_i^{\mathrm{disp}}(s_1)\,\frac{M_{V'}^2}{M_{V'}^2 - s_2}
  + \frac{M_{V'}^2}{M_{V'}^2 - s_1}\,W_i^{\mathrm{disp}}(s_2)
\right].
}
$$

## Derivation and real-photon consistency check

1. **Origin of the surviving single-vector terms:**
   In the chiral limit ($m_q = 0$, hence $\chi_0 = 0$) with degenerate vector masses ($M_i = M_V$) and $\delta_{\mathrm{BL}} = 0$, the `Kampf:2011ty` short-distance relations make $A_i^{\mathrm{single}} = 0$ identically across the entire $U(3)$ nonet, reducing the chiral-limit $\pi^0$ form factor to pure double-vector exchange (`Kampf:2011ty` Eq. (45)). Away from the chiral limit, nonzero $M_i \neq M_V$ (principally $M_\phi \neq M_\rho$) and the quark-mass excited-pseudoscalar coupling $a \to P \to V\gamma^*$ generate small nonzero $A_i^{\mathrm{single}}$.

2. **Why effective higher-vector softening is introduced:**
   Without the $M_{V'}^2/(M_{V'}^2 - s)$ factor, a single-propagator term $A_i^{\mathrm{single}}[W_i^{\mathrm{disp}}(s_1) + W_i^{\mathrm{disp}}(s_2)]$ approaches a nonzero constant $\sum_i A_i^{\mathrm{single}} R_i / M_i^2$ in the singly virtual limit ($s_1 \to -\infty, s_2 = 0$), violating Brodsky--Lepage scaling, and generates a symmetric $1/Q^2$ tail $\frac{2}{Q^2}\sum_i R_i^{\mathrm{eff}} A_i^{\mathrm{single}}$ (where $R_i^{\mathrm{eff}} = \frac{R_i}{M_i^2 P_i^{\mathrm{disp}}(0)}$) that would overlap with the QCD OPE piece $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}$. Multiplying the un-dressed photon leg by $\frac{M_{V'}^2}{M_{V'}^2 - s}$:
   - equals $1$ at $s = 0$, leaving the real-photon limit $F_{a\gamma^*\gamma^*}(0,0)$ **strictly unchanged**,
   - restores $1/Q^2$ falloff in the singly virtual limit ($s_1 \to -\infty, s_2 = 0$),
   - makes $F_{a\gamma^*\gamma^*}^{\mathrm{single\text{-}V}}(-Q^2, -Q^2) \sim 1/Q^4$ in the doubly virtual limit, eliminating any $1/Q^2$ double counting with $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}$, and
   - represents the physical vector-meson dominance of the pointlike $a V_i \gamma^*$ vertex by excited vector mesons ($\rho', \omega', \phi'$).

   *(As a systematic cross-check, one can alternatively omit the $M_{V'}$ factor and subtract $6\sum_i R_i^{\mathrm{eff}} A_i^{\mathrm{single}}$ from $\bar F_{\mathrm{asym}}^a$ in $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}$ so that the symmetric $1/Q^2$ limit still matches QCD exactly; the difference between the two procedures measures the higher-resonance softening uncertainty.)*

3. **Real-photon limit $(s_1, s_2) = (0, 0)$:**
   At $M_i = M_V$, $R_i = F_V \operatorname{tr}(T_i Q)$, and leading $1/N_C$ ($\kappa_{13}^V = \kappa_1^{VV} = d_{m0} = 0$), summing the contact, single-vector, and double-vector pieces at $s_1 = s_2 = 0$ yields
   $$
   F_{a\gamma^*\gamma^*}(0,0)
   = \frac{c_\gamma(\mu_{\mathrm{had}}) - 2 N_C \operatorname{tr}(Q^2 \widehat c_q^A)}{4\pi^2 f_a}
   + \frac{2 f_\pi^2 m_a^2}{f_a M_V^4}\operatorname{tr}\!\big(Q^2 \widehat c_q^A\big)
   - \frac{2 f_\pi^2 (\delta_A - \delta_{\mathrm{BL}})}{f_a M_V^2 (M_P^2 - m_a^2)}\operatorname{tr}\!\big(Q^2 \{\widehat c_q^P, \chi_0\}\big).
   $$
   For $\delta_A = \delta_{\mathrm{BL}}$ (in particular $\delta_A = \delta_{\mathrm{BL}} = 0$), all excited-pseudoscalar shifts cancel identically at $(0,0)$ for every $m_a$, and as $m_a \to 0$ the exact low-energy anomaly theorem $F_{a\gamma^*\gamma^*}(0,0)\big|_{m_a=0} = +\frac{\widehat c_\gamma(0)}{4\pi^2 f_a}$ is recovered without any resonance shift.

---

# 4. High-energy asymptotic component $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_1, s_2)$

## Formula

Adapting `Messerli:2025rnv` Eq. (4.7) directly to the unnormalized ALP transition form factor with finite ALP mass $m_a$ and matching scale $s_m$ ($s_m \approx 1.5\,\mathrm{GeV}^2$, subject to the analyticity bound $s_m > \frac{5}{4}m_a^2$):
$$
\boxed{
F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_1, s_2)
= -\frac{\bar F_{\mathrm{asym}}^a(m_a; \mu)}{m_a^4}\int_{2 s_m}^\infty \mathrm{d}v\left[
  \frac{s_2}{v - s_1}\left(\frac{1}{v - s_1 - s_2} - \frac{1}{s_1 - s_2}\right) f_a^{\mathrm{asym}}(v, s_1)
  + (s_1 \leftrightarrow s_2)
\right],
}
$$
where
$$
f_a^{\mathrm{asym}}(v, s)
= \frac{(v - 2s)^2 - m_a^2 v}{\sqrt{(v - 2s)^2 - 2 m_a^2 v + m_a^4}} + 2s - v.
$$
In the massless limit $m_a \to 0$, $f_a^{\mathrm{asym}}(v, s) = \frac{2 m_a^4 s(v - s)}{(v - 2s)^3} + \mathcal{O}(m_a^6)$ and the expression reduces smoothly to `Messerli:2025rnv` Eq. (4.5):
$$
\lim_{m_a \to 0} F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_1, s_2)
= \bar F_{\mathrm{asym}}^a(0; \mu)\int_{s_m}^\infty \frac{s_1 s_2}{(x - s_1)^2 (x - s_2)^2}\,\mathrm{d}x.
$$
The source-linear ALP asymptotic coefficient $\bar F_{\mathrm{asym}}^a(m_a; \mu)$ (with 2-loop QCD singlet renormalization-group evolution from $\mu_0$ to $\mu$ across the charm and bottom thresholds) is
$$
\boxed{\begin{aligned}
\bar F_{\mathrm{asym}}^a(m_a; \mu)
&= -\frac{2 f_\pi^2}{f_a}\!\left[(\widehat c_q^A)_{uu} - (\widehat c_q^A)_{dd}\right]
- \frac{2 f_\pi^2}{3 f_a}\!\left[(\widehat c_q^A)_{uu} + (\widehat c_q^A)_{dd} - 2(\widehat c_q^A)_{ss}\right] \\
&\quad - \frac{8 f_\pi^2}{3 f_a}\, E_0(\mu; \mu_0)\!\left[(\widehat c_q^A)_{uu} + (\widehat c_q^A)_{dd} + (\widehat c_q^A)_{ss}\right],
\end{aligned}}
$$
where for $\mu > m_b$ (`Bali:2021qem`),
$$
E_0(\mu; \mu_0)
= \exp\!\left[
  -\frac{2}{3}\frac{\alpha_s(\mu_0)}{\pi}
  -\frac{22}{75}\frac{\alpha_s(m_c)}{\pi}
  -\frac{198}{575}\frac{\alpha_s(m_b)}{\pi}
  +\frac{30}{23}\frac{\alpha_s(\mu)}{\pi}
\right],
$$
which approaches $E_0(\infty; 1.0\,\mathrm{GeV}) \approx 0.858$ ($E_0(\infty; 2.0\,\mathrm{GeV}) \approx 0.886$). At leading order in $\alpha_s$, the heavy quarks $c$ and $b$ do not contribute when $c_c(\mu_{\mathrm{had}}) = c_b(\mu_{\mathrm{had}}) = 0$ (any nonzero heavy-quark axial matrix elements enter additively as $+\frac{8}{3} F_a^c + \frac{2}{3} F_a^b$).

## Derivation

1. **Leading electromagnetic-current OPE (`alp-hard-current-ope.md`):**
   Contracting two electromagnetic currents $J_{\mathrm{em}}^\mu = \sum_f Q_f \bar q_f \gamma^\mu q_f$ through a free massless hard-quark propagator at large Euclidean relative momentum $q = (q_1 - q_2)/2$ with fixed soft $p = q_1 + q_2$ gives
   $$
   i\int \mathrm{d}^4 x\, e^{i q\cdot x}\, T\!\left\{J_{\mathrm{em}}^\mu(x/2) J_{\mathrm{em}}^\nu(-x/2)\right\}
   \supset \frac{2 i}{q^2 + i0}\epsilon^{\mu\nu\rho\sigma} q_\rho \sum_f Q_f^2 \bar q_f \gamma_\sigma \gamma_5 q_f.
   $$
   Taking the vacuum-to-ALP matrix element and projecting onto the scalar transition form factor yields
   $$
   F_{a\gamma^*\gamma^*}(s_1, s_2)
   \supset \frac{2 i}{(q^2 + i0) m_a^2}\sum_f Q_f^2\, p^\sigma \langle 0 | \bar q_f \gamma_\sigma \gamma_5 q_f | a(p) \rangle.
   $$

2. **LO $U(3)$ ChPT vacuum-to-ALP axial-current matrix element:**
   Coupling an external axial source $a_{\mathrm{ext},\sigma}$ to the leading-order $U(3)$ chiral Lagrangian $\mathcal{L}_2 = \frac{f_\pi^2}{4}\operatorname{tr}(u_\sigma u^\sigma) + \frac{f_\pi^2}{4}\operatorname{tr}(\chi_+) - \frac{f_\pi^2 m_0^2}{12} X_{TC}^2$ shifts the vielbein to $u_\sigma = -\frac{\partial_\sigma \Phi}{f_\pi} + \frac{2}{f_a}\widehat c_q^A \partial_\sigma a + 2 a_{\mathrm{ext},\sigma} + \mathcal{O}(\text{fields}^2)$. Differentiating with respect to $(a_{\mathrm{ext},\sigma})_{ff}$ gives the diagonal quark axial current
   $$
   \bar q_f \gamma^\sigma \gamma_5 q_f = -f_\pi \partial^\sigma \Phi_{ff} + \frac{2 f_\pi^2}{f_a}(\widehat c_q^A)_{ff}\,\partial^\sigma a.
   $$
   In the no-mixing basis $\langle 0 | \Phi | a(p) \rangle = 0$, while $\langle 0 | \partial_\sigma a(0) | a(p) \rangle = -i p_\sigma$, giving the basis-invariant result
   $$
   \langle 0 | \bar q_f \gamma_\sigma \gamma_5 q_f | a(p) \rangle
   = -2 i \frac{f_\pi^2}{f_a}(\widehat c_q^A)_{ff}\, p_\sigma.
   $$
   (In an unrotated chiral basis with nonzero ALP--meson mixing, the direct $c_q^A$ contact term cancels identically against the meson-overlap contribution, leaving the exact same matrix element.) On the $\pi^0$ pole in the isospin limit, this matches $\langle 0 | \bar u \gamma_\sigma \gamma_5 u - \bar d \gamma_\sigma \gamma_5 d | \pi^0(p) \rangle = +2 i f_\pi p_\sigma$ with the standard $f_\pi \approx 92.3\text{--}93\,\mathrm{MeV}$ convention shared by `Alda:2026nrd`, `Messerli:2025rnv`, `Hoferichter:2018kwz`, and `Bali:2021qem`.

3. **Asymptotic coefficient and 2-loop QCD singlet RG evolution (`Bali:2021qem`):**
   Evaluating the OPE formula at symmetric spacelike virtualities $s_1 = s_2 = -Q^2$ (where $q^2 = -Q^2 - m_a^2/4$) and matching to $\lim_{Q^2\to\infty} Q^2 F_{a\gamma^*\gamma^*}(-Q^2, -Q^2) = \frac{1}{3}\bar F_{\mathrm{asym}}^a$ (`Messerli:2025rnv` Eq. (4.1)) gives the bare three-flavor coefficient
   $$
   \bar F_{\mathrm{asym}}^{a,(0)}(m_a)
   = -12 \frac{f_\pi^2}{f_a}\operatorname{tr}\!\big(Q^2 \widehat c_q^A\big)
   = -\frac{4 f_\pi^2}{3 f_a}\!\left[4(\widehat c_q^A)_{uu} + (\widehat c_q^A)_{dd} + (\widehat c_q^A)_{ss}\right].
   $$
   Decomposing $Q^2 = \frac{1}{6}\lambda^3 + \frac{1}{6\sqrt{3}}\lambda^8 + \frac{\sqrt{2}}{3\sqrt{3}}\lambda^0$ separates the conserved non-singlet ($I=1$ and octet) axial currents, which have zero anomalous dimension, from the flavor-singlet axial current $A_\sigma^0 = \bar q \frac{\lambda^0}{2}\gamma_\sigma \gamma_5 q$, which runs at two loops due to the QCD axial anomaly (`Bali:2021qem`). Solving the 2-loop renormalization-group equation with $r_1^{(N_f)} = \frac{6 N_f}{33 - 2 N_f}$ ($r_1^{(3)} = \frac{2}{3}$, $r_1^{(4)} = \frac{24}{25}$, $r_1^{(5)} = \frac{30}{23}$) and matching continuously across $N_f = 3 \to 4 \to 5$ at $m_c$ and $m_b$ produces the evolution factor $E_0(\mu; \mu_0)$ multiplying only the flavor-singlet trace $(\widehat c_q^A)_{uu} + (\widehat c_q^A)_{dd} + (\widehat c_q^A)_{ss}$.

4. **Massive light-cone representation and analyticity domain (`Messerli:2025rnv` Eqs. (4.6)–(4.7)):**
   At arbitrary unequal large virtualities with leading conformal light-cone distribution amplitude $\phi(u) = 6u(1-u)$ and retained ALP-mass term $-u(1-u) m_a^2$ in the hard-quark denominator, the leading-twist form factor is (`Messerli:2025rnv` Eq. (4.6))
   $$
   F_{a\gamma^*\gamma^*}^{\mathrm{LC}}(s_1, s_2)
   = -\frac{\bar F_{\mathrm{asym}}^a(m_a; \mu)}{3}\int_0^1 \mathrm{d}u\,\frac{6 u (1-u)}{u s_1 + (1-u) s_2 - u(1-u) m_a^2}.
   $$
   Casting this into a subtracted double-spectral representation with continuum threshold $v = s_1' + s_2' \ge 2 s_m$ and boundary subtractions enforcing $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_1, 0) = F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(0, s_2) = 0$ yields the boxed formula for $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_1, s_2)$ (`Messerli:2025rnv` Eq. (4.7)). Its properties are:
   - **Zero low-energy contamination:** $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(s_1, s_2) = \mathcal{O}(s_1 s_2)$ near $(0,0)$, so it preserves $F_{a\gamma^*\gamma^*}(0,0)$ and all singly virtual slopes identically.
   - **Exact leading-twist asymptotics:** For fixed virtuality asymmetry $w = (s_1 - s_2)/(s_1 + s_2) \in (-1, 1)$ at large $Q^2 = -(s_1 + s_2)/2$, it reproduces the exact leading-twist Brodsky--Lepage convolution for $\phi(u) = 6u(1-u)$, and in particular $\lim_{Q^2\to\infty} Q^2 F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(-Q^2, -Q^2) = +\frac{1}{3}\bar F_{\mathrm{asym}}^a(m_a; \mu)$.
   - **Analyticity threshold for the dilepton loop:** The square root $\sqrt{(v - 2s)^2 - 2 m_a^2 v + m_a^4}$ moves the onset of the asymptotic branch cut from $s_m$ down to
     $$
     s_{\mathrm{thr}}^{\mathrm{asym}}(s_m, m_a) = s_m - \frac{m_a}{2}\sqrt{4 s_m - m_a^2}.
     $$
     Ensuring that the asymptotic continuum does not generate an unphysical imaginary part in the two-photon loop requires $4 s_{\mathrm{thr}}^{\mathrm{asym}}(s_m, m_a) > m_a^2$, which is equivalent to the exact bound
     $$
     s_m > \frac{5}{4} m_a^2.
     $$
     Choosing $s_m = 1.5\,\mathrm{GeV}^2$ (varied over $[1.3, 1.9]\,\mathrm{GeV}^2$) satisfies this condition cleanly across the full chiral/resonance window $2 m_e < m_a \le 1.0\,\mathrm{GeV}$.

---

# Summary of physical limits and provenance

- **Real-photon limit ($s_1 = s_2 = 0$):** Controlled entirely by $F^{\mathrm{contact}} + F^{\mathrm{single\text{-}V}} + F^{\mathrm{double\text{-}V}}$ ($F^{\mathrm{asym}}(0,0) = 0$); reproduces the exact chiral anomaly at $m_a \to 0$ when $\delta_A = \delta_{\mathrm{BL}}$.
- **Singly virtual large-$Q^2$ limit ($s_1 = -Q^2 \to -\infty$, $s_2 = 0$):** Falls as $1/Q^2$ (Brodsky--Lepage scaling) via the $V'$-softened single-vector and double-vector exchanges.
- **Doubly virtual large-$Q^2$ limit ($s_1 = s_2 = -Q^2 \to -\infty$):** For $c_\gamma(\mu_{\mathrm{had}}) = 0$, the constant term vanishes identically, $F^{\mathrm{single\text{-}V}} + F^{\mathrm{double\text{-}V}}$ falls as $1/Q^4$, and $F^{\mathrm{asym}}$ reproduces the exact QCD OPE $+\frac{1}{3}\bar F_{\mathrm{asym}}^a(m_a; \mu)/Q^2$, guaranteeing ultraviolet convergence of the $a \to \ell^+\ell^-$ two-photon loop.
- **Neutral-meson pole residues ($m_a \to m_{\pi^0}, m_\eta, m_{\eta'}$):** Reproduces the $\pi^0$ and $\eta$ transition form factors at $(0,0)$ and in the asymptotic regime (within $1\sigma$ for $\eta$ against `Messerli:2025rnv`), while the $\eta'$ normalization offset tracks the expected leading-order $U(3)$ singlet decay-constant / OZI ($\kappa_{13}^V, \kappa_1^{VV}$) systematic.
- **Underlying detailed derivation records:** [alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md), [alp-hard-current-ope.md](alp-hard-current-ope.md), [alp-axial-asymptotic-tff.md](alp-axial-asymptotic-tff.md), and [alp-doubly-virtual-tff-library.md](alp-doubly-virtual-tff-library.md).
