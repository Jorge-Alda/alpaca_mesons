---
title: Magnetized ALP decay to lepton pairs and the timelike singly virtual TFF
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [GomezDumm:2026rkn, GomezDumm:2026jwe, Alda:2026nrd, Bauer:2020jbp, Messerli:2025rnv, Kampf:2011ty]
provenance: assumption
---

# Scope, conventions, and provenance

This note adapts the magnetized $\pi^0$--$\gamma$ mixing and $\pi^0 \to e^+e^-$ formalism of `GomezDumm:2026rkn` and `GomezDumm:2026jwe` to a quark- and/or gluon-coupled axion-like particle (ALP) in the conventions of this repository (`Alda:2026nrd`, `Bauer:2020jbp`, and `Messerli:2025rnv`). All notation follows [alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md): natural units ($\hbar = c = 1$), metric $\eta^{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$, canonical Levi-Civita orientation $\epsilon^{0123} = +1$ ($\tilde F^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\alpha\beta}F_{\alpha\beta}$), $e = \sqrt{4\pi\alpha_{\mathrm{em}}} > 0$, uniform external magnetic field $\vec B = B\hat z$, and $B_e \equiv |eB|$.

Both `GomezDumm:2026rkn` (Eq. (43)) and `GomezDumm:2026jwe` use this exact same metric and $\epsilon^{0123} = +1$ orientation; their source extracts are recorded in [GomezDumm:2026rkn index](../../extracts/GomezDumm:2026rkn/INDEX.md) and [GomezDumm:2026jwe index](../../extracts/GomezDumm:2026jwe/INDEX.md). Established equations from those papers and from our vacuum TFF construction are explicitly distinguished from weak-field ALP adaptations and phenomenological regime boundaries.

In `Alda:2026nrd`'s no-mixing $U(3)$ basis with positive photon-operator normalization (`Bauer:2020jbp`), the unnormalized ALP transition form factor $F_{a\gamma^*\gamma^*}(s_1, s_2)$ (`Messerli:2025rnv` Eq. (2.4)) is normalized at the real-photon point by
$$
g_{a\gamma\gamma} \equiv e^2 F_{a\gamma\gamma}(0,0) = \frac{\alpha_{\mathrm{em}}}{\pi f_a}\widehat c_\gamma(m_a)
\quad\text{(leading order)}, \qquad
\Gamma(a\to\gamma\gamma) = \frac{\pi\alpha_{\mathrm{em}}^2 m_a^3}{4}\big|F_{a\gamma\gamma}(0,0)\big|^2,
$$
where $\widehat c_\gamma(m_a) = c_\gamma(\mu_{\mathrm{had}}) - 2 N_C \operatorname{tr}(Q^2 \widehat c_q^A)$ with $\widehat c_q^A = -\mathbb{M}_a^{-1}(C)$.

# 1. Physical mechanism: lifting the $B = 0$ two-photon loop suppression

At $B = 0$, a purely gluophilic or light-quark-coupled ALP ($c_\gamma(\mu_{\mathrm{had}}) = c_\ell(\mu_{\mathrm{had}}) = 0$) decays to $\ell^+\ell^-$ at $\mathcal{O}(\alpha_{\mathrm{em}}^2)$ through the two-photon loop $a \to \gamma^*\gamma^* \to \ell^+\ell^-$, which requires the full **doubly virtual** form factor $F_{a\gamma^*\gamma^*}(s_1, s_2)$ ([alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md)).

A uniform static magnetic field $\vec B = B\hat z$ breaks rotational invariance and opens a **one-photon** tree-level-in-QED channel $a \to \gamma^{(2)*} \to \ell^+\ell^-$ at $\mathcal{O}(\alpha_{\mathrm{em}})$ (`GomezDumm:2026rkn`; `GomezDumm:2026jwe`):

1. **Exclusive coupling to the $\lambda = 2$ photon mode:** Decomposing $p^\mu = (p^0, p^1, p^2, p^3)$ into longitudinal $p_\parallel^\mu = (p^0, 0, 0, p^3)$ ($p_\parallel^2 = E_a^2 - p_z^2 = m_a^2 + p_\perp^2$) and transverse $\vec p_\perp = (p^1, p^2)$ components, the external magnetic field couples a pseudoscalar exclusively to the $\lambda = 2$ polarization vector
   $$
   \epsilon^\mu(2) = \frac{1}{\sqrt{p_\parallel^2}}(p^3, 0, 0, p^0), \qquad \epsilon(2)^2 = -1,
   $$
   whose dynamical electric field is parallel to $\vec B$ (`GomezDumm:2026rkn` Sec. II.B).
2. **Exact weak-field matching to the timelike singly virtual TFF:** Because a static uniform field injects zero four-momentum ($q_2^\mu = 0$), the single virtual photon carries the full ALP four-momentum ($q_1^\mu = p^\mu$, hence $q_1^2 = m_a^2$ and $q_2^2 = 0$). Matching `GomezDumm:2026rkn` Eqs. (32), (47), (49), and (A.7) to our canonical TFF normalization (`Messerli:2025rnv` Eq. (2.4)) gives, in the weak-field regime ($B_e \ll \Lambda_{\mathrm{QCD}}^2$ for light hadrons, $B_e \ll m_q^2$ for heavy quarks), the exact $\mathcal{O}(B)$ renormalized $a$--$\gamma^{(2)}$ transition amplitude
   $$
   \Pi_{a\gamma}^{(2)}(p; B)\Big|_{\mathcal{O}(B)} = e^2 B \sqrt{p_\parallel^2}\, F_{a\gamma^*\gamma}(m_a^2, 0),
   $$
   with exact unit prefactor verified directly from the chiral limit of `GomezDumm:2026rkn` Eq. (A.7). Because the $a$--$\gamma^{(2)}$ mixing scales as $1/f_a \ll 1/f_\pi$, a single $a \to \gamma^{(2)*}$ insertion dressed by the magnetized $\gamma^{(2)}$ propagator
   $$
   D_{\gamma_2\gamma_2}(p; B) = \frac{1}{p^2 - \Pi_{\gamma_2\gamma_2}(p; B)}
   $$
   suffices unless $m_a$ hits a near-degeneracy with $m_{\pi^0}(B)$, $m_\eta(B)$, or the magnetized photon pole $p^2 = \operatorname{Re}\Pi_{\gamma_2\gamma_2}(p; B)$ (in `GomezDumm:2026rkn`'s inverse-propagator sign convention, $\mathcal{G}_{\gamma_2\gamma_2}(p) = -[p^2 - \Pi_{\gamma_2\gamma_2}(p; B)]$).
3. **Connection to our `alps_Bfield` singly virtual TFF:** Setting $s_1 = m_a^2 + i0^+$ and $s_2 = 0$ in [alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md), the asymptotic component $F_{a\gamma^*\gamma^*}^{\mathrm{asym}}(m_a^2, 0)$ of `Messerli:2025rnv` Eq. (4.7) vanishes identically, leaving purely the contact plus dispersive vector-resonance contributions:
   - For $m_a \lesssim 0.3\,\mathrm{GeV}$, $F_{a\gamma^*\gamma}(m_a^2, 0) \simeq F_{a\gamma\gamma}(0,0)[1 + \mathcal{O}(m_a^2/M_V^2)]$.
   - For $0.3\,\mathrm{GeV} \lesssim m_a \le 1.0\,\mathrm{GeV}$, $F_{a\gamma^*\gamma}(m_a^2, 0)$ probes the timelike $\rho, \omega, \phi$ resonance region directly: it becomes complex above $2 M_\pi$, is strongly enhanced near $M_\rho, M_\omega, M_\phi$, and stays **nonzero even at the real-photon zero crossing** $m_a^* \approx 0.626\,\mathrm{GeV}$ where $F_{a\gamma\gamma}(0,0) = 0$.
   - For heavy quarks ($c, b, t$) or perturbative $m_a \gtrsim 2\,\mathrm{GeV}$, the one-loop quark triangle must be evaluated at singly virtual kinematics $(p^2, q_1^2, q_2^2) = (m_a^2, m_a^2, 0)$:
     $$
     1 - I_{\mathrm{sv}}(\tau_q), \qquad
     I_{\mathrm{sv}}(\tau_q) = m_q^2 \int_0^1 \frac{\mathrm{d}z}{m_q^2 - z(1-z)m_a^2 - i\epsilon}, \qquad
     \tau_q = \frac{4 m_q^2}{m_a^2},
     $$
     whose heavy-quark decoupling is $1 - I_{\mathrm{sv}}(\tau_q) \simeq -\frac{m_a^2}{6 m_q^2}$ (twice the $-\frac{m_a^2}{12 m_q^2}$ decoupling of on-shell $a\to\gamma\gamma$).

# 2. Rest-frame and moving-frame decay rates in a magnetic field

## Rest-frame rate and Landau-level thresholds

Replacing $m_{\pi^0} \to m_a$ and $(G_{\pi qq}\tan\Theta)^2 \to \left|\frac{e^2 B\, m_a\, F_{a\gamma^*\gamma}(m_a^2, 0)}{m_a^2 - \Pi_{\gamma_2\gamma_2}(m_a^2; B)}\right|^2$ in `GomezDumm:2026jwe` Eqs. (24)--(25) yields the rest-frame decay width for $\ell = e, \mu$ (at weak field in the hadronic vertex, $B_e \ll \Lambda_{\mathrm{QCD}}^2$):
$$
\Gamma(a \to \ell^+\ell^-; B)
= \frac{4\alpha_{\mathrm{em}} B_e}{m_a^2}\left|\frac{e^2 B\, m_a\, F_{a\gamma^*\gamma}(m_a^2, 0)}{m_a^2 - \Pi_{\gamma_2\gamma_2}(m_a^2; B)}\right|^2
\sum_{n=0}^{n_{\max}} \frac{4 n B_e + (2 - \delta_{n0}) m_\ell^2}{\sqrt{m_a^2 - 8 n B_e - 4 m_\ell^2}},
$$
where only diagonal Landau levels $n = m$ contribute at rest, up to the exact cutoff (`GomezDumm:2026jwe` Eq. (25))
$$
n_{\max} = \left\lfloor \frac{m_a^2 - 4 m_\ell^2}{8 B_e} \right\rfloor, \qquad
eB_{\mathrm{LLL}}^{(\ell)} \equiv \frac{m_a^2 - 4 m_\ell^2}{8}.
$$
When vacuum polarization in the denominator is neglected ($\Pi_{\gamma_2\gamma_2} \to 0$), the $1/f_a^2$ dependence cancels identically in the ratio to vacuum $\Gamma(a\to\gamma\gamma)$, giving two exact analytic asymptotes (derived algebraically from `GomezDumm:2026jwe` Eq. (24)):

1. **Continuum regime ($B_e \ll eB_{\mathrm{LLL}}^{(\ell)}$, many Landau levels open):**
   $$
   \frac{\Gamma(a\to\ell^+\ell^-; B)}{\Gamma(a\to\gamma\gamma)}
   \simeq \frac{16}{3}\left(\frac{eB}{m_a^2}\right)^2
   \left(1 + \frac{2 m_\ell^2}{m_a^2}\right)\sqrt{1 - \frac{4 m_\ell^2}{m_a^2}}\,
   \left|\frac{F_{a\gamma^*\gamma}(m_a^2, 0)}{F_{a\gamma\gamma}(0,0)}\right|^2.
   $$
2. **Lowest Landau level (LLL) regime ($B_e > eB_{\mathrm{LLL}}^{(\ell)}$, only $n = 0$ open):**
   $$
   \frac{\Gamma(a\to\ell^+\ell^-; B)}{\Gamma(a\to\gamma\gamma)}
   = 64\left(\frac{m_\ell}{m_a}\right)^2 \left(\frac{eB}{m_a^2}\right)^3
   \left(1 - \frac{4 m_\ell^2}{m_a^2}\right)^{-1/2}
   \left|\frac{F_{a\gamma^*\gamma}(m_a^2, 0)}{F_{a\gamma\gamma}(0,0)}\right|^2.
   $$

Physical features:
- **LLL chirality suppression and threshold jump:** For $B_e > eB_{\mathrm{LLL}}^{(\ell)}$, massless LLL leptons are $1+1$D chirality eigenstates, enforcing the $(m_\ell/m_a)^2$ suppression while the rate grows as $(eB)^3$. Immediately below $eB_{\mathrm{LLL}}^{(\ell)}$, $n = 1$ opens without $(m_\ell/m_a)^2$ suppression, producing a $\sim m_a^2 / m_\ell^2$ jump and sharp threshold spikes (`GomezDumm:2026jwe` Sec. III).
- **Strong $m_a$ leverage:** Because $eB_{\mathrm{LLL}} \propto m_a^2$ and the LLL crossover to $\Gamma_{\gamma\gamma}$ scales as $eB_\times \simeq \frac{m_a^2}{4}(m_a/m_e)^{2/3}$, MeV ALPs experience dramatic enhancements at much weaker fields than $\pi^0$. At $m_a = 10\,\mathrm{MeV}$: the $B$-induced channel overtakes the $B = 0$ two-photon loop near $B \sim 10^{13}\,\mathrm{G}$; $eB_{\mathrm{LLL}} \simeq 1.2\times 10^{-5}\,\mathrm{GeV}^2$ ($B \simeq 2\times 10^{15}\,\mathrm{G}$); and LLL dominance over $a\to\gamma\gamma$ occurs near $eB_\times \sim 2\times 10^{-4}\,\mathrm{GeV}^2$ ($B \sim 3\times 10^{16}\,\mathrm{G}$), still well below $\Lambda_{\mathrm{QCD}}^2$.
- **Essential role of $\Pi_{\gamma_2\gamma_2}(p; B)$:**
  1. `GomezDumm:2026rkn` derived $\operatorname{Im}\mathcal{G}_{\gamma_2\gamma_2}^{(e)}$ in Eq. (A.17) but neglected it numerically, leaving unregulated $1/\sqrt{m_a^2 - 8 n B_e - 4 m_e^2}$ spikes in `GomezDumm:2026jwe` Eq. (24). Resumming $\Pi_{\gamma_2\gamma_2}$ in $D_{\gamma_2\gamma_2}$ regulates every Landau threshold into a finite peak.
  2. In the strong-field LLL limit ($B_e \gg p_\parallel^2 \gg 4 m_e^2$), the $\lambda = 2$ photon acquires a Schwinger-like mass $M_\gamma^2(B) \simeq \frac{2\alpha_{\mathrm{em}}}{\pi} B_e$. For $m_a = 10\,\mathrm{MeV}$, $\frac{\pi}{2\alpha_{\mathrm{em}}} m_a^2 \approx 0.022\,\mathrm{GeV}^2 \ll \Lambda_{\mathrm{QCD}}^2$, so QED vacuum polarization hits a resonance at $m_a^2 \simeq \frac{2\alpha_{\mathrm{em}}}{\pi} B_e$ and quenches the $(eB)^3$ growth long before QCD itself feels $B$.

## Moving-frame optical-theorem formula and magnetic pair creation

Applying the optical theorem to $a(p) \to \gamma^{(2)*} \to \ell^+\ell^-$ using `GomezDumm:2026rkn` Eq. (A.17) (which reproduces `GomezDumm:2026jwe` Eq. (24) identically at rest) gives the lab-frame width for a moving ALP with transverse momentum $p_\perp = |\vec p|\sin\theta$:
$$
\Gamma_{\mathrm{lab}}(a(p) \to \ell^+\ell^-; B)
= \frac{1}{E_a}\,
\frac{\left|e^2 B\, F_{a\gamma^*\gamma}(m_a^2, 0)\right|^2 (m_a^2 + p_\perp^2)}
     {\left|m_a^2 - \Pi_{\gamma_2\gamma_2}(p; B)\right|^2}
\left(-\operatorname{Im}\Pi_{\gamma_2\gamma_2}^{(\ell)}(p; B)\right).
$$
Because $\vec B$ breaks transverse momentum conservation, the relevant invariant is $p_\parallel^2 = m_a^2 + p_\perp^2$. Consequently:
- For $m_a > 2 m_\ell$ in the continuum regime, the rate acquires a Lorentz-boost enhancement $(m_a^2 + p_\perp^2)/m_a^2 \sim (E_a\sin\theta/m_a)^2$ (and $n_{\max} = \lfloor (p_\parallel^2 - 4m_\ell^2)/(8B_e)\rfloor$ lifts rest-frame LLL suppression whenever $p_\perp^2 \gg 8 B_e$).
- Even for a light ALP with **$m_a < 2 m_e$**, magnetic pair creation $a(p) + B \to e^+e^-$ opens whenever $p_\perp > \sqrt{4 m_e^2 - m_a^2}$.

# 3. Regime summary and caveats

| Regime | Dominant $a \to \gamma^{(2)*}$ input | Magnetized photon propagator $D_{\gamma_2\gamma_2}(p; B)$ | Lepton states / interference |
|---|---|---|---|
| $B_e \ll \Lambda_{\mathrm{QCD}}^2$, $m_a \lesssim 0.3\,\mathrm{GeV}$ | LO/NLO ChPT mixing $\to F_{a\gamma^*\gamma}(m_a^2,0) \simeq F_{a\gamma\gamma}(0,0)$ | Needs $\Pi_{\gamma_2\gamma_2}$ near Landau thresholds and for $B_e \gtrsim \frac{\pi}{2\alpha_{\mathrm{em}}}m_a^2$ | Exact Landau levels ($B_e \gtrsim eB_{\mathrm{LLL}}$); continuum for $B_e \ll eB_{\mathrm{LLL}}$ |
| $B_e \ll \Lambda_{\mathrm{QCD}}^2$, $0.3 \lesssim m_a \le 1.0\,\mathrm{GeV}$ | Timelike singly virtual TFF $F_{a\gamma^*\gamma}(m_a^2, 0)$ with dispersive $\rho,\omega,\phi$ | Vacuum $1/m_a^2$ away from Landau thresholds | Exact Landau levels (both $e^+e^-$ and $\mu^+\mu^-$) |
| $B_e \ll m_q^2$, $m_a \gtrsim 2\,\mathrm{GeV}$ | Perturbative quark triangle $1 - I_{\mathrm{sv}}(\tau_q)$ at $(m_a^2, m_a^2, 0)$ | Vacuum $1/m_a^2$ away from Landau thresholds | Exact Landau levels ($e, \mu, \tau$) |
| $B_e \gtrsim m_\pi^2, \Lambda_{\mathrm{QCD}}^2$ | All-orders-in-$B$ $\Pi_{a\gamma}^{(2)}(p; B)$ (magnetized NJL / ChPT / lattice + Schwinger quark loops; includes $B$-induced isospin breaking from $Q_u \neq Q_d$ and $m_P(B)$ shifts) | Full magnetized QED + QCD $\Pi_{\gamma_2\gamma_2}(p; B)$ | Exact Landau levels (LLL-dominated for $B_e > eB_{\mathrm{LLL}}$) |

**Caveat on RG-induced tree-level $c_e$:** For a hadronic-scale purely gluophilic or light-quark ALP ($c_t = 0$), any radiative $c_e$ is negligible. If $c_t \neq 0$ at a high UV scale $\Lambda$, one-loop electroweak/Yukawa RG running generates $c_e(\mu) \propto \frac{N_C y_t^2}{16\pi^2} c_t \ln(\Lambda/m_t)$ (`Bauer:2020jbp`), whose direct $a\bar e i\gamma_5 e$ amplitude (scaling linearly as $\propto c_e^2 m_e^2 B_e$ in the LLL) interferes coherently with the $B$-induced one-photon amplitude.
