---
title: Comparison with NNLO U(3) ChPT (Li:2026xhe) and resonance saturation of its LECs
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Li:2026xhe, Alda:2026nrd, Kampf:2011ty, Bauer:2020jbp, Ecker:1988te, Kaiser:1998ds, Kaiser:2000gs, Bali:2021qem, Messerli:2025rnv, Hoferichter:2018kwz, Adlarson:2016hpp, NA60:2016nad]
provenance: analytical-derivation
---

# Scope and provenance

This record summarizes the basis-invariant comparisons between our doubly virtual ALP transition form factor ([alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md)) and the NLO/NNLO large-$N_C$ $U(3)$ ChPT calculation of `Li:2026xhe` ([Li:2026xhe index](../../extracts/Li:2026xhe/INDEX.md)), together with an LEC-by-LEC evaluation of resonance saturation (`Ecker:1988te`; `Kampf:2011ty`; `Kaiser:1998ds`; `Kaiser:2000gs`; [resonance-saturation-and-dynamical-masses.md](../../nlo/resonance-saturation-and-dynamical-masses.md)). All notation follows `Alda:2026nrd` and canonical $\epsilon^{0123} = +1$.

# 1. Structural differences preventing a naive one-to-one comparison

Three structural differences separate `Li:2026xhe` from our dispersive RChT plus asymptotic construction:

1. **QCD axion ($m_a \to 0$) versus finite-mass ALP ($2 m_e < m_a \le 1.0\,\mathrm{GeV}$):** `Li:2026xhe` considers only the purely gluophilic QCD axion ($m_{a,0} = 0$, $m_a^2 \to 0$ in the $1/f_a$ amplitude coefficient), where the NNLO direct $D_\mu\Theta$ axion--meson kinetic-mixing combination $L_{46} + L_{53}$ drops out and is left unfitted. At finite $m_a$, $L_{46} + L_{53}$ enters the NLO/NNLO quadratic mixing directly.
2. **Order of the quadratic mixing sector:** `Li:2026xhe` diagonalizes the four-state $(\pi^0, \eta_8, \eta_0, a)$ sector through NNLO in the $\delta$-expansion ($p^2 \sim m_q \sim 1/N_C \sim \mathcal{O}(\delta)$), modifying the mixing matrix and decay constants via $L_5, L_8, \Lambda_1, \Lambda_2, L_4, L_6, L_7, L_{18}, L_{25}, v_2^{(2)}, C_i$ and one-loop chiral logarithms, whereas our construction uses LO $U(3)$ mixing (`Alda:2026nrd`) paired with all-virtualities resonance-chiral and dispersive photon dynamics.
3. **Photon-virtuality structure and kinematic domain:** `Li:2026xhe` omits all $\mathcal{O}(N_C p^8)$ local operators and contains strictly additive one-loop functions in $q_1^2$ and $q_2^2$. Consequently, its doubly virtual TFF has no local $(q_1^2)^2 + (q_2^2)^2$ or $q_1^2 q_2^2$ counterterms, zero non-factorizable $q_1^2 q_2^2$ cross-terms, and linear ultraviolet growth $\propto q_1^2 + q_2^2$. It is restricted to $|q_i^2| \le 0.4\,\mathrm{GeV}^2$ and cannot be integrated inside the two-photon loop for $a \to \ell^+\ell^-$.

# 2. Clean comparisons robust to quadratic-sector modifications

Despite the NLO/NNLO shifts in the mixing matrices, four basis-invariant comparisons are well defined:

1. **Exact $m_a \to 0$ real-photon coupling $C_{a\gamma}^{\mathrm{QCD}}$:**
   Accounting for the common factor of $2$ between `Bauer:2020jbp`/`Alda:2026nrd` ($\frac{\alpha_{s,\mathrm{em}}}{4\pi f_a}$) and `Li:2026xhe` ($\frac{\alpha_{s,\mathrm{em}}}{8\pi f_a}$), our ratio $\widehat c_\gamma(0)/c_G$ equals $C_{a\gamma}^{\mathrm{QCD}} = 8\pi^2 f_a F_{a\gamma\gamma}(0)$ identically. At physical isospin breaking ($\epsilon = \epsilon_{\mathrm{phys}}$):
   - Our LO $U(3)$ baseline ([alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md)): $\widehat c_\gamma(0)/c_G = -1.8580$ ($-1.9267$ at $m_0^2 \to \infty$).
   - `Li:2026xhe` Table VII ([phenomenological-benchmarks.md](../../extracts/Li:2026xhe/phenomenological-benchmarks.md)): LO $= -1.8777$ (Input I) / $-1.8430$ (Input II); LO+NLO $= -1.9331(366)$ / $-1.9236(312)$; NNLO $= -1.9578(138)$ / $-1.9214(315)$.

   All NLO+NNLO shifts to quadratic mixing, chiral loops, and odd-parity LECs change $C_{a\gamma}^{\mathrm{QCD}}(m_a \to 0)$ by only $3.4\text{--}5.4\%$ relative to our LO $U(3)$ value, while the dominant $\sim 18\%$ strong isospin-breaking enhancement is already captured at LO.

2. **Exact matching of $\mathcal{O}(N_C p^6)$ odd-parity LECs and normalized slopes $b_P$:**
   Comparing `Li:2026xhe` Eqs. (74)–(76) with `Kampf:2011ty` Eqs. (38)–(40) fixes the exact convention-independent dictionary
   $$
   L_{19}^{6,\epsilon} = -\frac{1}{8}\,C_{22}^W, \qquad
   L_8^{6,\epsilon} = +\frac{1}{4}\,C_7^W.
   $$
   - **Virtuality slope ($L_{19}^{6,\epsilon}$):** Pure vector-meson dominance ($C_{22}^W = \frac{N_C}{64\pi^2 M_V^2}$ at $M_V = 0.77526\,\mathrm{GeV}$) predicts $10^3 L_{19}^{6,\epsilon} = -0.988\,\mathrm{GeV}^{-2}$ ($b_{\pi^0}^{\mathrm{VMD}} = 1/M_V^2 = 1.664\,\mathrm{GeV}^{-2}$). Subtracting `Li:2026xhe`'s one-loop $\pi^0$ slope at $\mu = 770\,\mathrm{MeV}$ ($b_{\pi^0}^{\mathrm{loop}} = -\frac{1}{96\pi^2 F_0^2}[\ln(m_\pi^2/\mu^2)+\ln(m_K^2/\mu^2)+2] = +0.280\,\mathrm{GeV}^{-2}$) yields $10^3 L_{19}^{6,\epsilon} \approx -(0.82\text{--}0.88)\,\mathrm{GeV}^{-2}$. `Li:2026xhe`'s fit instead finds $10^3 L_{19}^{6,\epsilon} = -1.450(52)$ (I) / $-1.289(44)\,\mathrm{GeV}^{-2}$ (II) ($b_{\pi^0}^{\mathrm{tot}} \approx 2.45\text{--}2.72\,\mathrm{GeV}^{-2}$, well above the physical $\pi^0$ slope $\approx 1.76\,\mathrm{GeV}^{-2}$ of `Hoferichter:2018kwz`) because fitting linear ChPT without $\mathcal{O}(N_C p^8)$ curvature to curved timelike $\eta$ data (`Adlarson:2016hpp`; `NA60:2016nad`) up to $q^2 = (0.47\,\mathrm{GeV})^2$ inflates $L_{19}^{6,\epsilon}$, which in turn forces a large negative singlet slope $10^3 L_{239} = -(2.65\text{--}3.73)\,\mathrm{GeV}^{-2}$ to pull the $\eta'$ slope back down.
   - **Quark-mass $(0,0)$ vertex ($L_8^{6,\epsilon}$):** Resonance saturation predicts $10^3 L_8^{6,\epsilon} = +\frac{10^3 f_\pi^2}{256 M_V^4} \approx +0.092\,\mathrm{GeV}^{-2}$ (`Kampf:2011ty` Eq. (76): $+(0.088\pm 0.018)\,\mathrm{GeV}^{-2}$), within $1.4\text{--}1.6\,\sigma$ of `Li:2026xhe`'s fitted $-0.188(176)$ (I) / $-0.230(225)\,\mathrm{GeV}^{-2}$ (II). Because $L_8^{6,\epsilon}$ enters $\eta_8$ with an opposite sign, `Li:2026xhe`'s negative central value pulls $\Gamma(\eta\to\gamma\gamma)$ below experiment ($0.429\text{--}0.458$ vs $0.515(18)\,\mathrm{keV}$), whereas the positive RChT value moves $\Gamma(\eta\to\gamma\gamma)$ upward toward data.

3. **Independent confirmation of the $\eta'$ normalization and OZI diagnosis:**
   In `Li:2026xhe` Table V ([lec-inventory.md](../../extracts/Li:2026xhe/lec-inventory.md)), all three odd-parity OZI / double-trace $(0,0)$ couplings ($\tilde L_2 + 2\tilde L_3$, $L_9^{6,\epsilon}$, $\Lambda_{442}$) are consistent with zero once NLO+NNLO even-parity singlet decay-constant and mixing renormalization ($\mathcal{F}_0 \approx 107\text{--}111\,\mathrm{MeV}$, $F_8 \approx 110\text{--}113\,\mathrm{MeV}$) is included. This independently confirms our conclusion in [alp-doubly-virtual-tff-library.md](alp-doubly-virtual-tff-library.md) that the $\sim 20\%$ LO $U(3)$ $\eta'\to\gamma\gamma$ deficit originates in even-parity singlet mixing rather than large odd-parity OZI couplings ($\kappa_{13}^V, \kappa_1^{VV}$).

4. **Structural complementarity:**
   `Li:2026xhe` provides an NNLO ChPT precision anchor at $(q_1^2, q_2^2) = (0,0)$ and $m_a \to 0$, whereas our dispersive RChT plus `Messerli:2025rnv` Eq. (4.7) framework provides the full $(s_1, s_2)$ virtuality dependence, unitarity cuts, $q_1^2 q_2^2$ structure, and finite-$m_a$ dependence required for $a \to \ell^+\ell^-$.

# 3. Utility of resonance saturation for the LECs of `Li:2026xhe`

| LEC class in `Li:2026xhe` | Parameters | Resonance-saturation prediction | Verdict |
|---|---|---|---|
| Single-trace $\mathcal{O}(N_C p^4)$ even (NLO, $\delta^1$) | $L_5, L_8$ | $L_5 = \frac{c_d c_m}{M_{S_8}^2}$, $L_8 = \frac{c_m^2}{2 M_{S_8}^2} - \frac{d_m^2}{2 M_{P_8}^2} \approx +0.71\times 10^{-3}$ | **Useful at NLO, drifts at NNLO:** $10^3 L_8 = +0.734(18)$ at NLO matches $+0.71$ to $3\%$, then halves to $+0.34\text{--}0.36$ at NNLO; $10^3 L_5 \approx 1.1\text{--}1.6$ matches sign and order of magnitude. |
| Single-trace $\mathcal{O}(N_C p^6)$ odd (NLO, $\delta^2$) | $L_8^{6,\epsilon}, L_{19}^{6,\epsilon}$ | $L_8^{6,\epsilon} = +\frac{1}{4}C_7^W \approx +0.092\times 10^{-3}$; $L_{19}^{6,\epsilon} = -\frac{1}{8}C_{22}^W \approx -0.99\times 10^{-3}\,\mathrm{GeV}^{-2}$ | **Useful and physically cleaner than linear ChPT:** Right scale for both; avoids curvature-induced inflation of $L_{19}^{6,\epsilon}$ in `Li:2026xhe`. |
| $U(1)_A$ / OZI singlet even (NLO $\delta^1$, NNLO $\delta^2$) | $\Lambda_1, \Lambda_2$; $L_{18}, L_{25}, v_2^{(2)}$ | **Zero** in standard $q\bar q$ saturation (`Ecker:1988te`; `Kaiser:1998ds`; `Kaiser:2000gs`) | **Fails completely:** $\Lambda_1$ flips sign NLO ($-0.181$) $\to$ NNLO ($+0.114/+0.233$); $\Lambda_2$ jumps $10\times$ ($-0.038 \to -0.302/-0.537$). Must be taken from lattice QCD (`Bali:2021qem`). |
| Double-trace $\mathcal{O}(p^4)$ even (NNLO, $\delta^2$) | $L_4, L_6, L_7$ | Degenerate nonet: $L_4 = L_6 = L_7^{U(3)} = 0$; $P_8$-only gives $L_7^{U(3)} = +\frac{d_m^2}{6 M_{P_8}^2} \approx +0.07\times 10^{-3} > 0$ | **Sign check on $L_7^{U(3)}$ only:** Keeping $\eta'$ dynamical flips $L_7$ to positive ($10^3 L_7 = +0.565/+0.185$), matching the sign of $P_8$ exchange, while narrow-nonet saturation misses the magnitudes of $L_4, L_6, L_7$. |
| $U(1)_A$ / OZI odd (NLO $\delta^2$, NNLO $\delta^3$) | $\tilde L_2+2\tilde L_3$, $L_9^{6,\epsilon}, L_{239}, \Lambda_{442}$ | **Zero** at leading $1/N_C$ (no $\eta'$ pole once $\eta'$ is dynamical) | **Confirmed for $(0,0)$ couplings:** $\tilde L_2+2\tilde L_3$, $L_9^{6,\epsilon}$, $\Lambda_{442}$ are all compatible with zero; $L_{239}$ is inflated solely to offset $L_{19}^{6,\epsilon}$. |
| Direct $D_\mu\Theta$ kinetic mixing (NNLO, $\delta^2$) | $L_{46} + L_{53}$ | **Zero** in `Ecker:1988te` (topological derivative operator) | **Unconstrained by both lattice meson fits and saturation:** Drops out at $m_a^2 \to 0$, but enters at $\mathcal{O}(m_a^2/f_a)$ in a finite-$m_a$ NNLO ALP calculation. |
| $\mathcal{O}(N_C p^6)$ even (NNLO, $\delta^2$) | $C_{12}, C_{14}, C_{17}, C_{19}, C_{31}$ | Relative ratios imported from prior saturation sets (`Li:2026xhe` Eq. (69)) times free $\alpha$ | **Not confirmed at $\alpha = 1$:** Lattice fit finds $\alpha = +0.089(123)$ (I) and $-0.460(141)$ (II, opposite sign). |

# Implications for future NLO ALP-mixing upgrades

Upgrading our LO `Alda:2026nrd` mixing sector to **NLO ($\mathcal{O}(\delta^1)$: $L_5, L_8, \Lambda_1, \Lambda_2$)** using lattice-QCD inputs (`Bali:2021qem`, `Li:2026xhe`) rather than tree resonance saturation is the cleanest path to reduce the dominant $16\text{--}20\%$ $\eta'$ normalization systematic in our $a \to \ell^+\ell^-$ predictions: it directly captures $F_8, \mathcal{F}_0$ and $\eta$--$\eta'$ kinetic/mass mixing without encountering the unfixed NNLO kinetic-mixing parameter $L_{46} + L_{53}$ or the large NLO/NNLO cancellations in $m_{\eta'}^2$.
