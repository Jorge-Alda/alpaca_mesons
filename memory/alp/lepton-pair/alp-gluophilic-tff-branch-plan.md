---
title: Technical plan for the doubly virtual ALP TFF and dilepton loop on branch alps_Bfield
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Messerli:2025rnv, Kampf:2011ty, Roig:2013baa, Ruiz-Femenia:2003jdx, Bauer:2020jbp, Hoferichter:2018kwz, Bali:2021qem, Omnes:1958hv, ParticleDataGroup:2024cfk]
provenance: assumption
---

# Scope and fixed design choices

This record sets the technical plan for the `alps_Bfield` branch (branched from `origin/main` at `c1d82bd`, without merging `tff_leptons`). The goal is to construct a controlled, source-linear doubly virtual ALP transition form factor $F_{a\gamma^*\gamma^*}(s_1,s_2)$ over all loop virtualities and then evaluate the leading QED two-photon loop amplitude for $a\to\ell^+\ell^-$, specializing phenomenologically to a purely gluophilic ALP at the hadronic matching scale while retaining full source linearity in the no-mixing basis of `Alda:2026nrd`.

Fixed project choices for `alps_Bfield`:

1. **Branch lineage:** Build cleanly on `origin/main` (`c1d82bd`); do not merge `tff_leptons`.
2. **ALP mass domain:** ChPT/RChT-controlled window $2m_e < m_a \le 1\,\mathrm{GeV}$ (excluding small pole-degeneracy neighborhoods around $m_{\pi^0}, m_\eta, m_{\eta'}$), using narrow $\omega,\phi$ poles below $M_\omega$ and dispersively dressed $\omega,\phi$ propagators up to $m_a \le 1\,\mathrm{GeV}$.
3. **Purely gluophilic specialization and source linearity:** Set $c_q = c_\gamma = c_\ell = 0$ and $c_G \neq 0$ at the hadronic matching scale $\mu_{\mathrm{had}}$, so the calculation produces the pure two-photon hadronic loop contribution without UV RG-induced $c_\ell(\mu_{\mathrm{had}})$. Keep the TFF and loop interfaces source-linear in the general diagonal no-mixing sources $(U_a, Y_a, \widehat c_\gamma)$ of `Alda:2026nrd` [@Alda:2026nrd].
4. **Odd-sector resonance couplings:** Use the short-distance-constrained odd-intrinsic-parity couplings of `Kampf:2011ty`, converted to the repository canonical convention $\epsilon^{0123}=+1$ ($\epsilon_{0123}=-1$), metric $(+,-,-,-)$, and positive photon-operator normalization of `Bauer:2020jbp` [@Kampf:2011ty; @Bauer:2020jbp].
5. **TFF and loop convention:** Use the unnormalized scalar TFF $i\mathcal{M} = i e^2 R F_{a\gamma^*\gamma^*}(s_1,s_2)$ with $R = \epsilon_{\mu\nu\rho\sigma}\varepsilon_1^\mu\varepsilon_2^\nu q_1^\rho q_2^\sigma$ and the unnormalized loop functional of [alp-unnormalized-lepton-loop.md](alp-unnormalized-lepton-loop.md), adapted from `Messerli:2025rnv` [@Messerli:2025rnv].

# Physics architecture

## 1. Purely gluophilic ALP in the no-mixing source basis

In `Alda:2026nrd`'s no-mixing prescription ([appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md)), setting $c_q^{AP} = c_q^{VS} = c_\gamma = 0$ and $c_G \neq 0$ at $\mu_{\mathrm{had}}$ yields $C = -(m_0^2/N_f)c_G\mathbf{1}$, with
$$
S = \mathbb{M}_a^{-1}(C), \qquad
\widehat c_q^A = \widehat c_q^P = -S, \qquad
\widehat c_q^V = \widehat c_q^S = 0,
$$
$$
U_a = -\frac{2S}{f_a}, \qquad
Y_a = \frac{2}{f_a}\{S,\chi\}, \qquad
\widehat c_\gamma(m_a) = 2N_c \operatorname{tr}\!\left[Q^2 S\right].
$$
Because physical quark masses satisfy $m_u \neq m_d \neq m_s$, $S$ populates all three neutral diagonal channels ($\pi^0$, $\eta$, $\eta'$), with an $\mathcal{O}(30\%)$ isovector component at $m_a \ll m_{\pi^0}$ and resonant mixing near $m_{\pi^0}, m_\eta, m_{\eta'}$. The leading-order $U(3)$ equation of motion obeys
$$
Y_a + 2m_a^2 U_a - 2 Z_a \mathbf{1} = 0,
$$
with $Z_a \neq 0$, so $U_a$ and $Y_a$ are independent structures across the entire mass window. Keeping the TFF source-linear in $(U_a, Y_a, \widehat c_\gamma)$ preserves direct pole-residue checks on $\pi^0$, $\eta$, and $\eta'$ and supports future RG-evolved UV-gluophilic inputs.

## 2. Mapping `Kampf:2011ty` odd couplings and ALP-specific subtleties

The source extracts [conventions-and-odd-basis.md](../../extracts/Kampf:2011ty/conventions-and-odd-basis.md), [short-distance-constraints-and-couplings.md](../../extracts/Kampf:2011ty/short-distance-constraints-and-couplings.md), and [pion-transition-form-factor.md](../../extracts/Kampf:2011ty/pion-transition-form-factor.md) document `Kampf:2011ty`'s $\kappa_i^X$ basis in $\epsilon_{0123}=+1$. Converting to the canonical repository orientation $\epsilon^{0123}=+1$ flips every odd-parity coupling ($\kappa_i^{X,\mathrm{canon}} = -\kappa_i^{X,\mathrm{source}}$) while leaving even-parity couplings ($F, F_V, G_V, d_m, d_{m0}, M_V, M_P$) unchanged ([levi-civita-convention.md](../../rcht/odd-parity/levi-civita-convention.md)).

Four physics subtleties govern the use of `Kampf:2011ty` for the ALP TFF and must be verified symbolically in Work Package 1:

1. **Direct $\kappa_i^X$ contraction vs $(c_i, d_i)$ under $Z_a \neq 0$:** When $Y_a = -2m_a^2 U_a + 2Z_a\mathbf{1}$ is inserted into [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md), `Kampf:2011ty` Eq. (35) fixes $c_1-c_2+c_5=0$ (removing the unphysical $s_2$ growth and the preliminary-fit $\delta c_1$ null direction), $c_1+c_2-c_5+8c_3=0$, $c_5-c_6$, $d_1+8d_2-d_3$, and $d_3$ (for a chosen $\kappa_3^{PV}$), while `Kampf:2011ty`'s explicit single-trace operators $\mathcal{O}_{12,14,16,17}^V$ and $\mathcal{O}_{2,3}^{VV}$ fix $\kappa_{14}^V$ and $\kappa_2^{VV}$ individually (whereas `Ruiz-Femenia:2003jdx` does not split $c_1$ vs $c_3$ or $d_1$ vs $d_2$ separately). The octet matching leaves a choice for the singlet extension.
2. **Excited pseudoscalar resonance $P(1300)$ exchange and LMD vs Brodsky--Lepage:** Because $\mathcal{L}_R^{(4)} \supset i d_m \langle P\chi_- \rangle$, the ALP mixes linearly with the excited $0^{-+}$ nonet $P$ through $Y_a$. As highlighted in `Roig:2013baa` ([tff-correlator-compatibility.md](../../extracts/Roig:2013baa/tff-correlator-compatibility.md)), using `Kampf:2011ty`'s $\kappa_3^{PV}$-shifted $\kappa_2^{VV}, \kappa_3^{VV}$ requires consistently retaining the explicit $a\to P \to V\gamma^*$ ($\kappa_3^{PV}$) and $a\to P\to VV$ ($\kappa^{VVP}$) diagrams.
   - **Primary low-energy variant:** Full `Kampf:2011ty` LMD+P at exact Brodsky--Lepage ($\delta_{\mathrm{BL}} = 0$, $\kappa^{VVP,\mathrm{canon}} = (+0.57 \pm 0.13)\,\mathrm{GeV}$). Its chiral-limit $U_a$ piece reduces to pure VMD double-propagator $1/Q^4$ doubly-virtual behavior and $1/Q^2$ singly-virtual behavior, avoiding double counting of the symmetric $1/Q^2$ QCD OPE when paired with `Messerli:2025rnv`'s massive asymptotic piece.
   - **Systematic variants:** (a) Modified Brodsky--Lepage fit $\delta_{\mathrm{BL}} = -0.055 \pm 0.025$ (tracking and subtracting its small $-\delta_{\mathrm{BL}}$ symmetric $1/Q^2$ tail before adding $F_a^{\mathrm{asym}}$); (b) vector-only LMD limit ($\kappa_3^{PV}=\kappa^{VVP}=0$, matching `Ruiz-Femenia:2003jdx`), which already carries a $1/Q^2$ doubly-virtual tail and serves as an independent cross-check.
   - Any surviving single-propagator term $\propto Z_a [W_i(s_1) + W_i(s_2)]$ must be isolated symbolically in Work Package 1 and tracked in the high-energy matching and loop integral.
3. **Exact UV cancellation of the hadronic constant $\widehat c_\gamma(m_a)$:** For $c_\gamma(\mu_{\mathrm{had}}) = 0$, $\widehat c_\gamma(m_a)/(4\pi^2 f_a)$ is purely hadronic (rotated from the WZW meson-pole contribution). Leaving a nonzero constant at $s_1, s_2 \to -\infty$ generates a spurious $\ln\Lambda$ UV divergence in the dilepton loop ([alp-unnormalized-lepton-loop.md](alp-unnormalized-lepton-loop.md)). Using `Kampf:2011ty` Eq. (35) together with a universal $F_V$ in the vector-photon residue $R_i = F_V \operatorname{tr}(T_i Q)$ (while keeping physical $M_\rho, M_\omega, M_\phi$ in the propagators) is expected to cancel $+\widehat c_\gamma(m_a)/(4\pi^2 f_a)$ identically at $s_1, s_2 \to -\infty$; introducing $SU(3)$-broken $R_i$ without matching odd couplings would spoil this cancellation. Work Package 1 must verify this identity symbolically for all $m_a$, all diagonal sources $S$, and arbitrary $\delta_{\mathrm{BL}}$.
4. **Double-trace operators $\kappa_{13}^V, \kappa_1^{VV}, d_{m0}$ ($U(3)$ vs $SU(3)$):** `Kampf:2011ty` integrates out the $\eta'$ into $\mathcal{O}(1/M_0^2)$-enhanced double-trace couplings. Because `Alda:2026nrd` keeps the $\eta'$ explicitly dynamical, those $\eta'$-integrated-out values must **not** be imported. In $U(3)$, $\kappa_{13}^V, \kappa_1^{VV}, d_{m0}$ are genuine OZI / $1/N_C$-suppressed parameters: set them to zero as the large-$N_C$ baseline, retain them symbolically in Work Package 1, and bound their systematic uncertainty from the $\eta$ and $\eta'$ pole residues against `ParticleDataGroup:2024cfk` / `Messerli:2025rnv` Eq. (3.2).

## 3. Doubly virtual TFF decomposition across all loop momenta

Following `Messerli:2025rnv` ([doubly-virtual-tff-decomposition.md](../../extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md)), every component of the unnormalized TFF is cast into propagator/dispersive form:
$$
F_{a\gamma^*\gamma^*}(s_1, s_2)
= F_{a}^{\mathrm{low}}(s_1, s_2)
+ F_{a}^{\mathrm{eff}}(s_1, s_2)
+ F_{a}^{\mathrm{asym}}(s_1, s_2).
$$

- **Low-energy isovector ($2\pi/\rho$) baseline:** Because `Kampf:2011ty` does not fix the $VPPP$ couplings $\kappa_{1,2,3,9,10,18}^V$, the primary baseline replaces every $\rho$ propagator $\frac{M_\rho^2}{M_\rho^2 - s}$ (in $\rho$ VJP, $\rho\rho$ VVP, and mixed $\rho I$ VVP) by `Messerli:2025rnv`'s dispersively improved Breit--Wigner form $P_\rho^{\mathrm{disp}}(s)/P_\rho^{\mathrm{disp}}(0)$ (Eqs. (3.10)–(3.15)) with $P$-wave $\Gamma_\rho(s)$ damped so that $\frac{1}{\pi}\int_{4M_\pi^2}^\infty \operatorname{Im}P_\rho^{\mathrm{disp}}(x)\,\mathrm{d}x = 1$ preserves exact UV cancellation of $\widehat c_\gamma(m_a)$ and exact $s=0$ normalization, with zero double counting across channels. A full WZW + vector-exchange $2\pi$ double-spectral upgrade with the `Omnes:1958hv` function is deferred as a Stage-2 sensitivity check contingent on the $\eta/\eta'$ pole-residue validation.
- **Low-energy isoscalar ($\omega, \phi$) and mixed $\rho I$ VVP:** Use narrow $\omega, \phi$ poles for $2m_e < m_a \lesssim 0.75\,\mathrm{GeV}$, and `Messerli:2025rnv`'s dispersively improved Breit--Wigner $P_{\omega,\phi}^{\mathrm{disp}}(s)/P_{\omega,\phi}^{\mathrm{disp}}(0)$ across $M_\omega \lesssim m_a \le 1\,\mathrm{GeV}$ using physical partial widths ($\omega \to 3\pi/\rho\pi, \pi^0\gamma$; $\phi \to K^+K^-, K_S K_L, \rho\pi$). This regulates the $\omega$ pole crossing inside the loop without requiring a full $3\pi$ Khuri--Treiman grid. The mixed $\rho I$ VVP term pairs $P_\rho^{\mathrm{disp}}$ on the $\rho$ leg with narrow or dressed $W_I$ on the isoscalar leg, avoiding double counting identically.
- **High-energy ALP-specific asymptotics and $c,b$ thresholds:** Combine [alp-hard-current-ope.md](alp-hard-current-ope.md) with the LO ChPT vacuum-to-ALP axial-current matrix element $\langle 0|\bar q_f \gamma_\sigma \gamma_5 q_f|a(p)\rangle$ decomposed into isovector ($I=1$), octet ($8$), and flavor-singlet ($0$) channels ([alp-axial-asymptotic-tff.md](alp-axial-asymptotic-tff.md)). Apply 2-loop QCD singlet RG evolution (`Bali:2021qem`) with $N_f = 3 \to 4 \to 5$ thresholds at $m_c, m_b$ to the singlet piece only. For a hadronic-scale gluophilic ALP ($c_c(\mu_{\mathrm{had}}) = c_b(\mu_{\mathrm{had}}) = 0$), there is no $\mathcal{O}(\alpha_s^0)$ heavy-quark triangle contribution; $\mathcal{O}(\alpha_s^2)$ heavy-flavor corrections above $4m_c^2$ are parametrically sub-percent in the $1/s_m$-weighted loop integral, while an optional heavy-quark triangle hook is kept in the source-linear API.
- **Dispersion-analytic matching (`Messerli:2025rnv` Eq. (4.7)) and $s_m$ analyticity bound:** Add the unnormalized massive asymptotic spectral form $F_a^{\mathrm{asym}}(s_1, s_2)$ of `Messerli:2025rnv` Eq. (4.7) with ALP-specific $\bar F_{\mathrm{asym}}^a(m_a; \mu)$. Because $F_a^{\mathrm{asym}}(s_1, s_2) = \mathcal{O}(s_1 s_2)$ near the origin, it preserves $F_{a\gamma\gamma}(0,0)$ identically while restoring the QCD $1/Q^2$ symmetric OPE. Keeping $C_0(m_\ell^2, m_\ell^2, m_a^2, v_x^+, m_\ell^2, v_x^+)$ in `Messerli:2025rnv` Eq. (4.11) strictly real (no spurious asymptotic imaginary cut) requires $4 s_{\mathrm{thr}}(s_m, m_a) > m_a^2$, i.e. $s_m > \frac{5}{4} m_a^2$ ($s_m > 1.25\,\mathrm{GeV}^2$ at $m_a = 1.0\,\mathrm{GeV}$). Therefore the uniform $m_a \le 1.0\,\mathrm{GeV}$ scan uses $s_m = 1.5(2)\,\mathrm{GeV}^2$ or $1.6(3)\,\mathrm{GeV}^2$ with an explicit runtime guard $s_m > 1.25\,m_a^2$ (while retaining `Messerli:2025rnv`'s $1.4(4)$ and $1.5(3)\,\mathrm{GeV}^2$ on the $\eta$ and $\eta'$ benchmarks).

# Completion status and verified results (2026-12-20)

All six steps of the `alps_Bfield` doubly virtual TFF and dilepton-loop program are **complete and verified** with deterministic scripts, passing unit tests, and paired atomic memory records:

| Step | Scope | Script & tests | Paired memory record(s) | Status |
|---|---|---|---|---|
| 1 | Scoping, conventions, and literature intake (`Kampf:2011ty`, `Messerli:2025rnv`) | — | [Kampf:2011ty/INDEX.md](../../extracts/Kampf:2011ty/INDEX.md), [Messerli:2025rnv/INDEX.md](../../extracts/Messerli:2025rnv/INDEX.md) | **Done** |
| 2 | Finalized technical plan for `alps_Bfield` | — | [alp-gluophilic-tff-branch-plan.md](alp-gluophilic-tff-branch-plan.md) | **Done** |
| 3 & 3b | Symbolic `Kampf:2011ty` mapping, $U(3)$ chiral-EOM fix, $C_{\mathrm{UV}}\equiv 0$, partial fractions | [`derive_alp_kampf_tff_mapping.py`](../../../scripts/derive_alp_kampf_tff_mapping.py) (11/11 tests pass) | [alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md) | **Done** |
| 4 | LO $U(3)$ axial-current matrix elements, 2-loop singlet RG ($N_f=3\to 4\to 5$), `Messerli:2025rnv` Eq. (4.7) | [`derive_alp_axial_asymptotics.py`](../../../scripts/derive_alp_axial_asymptotics.py) (5/5 tests pass) | [alp-axial-asymptotic-tff.md](alp-axial-asymptotic-tff.md) | **Done** |
| 5 | Deterministic source-linear doubly virtual TFF library, dispersive $\rho,\omega,\phi$, Prescription A/B, `SpectralDecomposition` export, OZI bounds | [`alp_doubly_virtual_tff_library.py`](../../../scripts/alp_doubly_virtual_tff_library.py) (8/8 tests pass, $0.3\,\mathrm{s}$) | [alp-doubly-virtual-tff-library.md](alp-doubly-virtual-tff-library.md) | **Done** |
| 6 | Unnormalized Passarino--Veltman $a\to\ell^+\ell^-$ loop engine, `Messerli:2025rnv` Table 1 & 2 validation, gluophilic widths & uncertainty budgets | [`alp_lepton_pair_loop.py`](../../../scripts/alp_lepton_pair_loop.py) (8/8 tests pass, $\sim 20\,\mathrm{s}$) | [alp-gluophilic-lepton-pair-loop.md](alp-gluophilic-lepton-pair-loop.md) | **Done** |

## Verified benchmark and uncertainty highlights

1. **Reference choice (Step 3b).** For $c_3=d_2=0$, the [mapping](alp-kampf-tff-mapping.md) gives $0.2776$, $0.2689$ and $0.2739\,\mathrm{GeV}^{-1}$ for the split-vector $\pi^0,\eta,\eta'$ pole normalizations. The [coupling variation](u3-vvp-coupling-pole-sensitivity.md) keeps the octet matching fixed.
2. **Matching prescription & $s_m$ analyticity bound (Steps 4–5):** **Prescription A** ($V'$ softening of surviving single-propagator terms $A_i^{U(3)}[W_i(s_1) + W_i(s_2)] \to A_i^{U(3)}[W_i(s_1)\hat P_{V'}(s_2) + \hat P_{V'}(s_1)W_i(s_2)]$, $M_{V'} = 1.45\,\mathrm{GeV}$) is the primary baseline, with **Prescription B** (unsoftened $A_i^{U(3)}$, shifted $\bar F_{\mathrm{asym}}^{\mathrm{match}} = \bar F_{\mathrm{asym}}^a - 6\sum_i R_i^{\mathrm{eff}} A_i^{U(3)}$, and SymPy-derived $K_\ell^{\mathrm{single}}(x)$) implemented as a switchable systematic. The runtime analyticity guard enforces $s_m > \frac{5}{4}m_a^2$ (default $s_m = 1.5\,\mathrm{GeV}^2$, varied over $[1.3, 1.9]\,\mathrm{GeV}^2$). This condition leaves the singly virtual normalization unmatched and allows overlap with the resonance region.
3. **`Messerli:2025rnv` Table 1 & Table 2 comparisons (Step 6):**
   - All five modes and all three columns (massless Eq. (4.8), massive Eq. (4.11), and $\mathcal{O}(M_P^8)$ Eq. (4.14)) of `Messerli:2025rnv` Table 1 are reproduced to $0.0000\text{--}0.0001$ ($\le 10^{-4}$ absolute / $<10^{-3}$ relative).
   - The [pole comparison](alp-gluophilic-lepton-pair-loop.md) uses narrow isoscalars. The $\eta'$ muon real part is $2.0$ reference errors low in Hypothesis 2. The $\eta$ masses differ.
4. **Purely gluophilic $a\to e^+e^-, \mu^+\mu^-$ benchmarks and zero crossing (Step 6):**
   - Evaluated across $2m_e < m_a \le 1.0\,\mathrm{GeV}$ ($c_G = 1$, $c_q^{AP}=c_\gamma=c_\ell=0$ at $\mu_{\mathrm{had}}$, $f_a = 1\,\mathrm{TeV}$). At the two upper mass points, hadronic intermediate states ($\pi^+\pi^-\gamma$, $3\pi\gamma$) reduce $|\operatorname{Im}\mathcal{M}_{\mathrm{red},\ell}|$ below $|\operatorname{Im}_{\gamma\gamma}\mathcal{M}_{\mathrm{red},\ell}|$ by $8.1\%$ at $0.85\,\mathrm{GeV}$ and $24.8\%$ at $1.00\,\mathrm{GeV}$. At $0.65\,\mathrm{GeV}$ the magnitude increases. The $3\pi\gamma$ continuum is absent below $0.75\,\mathrm{GeV}$.
   - At the exact $F_{a\gamma\gamma}(0,0) = 0$ zero crossing ($m_a^* \simeq 0.63\,\mathrm{GeV}$), the two-real-photon discontinuity vanishes while the unnormalized off-shell loop and its $\pi^+\pi^-\gamma$ absorptive part remain smooth, finite, and nonzero ($\Gamma(a\to e^+e^-) = 2.74\times 10^{-25}\,\mathrm{GeV}$, $\Gamma(a\to\mu^+\mu^-) = 2.35\times 10^{-21}\,\mathrm{GeV}$).
   - At $0.85$ and $1.00\,\mathrm{GeV}$ the alternative OZI variations give $16$–$20\%$ ($\eta$) and $62$–$79\%$ ($\eta'$). The [partial budgets](alp-gluophilic-lepton-pair-loop.md) keep the LO mixing and single-trace couplings fixed.
5. **`pyCollier` backend status and adapter hook:** `scripts/alp_lepton_pair_loop.py` routes all scalar one-loop calls through the abstract `PassarinoVeltmanBackend` interface, defaulting to `AnalyticPVBackend` (cancellation-free $\bar B_0$, Vieta-stabilized causal $-i0$ analytic dilogarithm $C_0$, and automatic `mpmath` fallback verified against Feynman quadrature and `Messerli:2025rnv` Tables 1–2). `PyCollierPVBackend` is implemented as a lazy-imported adapter hook in the identical cyclic convention; installing `pyCollier` in the current `.venv` is blocked only by upstream packaging (`pyCollier<=0.3.3` currently pins `numpy<2` and fetches COLLIER from HepForge).

## 4. Loop momentum integration (`Messerli:2025rnv` Passarino--Veltman method)

Because every low-energy contribution is in narrow or dispersive propagator form, the unnormalized loop coefficient $g_\ell|_{\mathrm{TFF}}$ evaluates directly via `Messerli:2025rnv`'s Passarino--Veltman integral kernel $K_\ell^{\mathrm{disp}}(x,y)$ ([loop-evaluation-and-contour-control.md](../../extracts/Messerli:2025rnv/loop-evaluation-and-contour-control.md), Eqs. (2.12)–(2.14), (3.9), (3.15)), plus a closed-form Passarino--Veltman integral $K_\ell^{\mathrm{single}}(x)$ if any single-propagator $Z_a$ term survives WP1, and the unnormalized massive asymptotic integral of Eqs. (4.11)–(4.13) (cross-checked against the analytical $m_\ell = 0$ expansion Eq. (4.14) to control small-$m_e$/small-$m_a$ cancellations). The causal $+i\epsilon$ prescription inside $B_0, C_0$ automatically generates both the real part and all open absorptive cuts ($\gamma\gamma$, $\pi^+\pi^-\gamma$, $\omega\gamma$, $4\pi$) without manual Wick-rotation pole-crossing subtractions.

# Work packages for `coder`

## Work Package 1: Symbolic `Kampf:2011ty` mapping, short-distance audit, and low-energy TFF construction

- **Inputs:** [appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md), [neutral-meson-generators.md](../../extracts/Alda:2026nrd/neutral-meson-generators.md), [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md), [conventions-and-odd-basis.md](../../extracts/Kampf:2011ty/conventions-and-odd-basis.md), [short-distance-constraints-and-couplings.md](../../extracts/Kampf:2011ty/short-distance-constraints-and-couplings.md), [pion-transition-form-factor.md](../../extracts/Kampf:2011ty/pion-transition-form-factor.md), [anomalous-rcht-bases-and-double-trace.md](../../extracts/Roig:2013baa/anomalous-rcht-bases-and-double-trace.md), [doubly-virtual-tff-decomposition.md](../../extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md).
- **Tasks:**
  1. Write a deterministic SymPy derivation script under `scripts/` that contracts `Kampf:2011ty`'s explicit canonical-convention operators ($\mathcal{O}_{12,14,16,17}^V$, $\mathcal{O}_{2,3}^{VV}$, $\mathcal{O}_3^{PV}$, $\mathcal{O}^{VVP}$, plus optional double-trace $\mathcal{O}_{13}^V, \mathcal{O}_1^{VV}, d_{m0}$) and explicit $a\to P\to V\gamma^*, VV$ tree diagrams for independent diagonal no-mixing ALP sources $(U_a, Y_a, \widehat c_\gamma)$, and exhibits the exact dictionary to $(c_i, d_i)$ in [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md).
  2. Insert `Kampf:2011ty` Eq. (35) (keeping $\delta_{\mathrm{BL}}, \delta_A, \kappa_{13}^V, \kappa_1^{VV}, d_{m0}$ and universal vs split $R_i$ symbolic) and perform exact partial-fraction decomposition of $F_{a\gamma^*\gamma^*}(s_1, s_2)$ into: (a) constant UV residual, (b) single-propagator terms $W_i(s_1) + W_i(s_2)$ (isolating any surviving $Z_a$-dependent piece), and (c) double-propagator terms $W_i(s_1) W_j(s_2)$ (covering $\rho\rho$, $\omega\omega$, $\phi\phi$, and mixed $\rho I$).
  3. Implement the dispersively improved Breit--Wigner propagators $P_\rho^{\mathrm{disp}}(s)$ and $P_{\omega,\phi}^{\mathrm{disp}}(s)$ (`Messerli:2025rnv` Eqs. (3.10)–(3.15)) and construct the low-energy TFF evaluator $F_a^{\mathrm{low}}(s_1, s_2)$ across $2m_e < m_a \le 1\,\mathrm{GeV}$ with switchable variants ($\delta_{\mathrm{BL}}=0$, $\delta_{\mathrm{BL}}=-0.055\pm 0.025$, LMD vector-only; narrow vs dressed $\omega,\phi$).
- **Required automated checks:**
  - Exact agreement with [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md) at $Z_a = 0$, $\kappa_3^{PV}=\kappa^{VVP}=0$.
  - Exact reproduction of `Kampf:2011ty` Eqs. (43)–(45) on the chiral-limit $\pi^0$ pole (both VMD at $\delta_{\mathrm{BL}}=0$ and LMD at $\kappa_3^{PV}=0$).
  - Exact vanishing of the UV constant residual at $s_1, s_2 \to -\infty$ for $c_\gamma(\mu_{\mathrm{had}})=0$ and universal $R_i = F_V\operatorname{tr}(T_i Q)$, and explicit quantification of any nonzero residual when $R_i$ breaks $SU(3)$.
  - Bose symmetry $s_1 \leftrightarrow s_2$, electromagnetic Ward identities, spectral sum rule $\frac{1}{\pi}\int \operatorname{Im}P_V^{\mathrm{disp}}(x)\,\mathrm{d}x = 1$, and low-$m_a$ gluophilic check ($\widehat c_\gamma(0)\approx -1.92\,c_G$, $H_{\rho I}(0)=0$, $E_{\rho I}(0)\neq 0$).
  - Paired atomic memory record documenting the derivation and inputs.

## Work Package 2: ALP high-energy asymptotics, finite-$m_a$ matching, and UV cancellation

- **Inputs:** WP1 symbolic outputs, [alp-hard-current-ope.md](alp-hard-current-ope.md), [doubly-virtual-tff-decomposition.md](../../extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md), `Bali:2021qem` singlet RG extract, `Hoferichter:2018kwz` extract.
- **Tasks:**
  1. Write a deterministic SymPy derivation script deriving the LO ChPT vacuum-to-ALP axial-current matrix element $\langle 0|\bar q_f \gamma_\sigma \gamma_5 q_f|a(p)\rangle$ in `Alda:2026nrd`'s no-mixing basis, its isovector/octet/singlet split, and the source-linear asymptotic coefficient $\bar F_{\mathrm{asym}}^a(m_a; \mu)$.
  2. Implement 2-loop QCD singlet RG evolution with $N_f = 3 \to 4 \to 5$ flavor thresholds at $m_c, m_b$ (applied only to the $I=0$ singlet component; documenting the $\mathcal{O}(\alpha_s^2)$ suppression of heavy-quark triangles for $c_{c,b}(\mu_{\mathrm{had}})=0$ while providing an extensible hook for nonzero $c_{c,b}$).
  3. Implement the unnormalized massive asymptotic spectral TFF $F_a^{\mathrm{asym}}(s_1, s_2)$ of `Messerli:2025rnv` Eq. (4.7) (plus the massless limit Eq. (4.5) as a check) and assemble the dispersion-analytic matched TFF $F_{a\gamma^*\gamma^*} = F_a^{\mathrm{low}} + F_a^{\mathrm{eff}} + F_a^{\mathrm{asym}}$ without double counting the symmetric $1/Q^2$ OPE across all WP1 variants (including subtraction of any $-\delta_{\mathrm{BL}}$ or surviving $Z_a$ $1/Q^2$ tail if present).
  4. Audit complete UV softening of $\widehat c_\gamma(m_a)$ and verify the $\pi^0, \eta, \eta'$ pole-residue limits $\lim_{m_a\to m_P}(m_P^2 - m_a^2) F_{a\gamma^*\gamma^*}(s_1, s_2)$ at $(0,0)$, singly-virtual, and doubly-virtual spacelike points against `Hoferichter:2018kwz`, `Messerli:2025rnv` Eq. (3.2) and Eq. (4.2), and `Bali:2021qem` (using the $\eta, \eta'$ normalization discrepancy to bound OZI-suppressed $\kappa_{13}^V, \kappa_1^{VV}$).
- **Required automated checks:**
  - $\bar F_{\mathrm{asym}}^{\pi^0} = +2 f_\pi$ on the $\pi^0$ pole and exact reduction of Eq. (4.7) to Eq. (4.5) as $m_a \to 0$.
  - $F_a^{\mathrm{asym}}(0,0) = 0$ and $\mathcal{O}(s_1 s_2)$ small-virtuality scaling (exact preservation of $F_{a\gamma\gamma}(0,0)$).
  - Exact matching of $\lim_{Q^2\to\infty} Q^2 F_{a\gamma^*\gamma^*}(-Q^2,-Q^2) = \frac{1}{3}\bar F_{\mathrm{asym}}^a(m_a)$ with zero constant UV residual for $c_\gamma(\mu_{\mathrm{had}}) = 0$.
  - Paired atomic memory record documenting the derivation, thresholds, matching-scale variation $s_m \in [1.0, 2.0]\,\mathrm{GeV}^2$, and pole-residue benchmark results.

## Work Package 3 (Step 3b + Steps 5 and 6): $U(3)$ EOM choice, source-linear TFF library, and $a\to\ell^+\ell^-$ Passarino--Veltman loop

### Step 3b (reference singlet prescription)
- Update `scripts/derive_alp_kampf_tff_mapping.py` and [alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md) to use $\chi_-^{\mathrm{EOM}} = -2 i\nabla^\mu u_\mu = +2 i m_a^2 a U_a$ in the EOM-reduced vector operators $\mathcal{O}_{14}^V$ and $\mathcal{O}_2^{VV}$ while keeping physical $\chi_- = -i a Y_a$ in $i d_m\langle P\chi_-\rangle$ (and optional OZI double-trace operators).
- Add automated unit tests verifying: (a) $C_{\mathrm{UV}} \equiv 0$ and all chiral-limit $\pi^0$ tests unchanged; (b) exact vanishing of $\mathcal{O}(N_C Z_a/M_V^2)$ terms in $A_i$ and $B_{ij}$; (c) exact cancellation of $P$-exchange shifts at $(0,0)$ in the $m_a \to 0$ gluophilic limit ($\delta_{\mathrm{BL}} = \delta_A = 0, M_i = M_V$); and (d) positive, physically sized $F_{\eta\gamma\gamma}(0,0)$ and $F_{\eta'\gamma\gamma}(0,0)$ on the `Alda:2026nrd` pole residues.

### Step 5: Source-linear doubly virtual TFF library (under `scripts/`)
- Implement dispersively improved Breit--Wigner propagators $P_V^{\mathrm{disp}}(s)$ (`Messerli:2025rnv` Eqs. (3.10)–(3.15)):
  - $\rho$: $P$-wave $\Gamma_\rho(x)$ multiplied by the $L=1$ Blatt--Weisskopf factor $B_1(q(x), p_R) = [1+(q(M_\rho^2)/p_R)^2]/[1+(q(x)/p_R)^2]$ ($p_R \approx M_\rho$, varied $0.4\text{--}1.2\,\mathrm{GeV}$) so $\operatorname{Im}P_\rho(x) \sim x^{-2}$ and $\frac{1}{\pi}\int_{4M_\pi^2}^\infty \operatorname{Im}P_\rho(x)\,\mathrm{d}x = 1$ converges rapidly.
  - $\omega$: narrow pole below $M_\omega$, and dressed $P_\omega^{\mathrm{disp}}(s)$ up to $m_a \le 1.0\,\mathrm{GeV}$ using the physical $3\pi$ threshold $s_{\mathrm{thr}} = 9 M_\pi^2$ (not $(M_\rho+M_\pi)^2 > M_\omega^2$) with damped $3\pi$ phase space normalized to $\Gamma_{\omega\to 3\pi}(M_\omega^2)$.
  - $\phi$: narrow pole (plus optional `Messerli:2025rnv` Sec. 3.2 $K^+K^-, K_S K_L, \rho\pi$ dressed check).
- Assemble the source-linear TFF provider $F_{a\gamma^*\gamma^*}(s_1, s_2; m_a, c_G, c_q, c_\gamma)$ (plus a gluophilic convenience entry point) combining the $U(3)$-consistent WP1 low-energy terms and WP2's `Messerli:2025rnv` Eq. (4.7) massive asymptotic tail (enforcing the runtime guard $s_m > 1.25\,m_a^2$, default $s_m = 1.5(2)\,\mathrm{GeV}^2$ or $1.6(3)\,\mathrm{GeV}^2$), with switchable variants: Prescription A ($M_{V'} = 1.45\,\mathrm{GeV}$, primary) vs Prescription B (unsoftened $A_i$ + $\bar F_{\mathrm{asym}}^{\mathrm{match}}$), $\delta_{\mathrm{BL}}=0$ vs $-0.055(25)$ vs LMD vector-only, and narrow vs dressed $\omega,\phi$.
- Run the $\pi^0, \eta, \eta'$ pole-residue benchmark suite at $(0,0)$, singly-virtual, and doubly-virtual spacelike points against `Hoferichter:2018kwz` and `Messerli:2025rnv` Eqs. (3.2), (4.2), bounding OZI-suppressed $(\kappa_{13}^V, \kappa_1^{VV})$.

### Step 6: Unnormalized Passarino--Veltman $a\to\ell^+\ell^-$ loop engine (under `scripts/`)
- Implement the cancellation-free $\bar B_0(x, m_\ell)$ form and high-precision (`mpmath` 30–50 digits) causal $+i\epsilon$ analytic dilogarithm $C_0$ for `Messerli:2025rnv`'s integral kernel $K_\ell^{\mathrm{disp}}(x, y)$ (Eqs. (2.12)–(2.14), (3.9), (3.15)), using $\tan\theta$ resonance peak mapping for dressed $\rho,\omega,\phi$ spectral integrals.
- Derive and implement the closed-form single-propagator integral kernel $K_\ell^{\mathrm{single}}(x)$ in SymPy for Prescription B, verified numerically against $\lim_{y\to\infty} K_\ell^{\mathrm{disp}}(x, y)$.
- Implement `Messerli:2025rnv`'s unnormalized massive asymptotic loop Eqs. (4.11)–(4.13) ($x = \sin t$, $v = 2 s_m/u$, cancelling $F_{P\gamma\gamma}$ analytically before integration) with smooth handoff to massless Eq. (4.8) + Eq. (4.14) $\mathcal{O}(m_a^2/s_m)$ shift for $m_a^2/s_m < 0.02$.
- Validate by reproducing `Messerli:2025rnv` Table 1 and Table 2 benchmarks to $<10^{-4}$ relative accuracy, verifying exact two-real-photon discontinuity below $2 M_\pi$, smooth threshold openings at $2 M_\pi$ and $M_\omega$, UV convergence, and $m_\ell \ln(m_\ell^2/m_a^2)$ helicity scaling; then generate purely gluophilic $a\to e^+e^-, \mu^+\mu^-$ amplitudes, widths, and separated uncertainty budgets across $2m_e < m_a \le 1.0\,\mathrm{GeV}$.

# Next follow-up steps

1. **NLO $U(3)$ ChPT singlet normalization ($F_0/f_\pi$, two-angle $\eta\text{--}\eta'$ mixing, and OZI uncertainty reduction):** Replace the LO $U(3)$ mass/kinetic matrix ($F_8 = F_0 = f_\pi$, $m_\eta^{\mathrm{LO}} = 494\,\mathrm{MeV}$) with the NLO $U(3)$ mixing parameters ($F_8, F_0, \theta_8, \theta_0$) to study the pole positions and residues jointly with the odd-parity coupling variation.
2. **Optional UV-scale RG-evolved gluophilic inputs ($c_G(\Lambda_{\mathrm{UV}}) \neq 0$) and coherent local $c_\ell(\mu_{\mathrm{had}})$ interference:** Connect the source-linear TFF/loop provider to RG-evolved hadronic-scale couplings $(c_G, c_q^{AP}, c_\ell)(\mu_{\mathrm{had}})$ (`Bauer:2020jbp`) and combine $\left.g_\ell\right|_{\mathrm{TFF}}$ coherently with $\left.g_\ell\right|_{\mathrm{local}}$ ([alp-unnormalized-lepton-loop.md](alp-unnormalized-lepton-loop.md)).
3. **Optional `pyCollier` backend cross-check:** Run `PyCollierPVBackend` in a dedicated `numpy<2` environment with COLLIER installed to cross-check `AnalyticPVBackend` across the full $(m_a, m_\ell)$ benchmark grid.
4. **Promotion into `alpaca_chiral/` (once approved):** Integrate the validated source-linear TFF and Passarino--Veltman dilepton-loop modules into the production package `alpaca_chiral/` with public API documentation and regression tests.
