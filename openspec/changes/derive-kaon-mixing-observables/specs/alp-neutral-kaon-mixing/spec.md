# Spec Delta

## Purpose

Defines the first-principles $U(3)$ chiral perturbation theory determination of NLO pseudoscalar decay constants and ALP contributions to neutral-kaon mixing amplitudes ($M_{12}$, $\Gamma_{12}$) and observables ($\Delta m_K$, $\epsilon_K$) through one-loop NLO at general ALP mass $m_a$, with strict chiral-order consistency, critical assessment of `MartinCamalich:2020dfe`, and literature-backed NLO low-energy constant inputs.

## ADDED Requirements

### Requirement: Coupling dictionary and neutral-kaon phase convention
The records SHALL establish an explicit conversion between the flavor couplings $(c_q^A, c_q^V, c_q^S, c_q^P, c_G)$ and decay constants $(f, f_\pi, f_{K^0})$ of `Alda:2026nrd` and the inverse flavor scales $(F_{ds}^A, F_{ds}^V)$ and $f_K^{\text{MC}} = \sqrt{2}f_{K^\pm}$ of `MartinCamalich:2020dfe`, and SHALL reconcile the $CP|K^0\rangle$ phase convention with `ParticleDataGroup:2024cfk`.

#### Scenario: Mapping between `Alda:2026nrd` and `MartinCamalich:2020dfe` couplings
- **WHEN** the off-diagonal $(d,s)$ couplings and decay-constant normalizations are translated between `Alda:2026nrd` and `MartinCamalich:2020dfe`
- **THEN** $\frac{(c_q^{AP})_{ds}}{f_a} = \frac{1}{F_{ds}^A}$, $\frac{(c_q^{VS})_{ds}}{f_a} = \frac{1}{F_{ds}^V}$, and $f_K^{\text{MC}} = \sqrt{2}f_{K^\pm}$ are verified symbolically, while the singlet coupling $c_G$ drops out of $\Delta S=2$ transitions at $\mathcal{O}(1/f_a^2)$

#### Scenario: Reconciliation of $CP|K^0\rangle$ conventions
- **GIVEN** $CP|K^0\rangle = -|\bar K^0\rangle$ in `MartinCamalich:2020dfe` versus the state superposition in `ParticleDataGroup:2024cfk`
- **WHEN** $|\bar K^0\rangle$ is rephased between the two conventions
- **THEN** the off-diagonal elements $M_{12}$ and $\Gamma_{12}$ reverse sign consistently; transform the CP phase, $p$, $q$ and both decay amplitudes as well, and verify invariance of $\Delta m_K = m_L - m_S$ from ordered eigenvalues and of the physical isospin-zero two-pion decay-amplitude ratio. Distinguish this ratio from the convention-dependent parameter formed from $p$ and $q$ and state the direct-CP assumptions.

### Requirement: Chiral field-redefinition invariance at second order in $1/f_a$
The $\Delta S=2$ mixing amplitude $M_{12} - \frac{i}{2}\Gamma_{12}$ at general ALP mass $m_a$ SHALL depend on quark-level ALP couplings exclusively through the basis-invariant combinations $(c_q^{AP})_{ds} = (c_q^A - c_q^P)_{ds}$ and $(c_q^{VS})_{ds} = (c_q^V - c_q^S)_{ds}$ when the nonlinear quark-mass spurion $\chi(a)$ is expanded consistently through $\mathcal{O}(a^2/f_a^2)$.

#### Scenario: Invariance under axial and vector quark redefinitions at $m_a \neq 0$
- **WHEN** the shifts $(c_q^A, c_q^P) \to (c_q^A + \kappa, c_q^P + \kappa)$ and $(c_q^V, c_q^S) \to (c_q^V + \delta, c_q^S + \delta)$ are applied at $\mathcal{O}(1/f_a^2)$ with $m_a \neq 0$
- **THEN** the on-shell $K^0 \leftrightarrow \bar K^0$ amplitude at LO and one-loop NLO is unchanged and depends only on $(c_q^{AP})_{ds}$ and $(c_q^{VS})_{ds}$

#### Scenario: Absence of parity-odd interference between $(c_q^{AP})_{ds}$ and $(c_q^{VS})_{ds}$
- **GIVEN** strong dynamics with no CP-violating QCD $\bar\theta$ background
- **WHEN** both $(c_q^{AP})_{ds}$ and $(c_q^{VS})_{ds}$ are non-zero
- **THEN** the cross term proportional to $(c_q^{AP})_{ds}(c_q^{VS})_{ds}$ in $M_{12} - \frac{i}{2}\Gamma_{12}$ vanishes identically

### Requirement: NLO kaon and pion decay constants and chiral-order consistency
Using $u = \exp(i\Phi/(2f))$ with LO constant $f$, the records and scripts SHALL derive the NLO decay constants $f_{\pi^\pm}, f_{K^\pm}, f_{K^0}$ and $f_{K^0}/f_\pi$ in Goldstone-only $U(3)$ ChPT from $\mathcal{L}^{(0)} + \mathcal{L}^{(1)} + \mathcal{L}^{(2)}$ following `Gasser:1983yg`, `Gasser:1984gg`, and `Kaiser:1998ds`, using $f$ at LO and $f_\pi, f_{K^0}$ at NLO consistently.

#### Scenario: Singlet contributions to axial currents
- **WHEN** the three specified off-diagonal pion and kaon current matrix elements are projected at tree level with a diagonal quark-mass matrix and vanishing flavour-changing background sources
- **THEN** $L_{18}$ and $\Lambda_1$ do not contribute to those matrix elements, while the full $U(3)$ singlet meson and axial source remain in the theory and these constants can contribute to neutral-current matrix elements; neutral mixing is retained in the loops

#### Scenario: Renormalization and `Gasser:1984gg` $SU(3)$ octet limit of $f_\pi$ and $f_{K^0}$
- **WHEN** $f_{\pi^\pm}, f_{K^\pm}, f_{K^0}$ are computed at one loop in $U(3)$ ChPT from the axial-vector source current and wave-function residues
- **THEN** all $\lambda(\mu)$ UV poles and $\mu$ dependence cancel identically against $L_4^r(\mu), L_5^r(\mu)$ for arbitrary $m_u, m_d, m_s, m_0^2$, and decoupling $\eta'$ ($\theta_P \to 0$) in the isospin limit reproduces $f_\pi/f$, $f_{K^0}/f$, and $f_{K^0}/f_\pi$ of `Gasser:1984gg` identically

#### Scenario: Order-consistent decay constants in LO versus NLO mixing
- **WHEN** neutral-kaon mixing amplitudes and observables are evaluated at LO and at NLO
- **THEN** the LO calculation uses $f_{K^0}^{\text{LO}} = f_\pi^{\text{LO}} = f$ with zero $SU(3)$-breaking $f_{K^0} - f_\pi$ shift, while the NLO calculation eliminates $f$ via NLO $f_\pi$ and retains the NLO $f_{K^0}/f_\pi$ correction strictly to first NLO order

### Requirement: Leading-order chiral contribution at general ALP mass
From the LO $U(3)$ chiral Lagrangian $\mathcal{L}^{(0)}$ with $u = \exp(i\Phi/(2f))$, the records and scripts SHALL derive the $\mathcal{O}(1/f_a^2)$ neutral-kaon mixing amplitude for general $m_a \neq m_K$ using strictly the LO decay constant $f$ and LO meson masses, establishing tree-level $s$-channel ALP exchange for $(c_q^{AP})_{ds}$ and an exact tree-level zero for $(c_q^{VS})_{ds}$.

#### Scenario: Axial-pseudoscalar LO exchange with LO decay constant $f$
- **WHEN** $M_{12}$ and $\Gamma_{12}$ are evaluated from $\mathcal{L}^{(0)}$ for $m_a \neq m_K$
- **THEN** $M_{12}^{\text{LO}} = \frac{f^2 m_{K^0,\text{LO}}^3}{m_{K^0,\text{LO}}^2 - m_a^2}\frac{[(c_q^{AP})_{ds}]^2}{f_a^2}$ and $\Gamma_{12}^{\text{LO}} = 0$ are obtained from both direct $s$-channel exchange and the invariant LSZ source $\mathcal{C}_{K^0}^{\text{pole}}$ without NLO $f_{K^0}$ substitution

#### Scenario: Vanishing LO vector-scalar amplitude
- **WHEN** $(c_q^{AP})_{ds} = 0$ and $(c_q^{VS})_{ds} \neq 0$ at LO
- **THEN** both the $a K^0$ bilinear and any $\mathcal{O}(a^0/f_a^2)$ contact $(\bar K^0)^2$ vertex vanish, giving $M_{12}^{\text{LO}} = \Gamma_{12}^{\text{LO}} = 0$

### Requirement: Local NLO operator projections and NLO decay-constant substitution
From the Goldstone-only $U(3)$ operators $\mathcal{L}^{(1)} + \mathcal{L}^{(2)}$ and 1PR Goldstone self-energies, the records SHALL determine which renormalized constants $L_i^r(\mu)$ enter $(d,s)$ kaon mixing and SHALL express the NLO 1PR amplitude consistently using the derived NLO decay constants $(f_\pi, f_{K^0})$ and NLO meson masses without uncontrolled higher-order cross terms.

#### Scenario: Selection of $(d,s)$ local NLO constants
- **WHEN** the local NLO quadratic and $a\Phi$ terms are projected onto the $(d,s)$ neutral-kaon sector
- **THEN** only $L_4^r(\mu), L_5^r(\mu), L_6^r(\mu), L_8^r(\mu)$ contribute at tree NLO, whereas the singlet and topological constants $L_7, L_{18}, L_{25}, \Lambda_1, \Lambda_2$ vanish identically at tree level

#### Scenario: Strict-NLO $(f_\pi, m_K)$ parameterization and PCAC identity
- **WHEN** bare $(f, 2B_0 m_q)$ in the local NLO plus 1PR Goldstone-loop amplitude are traded for NLO $(f_\pi, m_K, m_\pi)$
- **THEN** $L_4^r(\mu), L_6^r(\mu), L_8^r(\mu)$ cancel out while $L_5^r(\mu)$ and chiral logarithms enter explicitly through the linear NLO expansion of $(f_{K^0}/f_\pi)^2$, matching the PCAC relation $\mathcal{C}_{K^0,\text{1PR}} \propto f_{K^0} m_{K^0}^2$ up to truncated NNLO terms

### Requirement: One-loop ALP–meson amplitudes and $\mathcal{O}(p^4/f_a^2)$ renormalization
The records and scripts SHALL evaluate the 1PI one-loop $(a, P)$ and tadpole diagrams for $P \in \{\pi^0, \eta, \eta', K^0, \bar K^0, \pi^\pm, K^\pm\}$ in Goldstone-only $U(3)$ ChPT at general $m_a$, and SHALL construct the complete basis-invariant $U(3)$ $a$-free $\mathcal{O}(p^4/f_a^2)$ matching counterterm basis so that UV poles (including $m_a$-dependence checks) and $\mu$ dependence cancel identically.

#### Scenario: Cancellation of UV divergences, $m_a^2$ poles, and scale $\mu$ dependence
- **WHEN** the 1PR and 1PI one-loop amplitudes at symbolic $m_a$ are combined with the renormalized local NLO terms and $a$-free $\mathcal{O}(p^4/f_a^2)$ short-distance matching counterterms
- **THEN** apparent $m_a^2\lambda(\mu)$ and $m_a^4\lambda(\mu)$ poles cancel among the diagrams, all remaining $\frac{1}{d-4}$ poles cancel for arbitrary $m_q$ and $\theta_P$, and $M_{12} - \frac{i}{2}\Gamma_{12}$ is independent of $\mu$ at one-loop order

#### Scenario: Optical theorem and threshold closure for $\Gamma_{12}$
- **WHEN** $\Gamma_{12}$ is extracted from the imaginary part of the $(a, P)$ loop integrals as a function of $m_a$
- **THEN** $-2\Gamma_{12}$ for real couplings equals the sum of tree-level two-body widths $\Gamma(K_S \to P a) - \Gamma(K_L \to P a)$ below each threshold $m_a < m_{K^0} - m_P$, and vanishes identically when $m_a \ge m_{K^0} - m_{\pi^0}$

### Requirement: Critical assessment of MartinCamalich:2020dfe
The records and scripts SHALL perform a dedicated `sympy` audit of Sec. IV.A of `MartinCamalich:2020dfe` examining (i) its $a$-dependent spurion $s+ip$ versus $a$-free $\chi$ and $\mathbb{Z}_2$ / dynamical-ALP matching claims, (ii) the completeness and UV consistency of Eq. (25) (`eq:coupl:NLO`), and (iii) its field expansions and diagram selection in `eq:coupl:LO:expand` and `eq:coupl:NLO:expand`.

#### Scenario: Symbolic audit of Eq. (25) spurions, NLO operators, and field expansions
- **WHEN** `eq:coupl:LO` and Eq. (25) (`eq:coupl:NLO`) of `MartinCamalich:2020dfe` are expanded in `sympy` (testing both $a$-free $\chi$ and $\chi \to a\chi$) and compared against the untruncated `Alda:2026nrd` + `memory/nlo/` calculation
- **THEN** the audit script and record demonstrate why $a$-free $\Delta S=2$ counterterms arise only from quantizing $a$ in hard 1PI loops whereas $\chi \to a\chi$ leaves 1PI poles uncancelled, expose the contradiction in the stated $\chi \to -\chi$ symmetry and the omission of $a$-dependent $L_i$ and third $\mathcal{O}(\chi^2)$ trace invariants, and isolate the effect of $\sqrt{2}f \to f_K^{\text{MC}}$ substitutions and omitted vertices in `eq:coupl:LO:expand` and `eq:coupl:NLO:expand`

### Requirement: Observable evaluation for $\Delta m_K$ and $\epsilon_K$
The records and scripts SHALL compute the ALP contributions to $\Delta m_K$ and $\epsilon_K$ (and $C_{\epsilon_K}$) at LO and NLO from the renormalized amplitudes $M_{12}$ and $\Gamma_{12}$ following the phenomenological expressions of `MartinCamalich:2020dfe` and experimental inputs of `ParticleDataGroup:2024cfk`, using $f$ at LO, $f_\pi$ and $f_{K^0}$ at NLO, and flagging resonant breakdown near $m_a \approx m_K$.

#### Scenario: Real versus imaginary coupling phases across LO and NLO
- **WHEN** $(c_q^{AP})_{ds}$ and $(c_q^{VS})_{ds}$ are given arbitrary complex phases away from $m_a = m_K$
- **THEN** derive the contributions from the ordered eigenvalues and the isospin-zero two-pion decay ratio, and recover the approximate expressions of `MartinCamalich:2020dfe` only with their fixed CP and decay phases and stated weak-CP and direct-CP assumptions; derive the phase-dependent signs rather than assuming them invariant.

#### Scenario: Degenerate mass window $m_a \approx m_K$
- **WHEN** $m_a$ approaches $m_K$ within the validity check of the perturbative $1/(m_K^2 - m_a^2)$ expansion
- **THEN** the script flags breakdown of naive perturbation theory without finite-width propagator regularization or $3\times 3$ $(K_S, K_L, a)$ mixing diagonalization

### Requirement: Literature provenance for entering NLO low-energy constants
Once the analytical formulas fix the exact combinations of NLO LECs entering the decay constants and mixing observables, every referenced value, scale convention, or theoretical bound for $L_4^r(\mu), L_5^r(\mu), L_6^r(\mu), L_8^r(\mu)$ (including $SU(3)$ to $U(3)$ conversion) and for the $\mathcal{O}(p^4/f_a^2)$ matching counterterms SHALL be backed by INSPIRE-HEP entries in `bibliography.bib` and modular digests under `memory/extracts/`.

#### Scenario: Audit of LEC inputs used in numerical mixing predictions
- **WHEN** numerical predictions and uncertainties for $\Delta m_K$ and $\epsilon_K$ are evaluated
- **THEN** every strong LEC value has a cited extract specifying its renormalization scale $\mu$ and $SU(3)$/$U(3)$ convention, and the $\mathcal{O}(p^4/f_a^2)$ counterterms carry either cited literature estimates or an explicitly labeled dimensional-analysis uncertainty

The equality $f_K^{\text{MC}} = \sqrt{2}f_{K^0}$ holds in the strong isospin limit $m_u = m_d$ with electromagnetic effects omitted. At general quark masses the neutral-current matrix element uses $f_{K^0}$; at strict LO use $f$. Verify the charged conversion and the isospin-limit equality separately.
