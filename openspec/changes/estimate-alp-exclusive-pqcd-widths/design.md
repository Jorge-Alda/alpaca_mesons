# Design

## Context

The repository has LO and finite-mixing ChPT amplitudes for $a\to 3P$, $a\to\gamma PP$, $a\to VPP$, $a\to 4P$, baryons and lepton pairs (`memory/alp/`), with documented selection rules and flavour tensor structures in the conventions of Alda:2026nrd. No pQCD record exists and `bibliography.bib` has no Lepage–Brodsky entries. See proposal.md for motivation.

Dimensional analysis done while planning (to be re-derived in a script): with $c/f_a$ the ALP coupling (mass dimension $-1$), $N$ valence constituents in total and $n$ hadrons, $\mathcal{M}$ has dimension $3-n$, which gives $\mathcal{M}\sim (c/f_a)\,m_a^{4-N}\prod_i f_{H_i}$ with $[f_{H_i}]=N_i-1$ ($N_i$ the valence number of $H_i$; $\sum_i(N_i-1)=N-n$). Massless $n$-body phase space $\sim m_a^{2n-4}$ then gives $\Gamma\sim m_a^{3-2N+2n}$; for $n$ mesons, $N=2n$ and $\Gamma\sim m_a^{3-2n}$.

## Goals / Non-Goals

**Goals:**
- A channel-independent recipe: given a final state and the ChPT amplitude, produce a pQCD amplitude, width and uncertainty.
- Flavour and symmetry structure taken from ChPT; dynamics (momentum dependence, normalization) taken from pQCD.
- Explicit validity region and a way to flag when the method must not be used.

**Non-Goals:**
- Resumming Sudakov or endpoint logarithms, NLO hard-scattering amplitudes, or higher-twist distribution amplitudes beyond an uncertainty estimate.
- Modifying ChPT/resonance amplitudes, the LaTeX draft, or the $m_a<$ few GeV region.
- Resonance-dominated or data-driven extrapolations (tracked in `alp-0m9.2`–`alp-0m9.4`).

## Decisions

1. **Collinear factorization as the primary estimator.** $\mathcal{M}=\int\prod_i dx\,\phi_{H_i}(x)\,T_H$. Alternative: scaling law alone, normalized at a matching mass. Chosen because $T_H$ gives momentum dependence, polarization structure and the flavour weights; the scaling law is kept as a fallback (and as a check) for channels with no computable $T_H$, e.g. baryons without a known distribution amplitude.
2. **Symmetry content from ChPT via flavour projection.** The allowed set of channels is derived by writing both amplitudes as $\sum_k C_k\,\mathcal{F}_k$ over the same flavour invariants (traces over the ALP source matrices and meson matrices) and requiring that the pQCD side lies in the span of the ChPT invariants. Alternative: impose selection rules by hand per channel. Rejected as error-prone and not reusable.
3. **Partonic interactions and invariant couplings.** The ALP–quark and ALP–gluon interactions follow Alda:2026nrd. Only the field-redefinition invariants $c_{GA}$, $c_q^{AP}$ and $c_q^{VS}$ may appear in the amplitude (definitions in `memory/alp/shared/alp-general-chiral-redefinition-invariants.md` and `memory/alp/baryon/finite-mixing-baryon-couplings.md`). Which of the three is leading power in each channel is decided in task 2.2 from helicity counting, not assumed. Alternative: compute with the unreduced couplings and combine at the end. Rejected because invariance then becomes a post hoc check instead of a construction rule.
4. **Helicity rule as a gate.** $\sum_i\lambda_i=0$ is imposed on the leading-power amplitude; helicity-violating terms are estimated only as $\mathcal{O}(\Lambda_{\rm QCD}^2/m_a^2)$-type corrections in the uncertainty, never as central values.
5. **Matching on the amplitude, with the width as a check.** Matching amplitudes preserves the interference and Dalitz structure; matching widths is the fallback for channels where only $\Gamma$ is known. The matching mass range is chosen from where both descriptions are within their own uncertainty bands, not fixed in advance.
6. **Validation by duality.** At large $m_a$ the exclusive sum must stay below $\Gamma(a\to q\bar q,\,q\bar q g,\,gg)$ (computed in the same conventions). An exclusive sum above it invalidates the estimate.
7. **Notation.** Reuse Alda:2026nrd symbols ($a$, $c_{GA}$, $c_q^{AP}$, $c_q^{VS}$, $\phi_H$, $f_H$, $T_H$). Any new symbol for a reduced scaling function or matching factor requires user approval before it enters a record.

## Risks / Trade-offs

- [Endpoint divergences in $T_H$ for multi-hadron states; the soft-overlap (Feynman) mechanism may dominate at a few GeV] → treat as separate uncertainty line, compare with the scaling-only estimate, and report the lowest $m_a$ where the two agree within errors.
- [Asymptotic distribution amplitudes are inadequate at a few GeV] → vary Gegenbauer coefficients $a_2$ (and $a_4$ if sourced) within literature ranges; record sources.
- [Multi-body ($n\ge3$) phase space contains regions with small sub-system masses that factorization cannot describe] → cut and hand those regions to the ChPT/resonance side; quantify the fraction of the phase space affected.
- [Hard-scattering amplitudes for $n\ge3$ mesons need many diagrams with gluon exchange; manual error risk] → generate the diagrams symbolically in a script, check gauge independence and the symmetry zeros of the inherited selection rules.
- [Quark and meson mass effects ($m_s$, $m_K$) are power corrections that may be sizeable for strange channels] → included as a labelled uncertainty, with masses from sourced inputs only.

## Open Questions

- Which reference states (beyond $a\to3\pi$ and one strange channel) are worth a worked example once the method exists; this does not change specs or tasks.
