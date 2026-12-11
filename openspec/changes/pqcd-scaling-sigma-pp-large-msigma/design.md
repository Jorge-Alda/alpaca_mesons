# Design

## Context

The vertex $g_{ij}$ and the width formula are in `memory/alp/radial-mode/couplings-and-decays/finite-mixing/murayama-sigma-two-pseudoscalar-decays.md`, implemented by `sigma_two_pseudoscalar_width` in `scripts/implementation/only_up_decays.py` and plotted by `sigma_PP` in `scripts/implementation/murayama.py`. Inputs are in `only_up_inputs.py`. Observed: the charged-channel coupling is $B_0m_u/f_a$ (constant), the neutral-channel coupling is the closed form $\big[q^2-m_i^2-m_j^2+m_i^2m_j^2f_a^2/(B_0m_uf_\pi^2)\big]/\big(f_a\sqrt{N(m_i^2)N(m_j^2)}\big)$ at $q^2=m_\sigma^2$. The bibliography has no hard-exclusive-process source yet (checked with `grep` for Lepage, Brodsky, Chernyak). Conventions follow Alda:2026nrd.

## Goals / Non-Goals

**Goals:** two sourced or labelled power laws per channel class, their indicative crossing scale, and a plot line with unknown normalization.

**Non-Goals:** any hard-kernel or distribution-amplitude calculation; a replacement of the chiral width by a matched amplitude; any description of the intermediate region, including data-driven form factors or interpolation between the regimes; one-loop corrections.

## Decisions

1. **Treat the chiral asymptotics first, analytically.** Expand the exact width in $1/m_\sigma$ with `sympy`; a numerical comparison only confirms it. Alternative (numerical fit of the slope) rejected: the repository prefers analytical derivations.
2. **Identify $\sigma\to P_iP_j$ with a scalar timelike form factor.** At the level of the quark sources $\sigma$ enters only through $\widehat S_{10}$, so $\mathcal M=(m_u/f_a)\,\langle P_iP_j|\bar u u|0\rangle$ at $q^2=m_\sigma^2$ (labelled assumption: $\sigma$ couples to $\bar uu$ through the mass source and to nothing else at this order). The chiral result is the low-energy limit of that matrix element; the pQCD-like result is its large-$q^2$ limit. This ties both regimes to one object.
3. **Counting rules come from literature, not from memory.** The bibliography-manager adds INSPIRE records and extracts for the hard exclusive scattering counting rules and the pQCD pion form factor, and for any treatment of the scalar form factor with twist-three distribution amplitudes. The exponent is then derived in a record that cites them. If sources disagree or leave the scalar-current case open, both exponents are carried (see the spec scenario "Unsupported counting rule"). Alternative (use the vector form-factor $1/q^2$ law by analogy) rejected as unsourced for a scalar current.
4. **Free normalization.** The pQCD-like amplitude is $C\times$(power law in $m_\sigma$ with $f_\pi$, $B_0$, $\alpha_s$ as dictated by the counting), $C$ dimensionless and unknown. Crossing masses are reported as functions of $C$ and of $\kappa_u$. $\alpha_s$ is fixed to a sourced value with its scale stated, or kept symbolic.
5. **Plot branch is optional and labelled.** An argument in `sigma_PP` adds the asymptotic scaling line, not joined to the chiral curve, with $C$ passed explicitly; default behaviour and output files remain unchanged.
6. **Delegation.** Planning of records by the orchestrator; literature by the bibliography-manager; all files in `scripts/` by the coder; `latex/` is not touched.

## Risks / Trade-offs

- [Scalar-current counting is subtle: leading twist can vanish, so the dominant term is higher twist and its exponent depends on the distribution-amplitude input] → carry alternatives with labels, do not choose without a source.
- [The crossing is read as a switching point or validity boundary] → label it indicative in records and plots, and report it next to the unitarity bound and the scale $\Lambda_{\rm QCD}$.
- [Neutral-channel coefficients depend on pole mixing, which is exact only in the finite-mixing treatment] → use the existing closed form and state the weak-mixing validity.
- [Unknown $C$ makes any pQCD-like width a scaling statement only] → label it so in records and plots.
