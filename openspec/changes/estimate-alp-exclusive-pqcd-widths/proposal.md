# Proposal

## Why

The repository computes exclusive hadronic ALP decays with chiral perturbation theory (ChPT) and its resonance extension, which fail for $m_a \gtrsim 1$–$2$ GeV. For $m_a$ of a few GeV and above, no controlled estimate of $\Gamma(a\to H_1\cdots H_{n})$ exists, and the open high-energy issues (`alp-0m9.3`, `alp-0m9.4`, `alp-6os.2`) only cite the Lepage–Brodsky scaling as a comparison. A defined perturbative-QCD (pQCD) method, tied to the selection rules already encoded in the ChPT amplitudes, is needed to extend any channel to high $m_a$.

## What Changes

- Define a method, in the collinear hard-scattering factorization of Lepage and Brodsky, for the amplitude $\mathcal{M}(a\to H_1\cdots H_n)$ of an arbitrary exclusive hadronic final state: distribution amplitudes $\phi_{H_i}(x)$ convoluted with a perturbative hard-scattering amplitude $T_H$ for the ALP coupling to quarks and gluons.
- Derive the dimensional-counting rule $\mathcal{M}\propto (c/f_a)\, m_a^{4-N}\prod_i f_{H_i}$, with $N$ the total number of valence constituents (this check is done in `design.md` and re-derived in a script), and the resulting $\Gamma\propto m_a^{3-2N+2n}$ scaling; add the hadron-helicity-conservation rule and its power-suppressed violations.
- Describe the partonic ALP interactions as in Alda:2026nrd and require the pQCD amplitude to be invariant under field redefinitions, so it is written only with $c_{GA}$, $c_q^{AP}$ and $c_q^{VS}$.
- Specify how the charge, parity, $C$ and strangeness selection rules already satisfied by the ChPT amplitude constrain the pQCD amplitude, so the same flavour tensor structure appears. Isospin symmetry is not assumed: $m_u\neq m_d$, flavour-dependent distribution amplitudes (including odd Gegenbauer moments) and $\pi^0$–$\eta$–$\eta'$ mixing are inputs, so channels such as $a\to3\pi$ that vanish in the isospin limit are computed from the isospin-breaking terms.
- Treat the low-invariant-mass edge of the Dalitz plane, where the LO amplitude behaves as $1/s_{ij}$, with the two-meson description and sourced timelike form factors used in three-body $B$ decays, instead of a fitted cut.
- Specify a matching procedure between the ChPT/resonance amplitude at low $m_a$ and the pQCD amplitude at high $m_a$, with an uncertainty budget (DA parameters, isospin-breaking inputs, $\alpha_s$ scale, endpoint and soft-overlap contributions, helicity-violating terms, power corrections, matching region).
- Specify cross-checks: the inclusive partonic width $\Gamma(a\to q\bar q, q\bar q g, gg)$ as an upper bound/duality check on the sum over exclusive channels, and the existing $a\to\gamma\gamma$, $a\to 3P$ results.
- Deliver the method as memory records and executable scripts, with a worked evaluation for at least $a\to 3\pi$ and one strange channel. No change to existing ChPT amplitudes.

## Capabilities

### New Capabilities
- `alp-pqcd-exclusive-amplitudes`: construction of the exclusive hadronic ALP decay amplitude in collinear pQCD, including counting rules, helicity rules and the selection rules inherited from the ChPT amplitude.
- `alp-pqcd-exclusive-widths`: conversion of the pQCD amplitude into partial widths, matching to the ChPT/resonance amplitude, uncertainty estimate and validation against inclusive and known results.

### Modified Capabilities
<!-- None: openspec/specs/ is empty and no existing requirement changes. -->

## Impact

- New memory records under `memory/alp/pqcd/` (with `INDEX.md` entries in `memory/alp/INDEX.md` and `memory/README.md` unchanged in structure), plus extracts and `bibliography.bib` entries (INSPIRE-HEP) for the Lepage–Brodsky, Brodsky–Farrar/Matveev et al. counting-rule, helicity-conservation and distribution-amplitude references.
- New scripts under `scripts/` (written by the `coder` agent only); no existing script changes.
- Feeds beads `alp-0m9.3`, `alp-0m9.4` and `alp-6os.2`; the LaTeX draft is not touched by this change.
