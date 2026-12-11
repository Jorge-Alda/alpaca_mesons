# Proposal

## Why

The leading-order chiral width of $\sigma\to P_iP_j$ in the only-up Murayama model (`murayama-sigma-two-pseudoscalar-decays.md`) has two kinds of channels. The charged channels have a momentum-independent vertex, $g_{\pi^+\pi^-}=g_{K^+K^-}=B_0m_u/f_a$, so $\Gamma\propto1/m_\sigma$. The neutral channels couple through the ALP admixture of the meson poles, and their polar vertex contains $q^2=m_\sigma^2$, so $g_{ij}\propto m_\sigma^2/f_a$ and $\Gamma\propto m_\sigma^3$, the usual growth of a leading-order chiral amplitude. The partial-wave bounds of `murayama-alp-unitarity.md` already show that the model is only reliable up to a finite energy. The plots of $\Gamma(\sigma\to2P)$ in `scripts/implementation/murayama.py` nevertheless extend to masses where the final-state mesons carry large momenta. For $m_\sigma\gg\Lambda_{\rm QCD}$ an exclusive two-meson final state is governed by hard-gluon exchange, and the amplitude should follow the perturbative-QCD (pQCD) counting rules instead of the chiral power growth. We need the large-$m_\sigma$ scaling of the width in both descriptions, and the mass at which the two asymptotic power laws coincide, as an indicative scale.

## What Changes

- Derive the exact large-$m_\sigma$ expansion of the existing leading-order width $\Gamma(\sigma\to P_iP_j)$ for the charged channels and for the neutral channels with an ALP admixture, using the invariant $g_{ij}$ of the existing records, and state the power of $m_\sigma$ and the coefficient of each.
- Derive the pQCD-like scaling of the same amplitude: $\sigma$ couples to the quark bilinear through the mass source $\widehat S_{10}$, so $\sigma\to P_iP_j$ is the timelike scalar form factor of the pair $P_iP_j$ at $q^2=m_\sigma^2$. Determine, from the literature on hard exclusive processes (Brodsky–Lepage counting rules and the pQCD pion form factor), the leading power of $m_\sigma$ of this form factor, including the helicity selection rule for a scalar current and the role of the chirally enhanced twist-three terms proportional to $B_0$. Fix the dependence on $f_a$, $m_u$, $f_\pi$, $B_0$ and $\alpha_s$ up to an unknown dimensionless constant.
- Compare the two power laws: the mass $m_\sigma^\times$ at which the two asymptotic power laws are equal for given $\kappa_u$, as an indicative scale only. It is not a validity boundary and not a matching point, and it is not a prediction of the width.
- Provide a function for the pQCD-like width with a free normalization, and an optional switch in the $\Gamma(\sigma\to2P)$ plot that shows the pQCD-like asymptotic line, not joined to the chiral curve and labelled as a scaling estimate.

Out of scope: a computation of hard-scattering kernels, distribution amplitudes, Sudakov factors or $\alpha_s$ running beyond a stated fixed value; multi-meson final states; interpolation or matching between the two regimes, including data-driven form factors in the intermediate region (a possible later change); the one-loop corrections of the existing loop-size changes.

## Capabilities

### New Capabilities

- `radial-mode-sigma-pp-large-mass-scaling`: large-$m_\sigma$ power laws of $\Gamma(\sigma\to P_iP_j)$ from the leading-order chiral vertex and from pQCD counting rules, and the indicative mass at which they coincide.

### Modified Capabilities

None.

## Impact

- New records under `memory/alp/radial-mode/couplings-and-decays/` in a subfolder with its own `INDEX.md`; parent indexes updated.
- New literature entries in `bibliography.bib` (hard exclusive processes, pion form factor in pQCD, scalar form factor) and extracts under `memory/extracts/<bibtex-key>/`, handled by the bibliography-manager agent.
- New symbolic scripts and a minimal addition to the $\sigma\to2P$ plot in `scripts/implementation/murayama.py`, written by the coder agent only.
- No change to the existing records of the finite-mixing and loop changes, to `latex/`, or to the main spec.
