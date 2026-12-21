---
title: ALP lepton-pair memory index
status: mixed
created: 2026-10-23
updated: 2026-12-21
bibtex_keys: [Messerli:2025rnv, Alda:2026nrd, Bauer:2020jbp, Kampf:2011ty, Knecht:2001qf, Roig:2013baa, Ecker:1988te, Ecker:1989yg, Ruiz-Femenia:2003jdx, GomezDumm:2010ra, Hoferichter:2018kwz, Hoferichter:2023bjm, Hoferichter:2025lcz, Niecknig:2012sj, Bali:2021qem, Omnes:1958hv, ParticleDataGroup:2024cfk]
provenance: assumption
---

# ALP lepton-pair records

- [alp-lepton-pair-calculation-plan.md](alp-lepton-pair-calculation-plan.md) — staged plan for the two-photon-loop decay $a\to\ell^+\ell^-$ using a doubly virtual ALP transition form factor.
- [alp-gluophilic-tff-branch-plan.md](alp-gluophilic-tff-branch-plan.md) — finalized `alps_Bfield` technical plan for the `Kampf:2011ty` + `Messerli:2025rnv` doubly virtual ALP TFF and $a\to\ell^+\ell^-$ loop over $2m_e < m_a \le 1\,\mathrm{GeV}$.
- [alp-doubly-virtual-tff-physics-summary.md](alp-doubly-virtual-tff-physics-summary.md) — self-contained physics formulas and derivation of every component of the doubly virtual ALP TFF in `Alda:2026nrd` notation.
- [alp-tff-high-mass-continuation.md](alp-tff-high-mass-continuation.md) — breakdown mechanisms above $1\,\mathrm{GeV}$ and evaluation of heavy-ALP continuation strategies (`Aloni:2018vki`, `Balkin:2025enj`, `Ovchynnikov:2025gpx`, `Bai:2025fvl`, `Bauer:2020jbp`, `Messerli:2025rnv`).
- [alp-tff-li-2026xhe-comparison.md](alp-tff-li-2026xhe-comparison.md) — basis-invariant comparisons with NNLO $U(3)$ ChPT (`Li:2026xhe`) and LEC-by-LEC assessment of resonance saturation for its NLO/NNLO constants.
- [alp-gluophilic-collider-prospects.md](alp-gluophilic-collider-prospects.md) — gluophilic ALP searches through displaced vertices, direct and radiative dimuons, and symmetry-allowed production channels.
- [alp-magnetic-field-lepton-decay.md](alp-magnetic-field-lepton-decay.md) — magnetized $a\to\ell^+\ell^-$ via $\lambda=2$ photon mixing, timelike singly virtual TFF matching, Landau-level limits, and QED vacuum-polarization regimes (`GomezDumm:2026rkn`, `GomezDumm:2026jwe`).
- [alp-magnetic-field-astrophysics.md](alp-magnetic-field-astrophysics.md) — magnetic pair production in compact remnants, including a conditional estimate for a dilute dipolar exterior.
- [u3-vvp-coupling-pole-sensitivity.md](u3-vvp-coupling-pole-sensitivity.md) — sensitivity of neutral-meson pole residues and dilepton widths to $d_2$ at fixed $d_1+8d_2$.
- [alp-kampf-tff-mapping.md](alp-kampf-tff-mapping.md) — executed symbolic mapping of `Kampf:2011ty` odd-parity operators and excited-pseudoscalar exchange onto the doubly virtual ALP TFF, UV constant cancellation audit, and exact partial fractions.
- [alp-axial-asymptotic-tff.md](alp-axial-asymptotic-tff.md) — executed LO $U(3)$ ChPT ALP axial-current matrix elements, 2-loop QCD singlet RG evolution with $c,b$ thresholds, and massive asymptotic spectral TFF checks (`Messerli:2025rnv` Eq. (4.7)).
- [alp-doubly-virtual-tff-library.md](alp-doubly-virtual-tff-library.md) — deterministic source-linear doubly virtual ALP TFF library (`scripts/alp_doubly_virtual_tff_library.py`) with dispersive $\rho,\omega,\phi$ propagators, Prescription A/B matching, spectral export API, $\pi^0/\eta/\eta'$ benchmarks, and OZI coupling bounds.
- [alp-gluophilic-lepton-pair-loop.md](alp-gluophilic-lepton-pair-loop.md) — deterministic unnormalized Passarino--Veltman $a\to\ell^+\ell^-$ two-photon loop engine (`scripts/alp_lepton_pair_loop.py`) with swappable PV backend, `Messerli:2025rnv` Table 1 and Table 2 validations, and purely gluophilic widths and uncertainty budgets.
- [alp-excited-pseudoscalar-sensitivity.md](alp-excited-pseudoscalar-sensitivity.md) — quantitative sensitivity audit of excited-pseudoscalar $P(1300)$ mass, finite width, flavor/SU(3) channel splitting, complete decoupling ($M_P\to\infty$), and two-vector-multiplet LMD+V comparison on the ALP TFF, gluophilic $a\to\ell^+\ell^-$ widths, and $\pi^0/\eta/\eta'$ pole residues.
- [alp-doubly-virtual-tff.md](alp-doubly-virtual-tff.md) — initial tree-level source-resolved ALP TFF with VJP/VVP resonance terms and both virtualities.
- [alp-tff-mixed-vector-strategy.md](alp-tff-mixed-vector-strategy.md) — first-deliverable choice to treat the broad $\rho$ dispersively and the narrower $\omega,\phi$ as poles, with matching rules and deferred error quantification.
- [alp-tff-mixed-rho-isoscalar-vvp.md](alp-tff-mixed-rho-isoscalar-vvp.md) — retain the general-source mixed $\rho I$ VVP term with a dispersively self-energy-dressed $\rho$ response and narrow-pole $\omega/\phi$ leg; matching to the two-pion continuum remains open.
- [alp-tff-dispersive-treatment-explained.md](alp-tff-dispersive-treatment-explained.md) — didactic explanation of unitarity cuts, the two-pion and three-pion thresholds, how resonance poles relate to cuts, finite vector widths, and the mixed strategy's limits.
- [alp-isovector-doubly-virtual-tff.md](alp-isovector-doubly-virtual-tff.md) — neutral-$\rho$ pole contribution, including possible mixed $\rho$–isoscalar VVP exchange, in no-mixing couplings.
- [alp-isovector-tff-spectral-construction.md](alp-isovector-tff-spectral-construction.md) — low-energy two-pion double-spectral contribution and the source-resolved inputs still needed for a numerical density.
- [alp-isovector-pion-production-amplitude.md](alp-isovector-pion-production-amplitude.md) — consolidated charged-pion production input for the isovector TFF, combining WZW, VJP/VVP, and local VPPP contributions with cut normalization.
- [alp-vppp-isovector-tff.md](alp-vppp-isovector-tff.md) — executed five-operator local ALP pion production wave with vielbein and mass-source insertions, photon–vector mixing, and its isovector TFF cut.
- [alp-isoscalar-tff-plan.md](alp-isoscalar-tff-plan.md) — staged isoscalar TFF plan and audit of completed components, missing ALP-specific amplitudes, and additional inputs.
- [alp-isoscalar-tff-input-gates.md](alp-isoscalar-tff-input-gates.md) — higher-isoscalar-strength and source-specific short-distance inputs required before fitting or assigning asymptotic coefficients.
- [alp-isoscalar-vector-self-energy.md](alp-isoscalar-vector-self-energy.md) — conditional finite-width vector self-energy dispersion, spectral density, and stable-pole replacement; physical channel inputs remain open.
- [alp-hard-current-ope.md](alp-hard-current-ope.md) — executed leading local electromagnetic-current OPE coefficient and nearly symmetric hard TFF projection with explicit ALP axial-current matrix elements.
- [alp-isoscalar-tff-source-decomposition.md](alp-isoscalar-tff-source-decomposition.md) — executed current/source decomposition of the retained tree TFF, stable-pole checks, and mixed rho--isoscalar overlap.
- [alp-three-pion-current-born-amplitude.md](alp-three-pion-current-born-amplitude.md) — executed LO gauged $a\Phi^3$ Born current for $a\gamma^*\to\pi^+\pi^-\pi^0$, its Ward identity, and isoscalar-current limitation.
- [alp-three-pion-production-amplitude.md](alp-three-pion-production-amplitude.md) — assembled source-resolved Born current and strict $\omega/\phi$ pole residues, with Ward checks and the open three-pion state projection.
- [alp-three-pion-isoscalar-born-projection.md](alp-three-pion-isoscalar-born-projection.md) — exact-isospin $I=0$ charged component of the full-charge LO Born current in flavor-trace notation.
- [alp-three-pion-born-spin-one-projection.md](alp-three-pion-born-spin-one-projection.md) — normalized total-orientation overlap of the $I=0$ Born current with the geometric three-pion spin-one current.
- [alp-three-pion-conditional-regular-remainder.md](alp-three-pion-conditional-regular-remainder.md) — pole-plus-regular division of the retained affine VJP/VVP numerator under its declared off-shell continuation.
- [alp-three-pion-vector-pole-factorization.md](alp-three-pion-vector-pole-factorization.md) — executed antisymmetric-tensor propagator contraction and strict $V_i$ spin-one pole factorization for the ALP three-pion current.
- [alp-three-pion-vector-partial-wave.md](alp-three-pion-vector-partial-wave.md) — isoscalar $V_i\to3\pi$ Khuri--Treiman partial wave and its insertion into the strict ALP production pole residue, with numerical-input limits.
- [alp-isoscalar-vector-three-pion-offshell.md](alp-isoscalar-vector-three-pion-offshell.md) — fixed-convention tree-level sequential rho-exchange contribution to off-shell isoscalar $V_i\to3\pi$, with the literature contact basis, rescattering, and ideal-phi limits.
- [alp-isoscalar-vector-three-pion-contact.md](alp-isoscalar-vector-three-pion-contact.md) — five-operator local isoscalar $V3\pi$ term and its full antisymmetric-tensor contraction with the ALP production source.
- [alp-isoscalar-vector-three-pion-contact.md](alp-isoscalar-vector-three-pion-contact.md) — source-backed local $VPPP$ basis and its isoscalar $V_i\to3\pi$ contribution with independent couplings.
- [alp-three-pion-pole-phase.md](alp-three-pion-pole-phase.md) — executed crossing and LSZ phase match for the strict ALP three-pion vector pole; the physical decay normalization phase remains unresolved.
- [alp-three-pion-numerical-input-status.md](alp-three-pion-numerical-input-status.md) — availability, uncertainty, normalization, and phase-matching audit for the complex $V_i\to3\pi$ input.
- [alp-three-pion-discontinuity.md](alp-three-pion-discontinuity.md) — executed conditional three-pion unitarity measure, scalar projection, spin-one weight, subtracted dispersion, and pole-replacement normalization.
- [alp-virtual-photon-kaon-amplitude.md](alp-virtual-photon-kaon-amplitude.md) — executed retained virtual-current charged/neutral kaon amplitudes, charged $c_4$, allowed vector exchanges and conditional kaon-cut normalization.
- [alp-pion-vector-and-production-form-factors.md](alp-pion-vector-and-production-form-factors.md) — elastic dispersive $F_\pi^V$, the source-resolved production P wave, and its derived two-pion-cut normalization and angular weight.
- [alp-isovector-tff-fit-null-projection.md](alp-isovector-tff-fit-null-projection.md) — projection of the preliminary fit's four fixed-nuisance odd-coefficient null directions onto the neutral-$\rho$ pole contribution.
- [alp-virtual-photon-pion-null-sensitivity.md](alp-virtual-photon-pion-null-sensitivity.md) — projection of the same fit null directions onto the virtual-photon charged-pion P wave.
- [alp-lepton-pair-normalization.md](alp-lepton-pair-normalization.md) — executable spin, phase-space, width-ratio and universal two-real-photon-cut normalization for the ALP loop.
- [alp-unnormalized-lepton-loop.md](alp-unnormalized-lepton-loop.md) — executed source-linear unnormalized loop, coherent local-term width, two-real-photon discontinuity and pointlike ultraviolet subtraction.
- [alp-tff-real-photon-normalization.md](alp-tff-real-photon-normalization.md) — initial zero-virtuality normalization constraint, conditional effective-pole residue, and distinction from the dilepton cut bound.
