---
title: Review of three-body charmless B decays: regions, naive factorization, extended factorization with HMChPT, QCDF at centre and edge
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Virto:2016fbw, Krankl:2015fha, Cheng:2007si]
provenance: literature
---

Source: [@Virto:2016fbw] (arXiv:1609.07430, proceedings of FPCP 2016), TeX in `memory/sources/Virto:2016fbw/tex/FPCPVirto.tex`, Section "Three-body decays". Notation: $\bar B\to M_aM_bM_c$, normalized invariants $s_{ab}$.

# Regions of the Dalitz plot

- Centre: all invariant masses of order $m_B^2$. Corners: one particle at rest, two small and one large invariant mass. Edges: one small and two large invariant masses (two collinear particles recoiling against the third). The distribution is presumably dominated by resonant quasi-two-body configurations along the edges, e.g. $B^-\to\pi^-\rho^0$ along small $s_{+-}$, with no concentration along $s_{--}$ since there is no relevant resonance there [@Virto:2016fbw].

# Three prescriptions summarized in the review

1. **Naive factorization at the edge** [@Virto:2016fbw]. For $s_{bc}\ll1$, with $[M_bM_c]$ the pair: $A^p_{M_a[M_bM_c]}=\sum_k[a_k^p(M_a,[M_bM_c])A^k_{M_a,[M_bM_c]}+a_k^p([M_bM_c],M_a)A^k_{[M_bM_c],M_a}]$, with $A^k=-\frac{4G_F}{\sqrt2}\langle\cdot|j_k^1|\bar B\rangle\langle\cdot|j_k^2|0\rangle$. The matrix elements of the pair are modelled with a multi-resonance model, which needs a partial-wave decomposition and hence all values of $s_{ab}$, including the corners where two invariants are small. One must then reconsider whether the ansatz holds when two invariant masses are small; at a corner the amplitudes $A_{M_a[M_bM_c]}$ and $A_{[M_aM_b]M_c}$ must coincide.
2. **Extension to the whole plot (phenomenological)** [@Virto:2016fbw, citing @Cheng:2007si]. The same factorization formula is applied everywhere, giving up the theoretical argument for factorization. Non-resonant terms: the $B\to M_bM_c$ form factors come from heavy-meson chiral perturbation theory (HM$\chi$PT), valid where the two mesons are soft, a region unphysical in charmless three-body decays; an exponential one-parameter ansatz extrapolates to the physical region, with the parameter fitted to the non-resonant part of $B^-\to\pi^-\pi^+\pi^-$ and assumed universal. See [Cheng:2007si](../Cheng:2007si/hmchpt-nonresonant-exponential-extrapolation.md). Agreement is fair for $B^-\to K^-K^+K^-$ and $K^-\pi^+\pi^-$ branching fractions; some CP asymmetries have the wrong sign. The review says the significance of the agreement is not easy to interpret.
3. **QCDF at centre and edge** [@Virto:2016fbw, from @Krankl:2015fha]. Central formula (conjectured) $\langle\pi\pi\pi|Q_i|\bar B\rangle_{s_{ij}\sim1/3}=F^{B\to\pi}T_i^I\star\Phi_\pi\star\Phi_\pi+T_i^{II}\star\Phi_B\star\Phi_\pi\star\Phi_\pi\star\Phi_\pi$, with three collinear directions $n_i$ satisfying $n_i\!\cdot\!n_j\gg\Lambda_{\rm QCD}/m_b$, so a gluon coupling to two different collinear modes is far off shell. $T^I$ starts at $O(\alpha_s)$, $T^{II}$ at $O(\alpha_s^2)$. Edge formula: $\langle\pi^a\pi^b\pi^c|Q_i|B\rangle_{s_{bc}\ll1}=F^{B\to\pi^a}T_a^I\otimes\Phi_{\pi^b\pi^c}+F^{B\to\pi^b\pi^c}T^I_{bc}\otimes\Phi_{\pi^a}+T^{II}\otimes\Phi_B\otimes\Phi_{\pi^a}\otimes\Phi_{\pi^b\pi^c}$, "theoretically at the same level of rigor as the one for two-body decays into unstable particles" but needing two-meson inputs. Details in [@Krankl:2015fha] (see its extracts).

# Statements on the interpolation

- The central amplitude is both power suppressed and $\alpha_s$ suppressed with respect to the edge amplitude.
- The part of the central amplitude that corresponds to the large-dipion-mass limit of the $2\pi$LCDA part of the edge amplitude agrees with the latter only for $m_B\gtrsim20$ GeV, not at the physical mass. The review concludes that power corrections to the central formula are too large in reality, precluding a description of the central region in terms of single-pion states [@Virto:2016fbw, quoting @Krankl:2015fha]. This is based on model extrapolations of the pion form factor to larger energies.
- No fraction of the Dalitz plot assigned to each side is quoted.
