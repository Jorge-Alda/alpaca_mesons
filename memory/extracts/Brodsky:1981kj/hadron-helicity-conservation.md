---
title: Hadron helicity conservation rule in exclusive QCD processes (Brodsky-Lepage)
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Brodsky:1981kj]
provenance: literature
---

Source: [@Brodsky:1981kj] (Phys. Rev. D 24, 2848), Sec. 1 and abstract; text in `fulltext.md` (machine conversion of a scan). Equation numbers of the paper are given where legible.

# Factorization statement used

- Away from special points of the $x_i$ integrations, a hadronic amplitude is a convolution over the $x_i$ of a connected hard-scattering amplitude $T_H(x_i,s_i;Q^2,\theta_{\rm c.m.})$ with valence-quark distribution amplitudes $\phi_H(x_i,Q)$ [@Brodsky:1981kj, Sec. 1].
- Distribution amplitudes (flavour non-singlet mesons and baryons) [@Brodsky:1981kj, Eqs. (1), (2)]: $\phi_M(x,Q)\propto\int^{k_\perp^2<Q^2}d^2k_\perp\,\psi_{q\bar q}(x,k_\perp)$ and the analogous three-quark integral $\phi_B(x_i,Q)\propto\int^{k_{\perp i}^2<Q^2}[d^2k_\perp]\,\psi_{qqq}(x_i,k_{\perp i})$. The prefactor in Eqs. (1), (2) (a factor $\sqrt{n_{\rm colors}}$ and $1/\sqrt{3}$-type factors) is not legible in the scan and is not recorded.
- In $T_H$ each hadron is replaced by massless, collinear valence partons; internal lines are off shell by $\mathcal{O}(Q^2)$ for generic $x_i$, which is needed for the soft region $k_\perp^2\ll Q^2$ to factorize into $\phi_H$ [@Brodsky:1981kj, Sec. 1].
- End-point regions ($x_i\to0$) and Landshoff pinch singularities can jeopardize factorization. They give power-suppressed contributions for meson form factors and for $\gamma\gamma\to M\bar M$, $\gamma^*\gamma\to M$, $e^+e^-\to M\bar M$ at fixed angle (even at tree level), are suppressed by a Sudakov factor for baryon form factors, and are likewise controlled by Sudakov factors in hadron-hadron scattering [@Brodsky:1981kj, Sec. 1].

# Helicity rule

1. The distribution amplitude is the orbital-angular-momentum projection $L_z=0$ of the hadron wavefunction, so the sum of the spins of the interacting constituents along the hadron momentum equals the hadron helicity, $\sum_{i\in H}s_i^z=s_H^z$ [@Brodsky:1981kj, Eq. (6)].
2. Loop integrations in $T_H$ are of order $Q^2$, so quark and hadron masses are neglected up to $\mathcal{O}(m/Q)$. The vector-gluon coupling conserves quark helicity for massless quarks ($\bar\psi\gamma^\mu\psi$ connects equal chiralities), so total quark helicity is conserved in $T_H$ [@Brodsky:1981kj, Sec. 1, item (3)].
3. Combining 1 and 2 gives the selection rule [@Brodsky:1981kj, Eq. (7)]

$$
\sum_{\rm initial}\lambda_H-\sum_{\rm final}\lambda_H=0\quad\text{up to corrections of order }m/Q\text{ or higher},
$$

that is, total hadronic helicity is conserved. In the abstract, for $e^+e^-\to\gamma^*\to h_Ah_B$: $\lambda_A+\lambda_B=0$ and $|\lambda_{A,B}|\le 1/2$ at large $Q^2$ [@Brodsky:1981kj, abstract].
4. Only flavour-singlet mesons in the $0^{-+}$ nonet can have a two-gluon valence component; even for them the quark helicity equals the hadron helicity (zero). Hence hadron helicity conservation applies to all amplitudes with light mesons and baryons [@Brodsky:1981kj, Sec. 1, item (3)].
5. Reactions involving hadrons with quarks or gluons in higher orbital angular momentum states are suppressed by powers [@Brodsky:1981kj, Sec. 1, item (3)].
6. The rule is a property of the vector-gluon coupling: scalar or tensor gluon couplings flip quark helicity, so helicity may or may not be conserved diagram by diagram. For a vector theory it holds to all orders in perturbation theory [@Brodsky:1981kj, Sec. 1].

# Power counting statement

The nominal fixed-angle power law of an exclusive amplitude is $(1/Q)^{n-4}$, with $n$ the number of external elementary particles (quarks, gluons, leptons, photons) in $T_H$. It is modified by the $Q^2$ dependence of $\alpha_s(Q^2)$ factors in $T_H$, by the evolution of the distribution amplitudes, and (for hadron-hadron scattering) by a small power from the Sudakov suppression of pinch singularities [@Brodsky:1981kj, Sec. 1, item (4)].
