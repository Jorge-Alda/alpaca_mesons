---
title: Flavour-resolved C-even charged-pion distribution-amplitude inputs
status: literature
created: 2026-11-30
updated: 2026-11-30
bibtex_keys: [Polyakov:1998ze, Kumano:2017lhr, Krankl:2015fha, Li:2021cnd]
provenance: literature
---

# Definition and exact charge conjugation

The two-pion distribution amplitude is a universal QCD matrix element of a gauge-linked light-ray operator between the vacuum and a two-pion out state [@Polyakov:1998ze]. For each diagonal flavour $q=u,d,s$ independently, use the vector operator $\bar q(x)\slashed n[x,0]q(0)$ and the charged pair in the convention of the [source extract](../../extracts/Polyakov:1998ze/two-pion-gda-definition-symmetries-and-partial-waves.md). The variable $z$ is the quark momentum fraction, $\zeta=p_+^+/(p_++p_-)^+$ and $s=(p_++p_-)^2$. The matrix element is renormalized at a factorization scale. No relation between the three flavour matrix elements is assumed, and $m_u\ne m_d$ is retained.

The $C$-even charged-pion state is proportional to the sum of $|\pi^+(p_+)\pi^-(p_-)\rangle$ and its charge-conjugate state, with the same momenta and a consistent pion phase convention. In QCD with real diagonal quark masses, charge conjugation is exact even for $m_u\ne m_d$. The diagonal vector bilocal changes sign and exchanges its endpoints under charge conjugation; translation invariance converts endpoint exchange to $z\to1-z$. Therefore its matrix element in the $C$-even charged-pair state is odd in $z$ and even under exchange of the two pion momenta:
$$
\Phi_{\parallel}^{q,C=+}(z,\zeta,s;\mu)
=-\Phi_{\parallel}^{q,C=+}(1-z,\zeta,s;\mu)
=\Phi_{\parallel}^{q,C=+}(z,1-\zeta,s;\mu),\qquad q=u,d,s.
$$
These relations follow from charge conjugation and Bose exchange, not from isospin. The equality of the charged-pion masses follows from charge conjugation. The zeroth $z$ moment of each diagonal flavour component vanishes; its higher moments need not. The known pion vector form factor fixes a different, $C$-odd, local current projection and does not determine these $C$-even functions.

# Expansion and available inputs

The [moment calculation](pqcd-c-even-two-pion-da-moments.md) applies the quark and pion reflections independently for each flavour to the leading-twist expansion of [@Li:2021cnd]. The physical-angle decomposition retains $\beta_\pi(s)=\sqrt{1-4m_{\pi^\pm}^2/s}$ and $2\zeta-1=\beta_\pi\cos\theta$. Its coefficients are nonperturbative functions of $s$ and the factorization scale; the diagonal flavour components need not be equal. Quark and gluon singlet components mix in scale evolution. Gluon distribution amplitudes are independent inputs; their detailed symmetry and normalization are not derived in this record.

`Kumano:2017lhr` analyses $\gamma^*\gamma\to\pi^0\pi^0$ with $S$ and $D$ waves. Its fit does not determine the flavour-resolved physical charged-pair functions without an additional relation between neutral and charged channels, and is not used as an input here. The isospin-channel relations in `Polyakov:1998ze` and `Krankl:2015fha` are likewise not imposed. No numerical, phase, or model input for the separate physical $u,d,s$ charged-pair distributions is established by these references in this record.

# Application to the ALP edge

The transfer to $a\to\pi^0\pi^+\pi^-$ is an interpretation, not a result derived by the cited papers. The pair distribution amplitudes are universal QCD inputs; the ALP hard coefficients, their flavour projections, and relative phases remain process dependent and are not computed here. Neither the $\gamma^*\gamma$ coefficient nor a neutral-channel fit supplies them. The [hard-edge diagnostic](pqcd-three-pion-hard-edge-angular-dependence.md) motivates angular dependence but does not establish factorization or an overlap. The $\pi^\pm\pi^0$ edges are not $C$ eigenstates and require separate flavour-resolved matrix elements; the charged-pair reflections above must not be applied to those edges. Matching to the hard limit and overlap of different low-invariant-mass regions remain open.
