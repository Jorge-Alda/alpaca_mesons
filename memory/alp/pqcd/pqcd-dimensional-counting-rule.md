---
title: Dimensional counting rule for exclusive amplitudes, form factors and fixed-angle scattering
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Brodsky:1973kr, Matveev:1973ra, Lepage:1980fj, Chernyak:1983ej, Brodsky:1981kj]
provenance: literature
---

# Statements in the sources

All statements below concern form factors and fixed-angle scattering of hadrons with a hard momentum transfer. None concerns a decay of a colour-neutral particle of mass $m_a$ into hadrons.

- Cross section at fixed angle, with $N_{\rm tot}$ the total number of constituent fields (leptons, photons, quark components) of the initial and final particles [@Brodsky:1973kr, Eq. (1)]:

$$
\frac{d\sigma}{dt}(A+B\to C+D)=f(\theta_{\rm c.m.})\,s^{2-N_{\rm tot}}\quad\text{at fixed }t/s .
$$

The same law was proposed independently in [@Matveev:1973ra, Eq. (1)] as $d\sigma/dt\to f(t/s)\,s^{-2(n_a+n_b-1)}$ for $ab\to ab$ with $n_a,n_b$ constituent quark numbers; with $N_{\rm tot}=2(n_a+n_b)$ this is $s^{2-N_{\rm tot}}$ (arithmetic restatement, not written in [@Matveev:1973ra]). It is derived there from dimensional analysis plus scale invariance, with the assumption that only the minimal valence configuration contributes [@Matveev:1973ra, Eqs. (2)-(9)]. Examples: $pp\to pp$ gives $s^{-10}$, $\pi p\to\pi p$ gives $s^{-8}$ [@Matveev:1973ra, Table I; @Brodsky:1973kr, abstract].
- Form factor of a hadron with $n_H$ minimal constituents: $F_H(t)\sim t^{1-n_H}$, so $F_\pi\sim t^{-1}$ and $F_p\sim t^{-2}$ [@Brodsky:1973kr, abstract; @Matveev:1973ra, Eqs. (13)-(15); @Chernyak:1983ej, Eq. (1.3)].
- Amplitude form, with $n$ the minimal number of external elementary fields (quarks, leptons, transversely polarized gluons or photons) in the hard-scattering amplitude $T_H$ [@Lepage:1980fj, Sec. 6; @Brodsky:1981kj, Sec. 1, item (4)]:

$$
\mathcal{M}\sim Q^{4-n}\quad\text{at fixed angle}.
$$

In hadron-hadron scattering, $n$ is the total number of constituents of the initial and final states and $\mathcal{M}\sim s^{(4-n)/2}$, giving $d\sigma/dt\sim s^{2-n}f(\theta_{\rm c.m.})$ [@Lepage:1980fj, Eqs. (5.1), (5.2)]. The form in [@Chernyak:1983ej, Eq. (1.4)] is $d\sigma/dt\sim s^{-2}(1/s)^{\sum n_i-2}f(\theta)$.

# Origin in QCD

- A meson form factor needs one hard gluon and one intermediate quark propagator, and the external soft quarks give spinor factors; each additional turned quark of a baryon adds one quark propagator, one gluon propagator and a pair of spinors, a factor $\sim1/q^2$ in total [@Chernyak:1983ej, Eqs. (1.1), (1.2)]. For the three-quark proton form factor $T_H\sim(\alpha_s(Q^2)/Q^2)^2$ [@Lepage:1980fj, Eq. (1.2)].
- Valence states only: non-valence Fock states need more turned constituents and are suppressed [@Lepage:1980fj, Sec. 1].

# Modifications and limits

- The power law is changed only by the running of $\alpha_s$ in $T_H$, by the evolution of the DAs, and (hadron-hadron scattering) by a small power from the Sudakov suppression of pinch singularities [@Lepage:1980fj, Sec. 1; @Brodsky:1981kj, Sec. 1, item (4)]. Additional $q\bar q$ pairs in a hadron change the cross section by relative factors of order $s^{-4n_{q\bar q}}$ [@Matveev:1973ra, after Eq. (10)].
- The rule holds, up to loop logarithms, for any four-dimensional Lagrangian with dimensionless couplings; it is not specific to QCD [@Chernyak:1983ej, below Eq. (1.4)].
- The rule does not give the dependence on hadron quantum numbers, the absolute normalization, the form of the logarithmic corrections or the power corrections [@Chernyak:1983ej, Sec. 1.2]. The exponent in the erratum of [@Brodsky:1973kr] for multiparticle production is illegible in the scan and is not used.

# Not yet established for this project

The counting rule for the amplitude of an ALP decay, $\mathcal{M}\propto(c/f_a)\,m_a^{4-N}\prod_if_{H_i}$ with $N$ the total number of valence constituents, and the resulting scaling of the width with $m_a$, are not source statements. They are a proposal in the change `estimate-alp-exclusive-pqcd-widths` and are to be derived in task 2.1, where the dimension of the ALP coupling and of the decay constants enters. Until then, only the statements above are literature. The derivation is now in [pqcd-alp-counting-rule-derivation.md](pqcd-alp-counting-rule-derivation.md) (status `derived`).

Related: [pqcd-collinear-factorization.md](pqcd-collinear-factorization.md), [pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md).
