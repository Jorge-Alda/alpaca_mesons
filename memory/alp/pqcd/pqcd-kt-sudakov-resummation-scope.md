---
title: Transverse-momentum and Sudakov resummation regulates end-point singularities in x, not a small pair invariant mass
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Li:1994iu, Jakob:1993iw, Chen:2002th]
provenance: literature
---

# Statements in the sources

- The collinear approximation, dropping the transverse momentum $\mathbf k_\perp$ in the gluon propagator, is a bad approximation in the end-point regions where a momentum fraction tends to zero [Jakob:1993iw]. Keeping $\mathbf k_\perp$ gives
$$
T_H=\frac{16\pi\alpha_s(\mu)C_F}{x_1y_1Q^2+(\mathbf k_\perp+\mathbf l_\perp)^2},
$$
and, in $b$ space, $\hat T_H=8\alpha_s(t)C_FK_0(\sqrt{x_1y_1}\,Qb)$ with $t=\max(\sqrt{x_1y_1}Q,1/b)$ [Jakob:1993iw].
- The Sudakov factor $e^{-S}$ suppresses large $b$ and vanishes for $b>1/\Lambda_{\rm QCD}$, which cuts the $b$ integral without a phenomenological parameter, and reduces to the collinear formula at small $b$ [Li:1994iu]. Its form is
$$
S=\sum_{i=1}^2\big[s(x_i,b,Q)+s(1-x_i,b,Q)\big]-\frac2{\beta_1}\ln\frac{\hat t}{\hat b}.
$$
- The regulated quantities are the momentum fractions $x_i$, $y_i$ of the quarks inside each meson. The sources apply this to the pion form factor and to $B\to\pi\ell\nu$.
- In three-body $B$ decays the transverse momentum of the mesons in a pair enters kernels in the form $x_1zM_B^2+P_T^2$, with $P_T^2=\zeta(1-\zeta)w^2$ and $w^2$ the pair invariant mass squared; this smears the end-point singularity at $z\to0$ [Chen:2002th]. Here $w^2$ is a parameter of the two-meson distribution amplitude and is not itself regulated.

# Interpretation for $a\to3P$ (not a source statement)

- A transverse-momentum or Sudakov resummation acts on the end points $x_i\to0,1$ of the distribution amplitudes. The $1/s_{ij}$ pole of the $a\to P_1P_2P_3$ amplitude is a pole in the kinematic invariant of two outgoing mesons; it is not an end-point singularity in $x_i$ and none of the sources shows that a transverse-momentum or Sudakov factor removes it. Such a resummation is therefore not used here as a regulator of a small invariant mass of an outgoing pair. This is a stated non-goal of the estimate.
- Which resummation, if any, is needed for the end-point behaviour in $x_i$ of the three-meson amplitude is a separate question; see [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md) for the end-point behaviour at lowest order.
- Related records: [pqcd-b-decay-dalitz-edge-divergence-and-matching.md](pqcd-b-decay-dalitz-edge-divergence-and-matching.md), [pqcd-perturbative-fraction-criterion-and-soft-alternatives.md](pqcd-perturbative-fraction-criterion-and-soft-alternatives.md).
