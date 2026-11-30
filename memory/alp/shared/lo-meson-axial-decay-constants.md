---
title: Meson axial decay constants from the leading chiral Lagrangian
status: derived
created: 2026-11-30
updated: 2026-11-30
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# Inputs and assumptions

Use the meson generator and field conventions of [Alda:2026nrd](chi-minus-meson-source-convention.md): $U=\exp(i\Phi/f_\pi)$ and $\Phi=\sum_i\lambda_i P_i$, where the canonically normalized generators satisfy $\operatorname{tr}(\lambda_i^\dagger\lambda_j)=2\delta_{ij}$. The field expansion includes the conjugate generators and fields for charged particles. The [neutral generator record](../pqcd/pqcd-alp-flavour-projection.md) specifies the eigenvectors including $m_u\ne m_d$ and $\pi^0$–$\eta$–$\eta'$ mixing. The [decay-constant convention](../pqcd/pqcd-meson-da-definition-and-normalization.md) identifies $f_\pi=0.093\,\mathrm{GeV}$ as the leading-order low-energy constant in the convention of Alda:2026nrd.

Natural units are used. Work at tree level with the leading chiral Lagrangian and one pseudoscalar field. The axial source is an external QCD source, $r_\mu=v_\mu+a_\mu$, $l_\mu=v_\mu-a_\mu$. Meson masses, including isospin breaking and neutral mixing, are retained in the quadratic mass matrix; they do not modify the common leading-order kinetic term. ALP–meson mixing is omitted from this pure-QCD meson calculation. Higher chiral orders and electromagnetic corrections are not included.

# Derivation

The kinetic Lagrangian and covariant derivative are
$$
\mathcal L_2=\frac{f_\pi^2}{4}\operatorname{tr}(D_\mu U D^\mu U^\dagger),\qquad
D_\mu U=\partial_\mu U-i r_\mu U+iUl_\mu.
$$
At first order in the fields and with $v_\mu=0$,
$$
D_\mu U=\frac{i}{f_\pi}\partial_\mu\Phi-2ia_\mu+O(\Phi^2,a_\mu\Phi).
$$
Expanding the Lagrangian and differentiating with respect to the axial source, then setting that source to zero, gives
$$
\mathcal L_2=\frac14\operatorname{tr}(\partial_\mu\Phi\partial^\mu\Phi)-f_\pi\operatorname{tr}(a_\mu\partial^\mu\Phi)+\cdots,
\qquad
\bar q_b\gamma^\mu\gamma_5q_a=-f_\pi(\partial^\mu\Phi)_{ab}+\cdots.
$$
With the standard one-particle phase $\langle0|\partial^\mu P_i|P_i(p)\rangle=-ip^\mu$, this yields
$$
\langle0|\bar q_b\gamma^\mu\gamma_5q_a|P_i(p)\rangle
=if_\pi p^\mu(\lambda_i)_{ab}.
$$
Thus the matrix of axial-current decay constants and its projection are
$$
F_i=f_\pi\lambda_i,\qquad
f_i=\frac12\operatorname{tr}(\lambda_i^\dagger F_i)=f_\pi.
$$
The first equality is a leading-order prediction of the universal kinetic term, not a consequence of the projected definition alone. The constant $f_\pi$ is an input to the effective Lagrangian, not a number predicted by its symmetry. The normalized neutral eigenvectors may involve arbitrary orthogonal mixing: because their kinetic term is canonical and common, the same conclusion holds without the isospin limit. Beyond this approximation the axial-current matrix need not be proportional to the mass eigenvector.

For $\lambda_{\pi^+}=\sqrt2 E_{ud}$, the result gives
$$
\langle0|\bar d\gamma^\mu\gamma_5u|\pi^+(p)\rangle=i\sqrt2 f_\pi p^\mu.
$$

# Verification

The executable SymPy calculation expands the kinetic Lagrangian with arbitrary $3\times3$ flavour entries and differentiates with respect to the source. Unit tests verify the resulting current and the normalization of a charged generator and a continuously mixed neutral generator:

```sh
.venv/bin/python scripts/derive_lo_meson_decay_constants.py
.venv/bin/python -m unittest discover -s scripts -p test_lo_meson_decay_constants.py
```
