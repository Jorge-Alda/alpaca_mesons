---
title: Flavour-resolved C-even charged-pion distribution-amplitude moments
status: derived
created: 2026-11-30
updated: 2026-11-30
bibtex_keys: [Li:2021cnd, Polyakov:1998ze]
provenance: analytical-derivation
---

# Inputs and assumptions

The physical charged-pair light-ray matrix elements and their charge-conjugation properties are given in the [input record](pqcd-c-even-two-pion-da-inputs.md). In QCD with real diagonal quark masses, use $m_u\ne m_d$ and treat each diagonal flavour $q=u,d,s$ independently. Charge conjugation maps $\pi^+$ into $\pi^-$ and changes a diagonal vector bilocal into the negative of its endpoint-reversed operator; translation invariance converts that reversal into $z\to1-z$. The $C$-even pair is symmetric under pion momentum exchange. Thus the two reflections used below hold separately for each flavour and do not require isospin.

Use the leading-twist Gegenbauer expansion and normalization of the [Li:2021cnd extract](../../extracts/Li:2021cnd/two-meson-da-global-fit.md). The truncation at $n\leq1$ is an explicit approximation, not a physical assertion. The bound $\ell\leq n+1$ follows from the leading-twist expansion and polynomiality, not charge conjugation alone. Gluon distributions, endpoint behavior of a hard convolution, and the ALP hard coefficient are not computed. $z$, $\zeta$, $\cos\theta$, $\beta_\pi$ and the coefficients are dimensionless; $s$ and $m_\pi^2$ are in $\mathrm{GeV}^2$. A factorization scale $\mu$ is implicit in the coefficients.

# Derivation and result

For a fixed flavour $q$, the SymPy script inserts the independent coefficients $B_{n\ell}^{q}(s;\mu)$ in the expansion of `Li:2021cnd` and applies the reflections $z\to1-z$ and $\zeta\to1-\zeta$. The resulting $n\leq1$ truncation is
$$
\Phi_{\parallel}^{q,C=+}(z,\zeta,s;\mu)=\frac{18z(1-z)(2z-1)}{2\sqrt6}\left[B_{10}^{q}(s;\mu)+B_{12}^{q}(s;\mu)P_2(2\zeta-1)\right].
$$
No equality of coefficients with different $q$ is assumed. Its first two moments are
$$
\int_0^1dz\,\Phi_{\parallel}^{q,C=+}=0,
$$
$$
\int_0^1dz\,(2z-1)\Phi_{\parallel}^{q,C=+}=\frac{3}{10\sqrt6}\left[B_{10}^{q}+B_{12}^{q}P_2(2\zeta-1)\right].
$$
The zeroth moment vanishes, but a hard coefficient odd in $z\leftrightarrow1-z$ can produce a nonzero convolution. Values and phases of the coefficients remain independent nonperturbative inputs.

For equal charged-pion masses, guaranteed by charge conjugation, set $2\zeta-1=\beta_\pi\cos\theta$, where $\beta_\pi=\sqrt{1-4m_{\pi^\pm}^2/s}$. The SymPy projection of the first moment onto physical Legendre waves gives
$$
\int_0^1dz\,(2z-1)\Phi_{\parallel}^{q,C=+}=\frac{3}{10\sqrt6}\left[B_{10}^{q}+\frac{\beta_\pi^2-1}{2}B_{12}^{q}+\beta_\pi^2B_{12}^{q}P_2(\cos\theta)\right].
$$
Consequently $B_{10}^{q}$ alone is not the physical $S$-wave coefficient at nonzero pion mass: the term proportional to $B_{12}^{q}$ also contributes to it. This is a kinematic relation, not an ALP amplitude or an evaluation of the coefficients.

# Verification

```sh
.venv/bin/python scripts/derive_c_even_two_pion_da_moments.py
.venv/bin/python -m unittest discover -s scripts -p test_c_even_two_pion_da_moments.py
```

Tests check the two reflections, zeroth moment, massive-angle reconstruction, both wave coefficients, and independent flavour symbols. These checks implement the exact charge-conjugation input; they do not independently prove the QCD operator transformation, establish factorization, or determine the nonperturbative coefficients.
