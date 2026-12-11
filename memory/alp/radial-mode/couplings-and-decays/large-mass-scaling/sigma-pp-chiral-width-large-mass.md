---
title: Large-mass expansion of the leading-order chiral width of sigma -> P_i P_j
status: derived
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [DiLuzio:2026poh, Alda:2026nrd]
provenance: analytical-derivation
---

# Large-$m_\sigma$ expansion of the leading-order chiral width

## Inputs and assumptions

All inputs are listed in the [inputs record](sigma-pp-large-mass-inputs.md): the two-body width, the charged vertex $g_{\pi^+\pi^-}=g_{K^+K^-}=B_0m_u/f_a$, the only-up closed form of the neutral vertex, $f_a=\sqrt2m_u/\kappa_u$, and the assumption that $m_\sigma\to\infty$ at fixed $f_a$ (through $\lambda$), so that the pole masses $m_i$ and normalizations $N_i\equiv N(m_i^2)$ are constants. Leading chiral order, tree level, as in the [radial-mode decay record](../finite-mixing/murayama-sigma-two-pseudoscalar-decays.md). Units: GeV.

## Method

Insert each vertex in the width, factor out the leading power of $m_\sigma$ and expand in $1/m_\sigma^2$ with `sympy`. Write $\Gamma=\Gamma_0\,(1+r_1/m_\sigma^2+r_2/m_\sigma^4+\dots)$.

## Result

**Charged channels** ($\pi^+\pi^-$, $K^+K^-$, $\delta_{ij}=0$):
$$
\Gamma_0=\frac{B_0^2m_u^2}{16\pi f_a^2\,m_\sigma}=\frac{B_0^2\kappa_u^2}{32\pi\,m_\sigma},\qquad
r_1=-(m_i^2+m_j^2),\qquad r_2=-2m_i^2m_j^2 .
$$
The width falls like $1/m_\sigma$ because the vertex does not depend on momenta. The expansion only requires $m_\sigma\gg m_i,m_j$.

**Neutral channels** (pairs of the poles $a,\pi^0,\eta,\eta'$):
$$
\Gamma_0=\frac{m_\sigma^3}{16\pi f_a^2N_iN_j(1+\delta_{ij})}=\frac{\kappa_u^2\,m_\sigma^3}{32\pi m_u^2N_iN_j(1+\delta_{ij})},\qquad
r_1=\frac{2m_i^2m_j^2f_a^2}{B_0m_uf_\pi^2}-3(m_i^2+m_j^2)
=\frac{4m_i^2m_j^2m_u}{B_0f_\pi^2\kappa_u^2}-3(m_i^2+m_j^2).
$$
The script also gives $r_2$. The factor $1/(N_iN_j)$ is the product of the squared ALP components of the two poles. The $m_\sigma^3$ growth comes from the $m_\sigma^2$ term of the vertex, i.e. from the on-shell value of $\sigma(\partial a)^2/f_a$ in the polar fields (equivalently from the scalar-potential vertex $2\lambda f_a$ in the Cartesian fields, since $2\lambda f_a^2=m_\sigma^2-B_0m_uf_\pi^2/f_a^2$). It is a property of the Peccei–Quinn sector, not of a QCD matrix element.

**Validity of the neutral expansion.** Besides $m_\sigma\gg m_i,m_j$ it requires
$$
m_\sigma^2\gg\frac{m_i^2m_j^2f_a^2}{B_0m_uf_\pi^2},
$$
which grows as $1/\kappa_u^2$. At small $\kappa_u$ this lies far above $10^3m_K$: for $\eta\eta'$ at $\kappa_u=10^{-4}$ it is about $5\times10^6$ GeV$^2$. Below this mass the neutral width is not described by $\Gamma_0$. The weak-mixing validity of the pole construction is that of the [radial-mode decay record](../finite-mixing/murayama-sigma-two-pseudoscalar-decays.md): the closed form is exact for stable simple poles, with $m_i$ and $N_i$ from the exact pole equation.

The expansion concerns only the leading-order chiral width. It says nothing about the validity of chiral perturbation theory at large $m_\sigma$; see [the pQCD-like scaling record](sigma-pp-pqcd-scaling.md). At fixed $f_a$, $\lambda\simeq m_\sigma^2/(2f_a^2)$ exceeds the tree-level unitarity bound $\lambda\le2\pi$ for $m_\sigma^2>4\pi f_a^2+B_0m_uf_\pi^2/f_a^2$ ([unitarity record](../murayama-alp-unitarity.md)).

## Verification

[`derive_sigma_pp_large_mass_chiral.py`](../../../../../scripts/derive_sigma_pp_large_mass_chiral.py) derives $\Gamma_0$, the power of $m_\sigma$, $r_1$ and $r_2$ for both classes and their form in $\kappa_u$. [Its tests](../../../../../scripts/test_derive_sigma_pp_large_mass_chiral.py) (6 tests, pass) check:

- the symbolic series against the stated leading terms and corrections;
- at $m_\sigma=10^3$ and $10^4\,m_{K^+}$ (60-digit arithmetic, test constants with $f_a=1$ GeV), the residual of the exact width minus $\Gamma_0(1+r_1/m_\sigma^2)$, divided by $\Gamma_0$, equals $r_2/m_\sigma^4+r_3/m_\sigma^6$ to a relative $10^{-3}$, and scales as $m_\sigma^{-4}$ within $5\%$;
- the closed-form width agrees with `sigma_two_pseudoscalar_width` of `scripts/implementation/only_up_decays.py` to $10^{-9}$ relative for $\pi^+\pi^-$, $K^+K^-$, $\pi^0\pi^0$, $aa$, $a\pi^0$, $\eta\eta'$ at $\kappa_u=10^{-2},10^{-4}$ and $m_\sigma=10^3,10^4\,m_{K^+}$, with pole masses and $N_i$ from the finite-mixing calculator; the truncated series is compared with it wherever $|r_1|/m_\sigma^2<0.1$ (14 neutral cases; the excluded case is $\eta\eta'$ at $\kappa_u=10^{-4}$, where $r_1/m_\sigma^2=40$ and $0.4$).

```sh
.venv/bin/python scripts/derive_sigma_pp_large_mass_chiral.py
.venv/bin/python -m unittest scripts.test_derive_sigma_pp_large_mass_chiral
```
