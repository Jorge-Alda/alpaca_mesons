---
title: Flavour projection of the perturbative-QCD amplitude for exclusive hadronic ALP decays without isospin symmetry
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Lepage:1980fj, Ball:2006wn, Khodjamirian:2004ga, RQCD:2019osh, Gan:2020aco, FlavourLatticeAveragingGroupFLAG:2024oxs]
provenance: analytical-derivation
---

# Result

At lowest order in $\alpha_s$, at leading twist and to first order in $1/f_a$, the flavour dependence of the collinear amplitude for $a\to M_1\cdots M_k$ is a sum over quark-flavour flows $\sigma$. No isospin symmetry is assumed: $m_u\neq m_d$ is kept, and every flavour component of every meson has its own distribution amplitude (DA). For $m_u\neq m_d$ the physical $\pi^0,\eta,\eta'$ are admixtures of the flavour states, so their DAs contain the corresponding flavour components. With Gegenbauer moments $a_n$ of each flavour component,
$$
\mathcal M=\sum_\sigma\sum_{n_1\dots n_k}t_\sigma^{(n_1\dots n_k)}\,W_\sigma\big[X;\omega_1^{(n_1)},\dots,\omega_k^{(n_k)}\big],
\qquad
t_\sigma^{(n_1\dots n_k)}=\int[dx]\,T_\sigma\prod_i6x_i(1-x_i)\,C^{3/2}_{n_i}(2x_i-1),
$$
where $W_\sigma$ is the product of traces of [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md), $X$ the ALP source matrix ($\mathbf 1$ for $c_{GA}$, $\{m_q,c_q^{AP}\}$, $[m_q,c_q^{VS}]$), and $\omega_H^{(n)}$ is the outgoing meson matrix $\omega_H$ with each entry multiplied by the moment $a_n$ of that flavour component ($\omega_H^{(0)}=\omega_H$). Charge conjugation of the hard amplitude gives $t_{\sigma^{-1}}^{(n)}=\eta\,(-1)^{n_1+\dots+n_k}\,t_\sigma^{(n)}$, with $\eta$ the product of the $C$ signs of the operator and of the meson matrices.

Main statements (all produced by the script):

1. **Physical neutral generators.** The flavour matrices of $\pi^0,\eta,\eta'$ are the physical generators $\lambda_{\pi^0},\lambda_\eta,\lambda_{\eta'}$ of [@Alda:2026nrd] ([extract](../../extracts/Alda:2026nrd/neutral-meson-generators.md)): the eigenvectors of the leading-order neutral mass-squared matrix, which is fixed by $m_q$ and the topological term. In the basis $\lambda_3,\lambda_8,\lambda_0$,
$$
M^2_{ij}=\tfrac12\operatorname{tr}\big(\lambda_i\,\mathbb M(\lambda_j)\big),\qquad \mathbb M(X)=B_0\{m_q,X\}+\frac{m_0^2}{N_f}\operatorname{tr}(X)\,\mathbf 1,
$$
   identical to the formula of [finite-alp-meson-mixing.md](../shared/finite-alp-meson-mixing.md) without the ALP ($\mathbb M$ is the operator $\mathbb M_a$ of [@Alda:2026nrd] at $m_a=0$). The physical generators obey $\mathbb M(\lambda_P)=m_P^2\lambda_P$, $\operatorname{tr}\lambda_P^2=2$, with the signs of [@Alda:2026nrd] (positive $uu$ entry for $\pi^0$ and $\eta$, positive $ss$ entry for $\eta'$). They are diagonal. On their diagonal entries $\mathbb M$ acts as ${\rm diag}(2B_0m_u,2B_0m_d,2B_0m_s)+\frac{m_0^2}{N_f}J$, with $J$ the matrix of ones. This gives the exact eigenvectors
$$
(\lambda_P)_{qq}=\frac{\sqrt2\,(m_P^2-2B_0m_q)^{-1}}{\big[\sum_{q'}(m_P^2-2B_0m_{q'})^{-2}\big]^{1/2}},\qquad
1=\frac{m_0^2}{N_f}\sum_q\frac1{m_P^2-2B_0m_q},
$$
   where the second equation has the three roots $m_{\pi^0}^2,m_\eta^2,m_{\eta'}^2$. With the fit inputs of [@Alda:2026nrd] ($B_0m_u=6568$, $B_0m_d=11740$, $B_0m_s=235921$ MeV$^2$, $m_0^2=0.67124$ GeV$^2$) this reproduces the displayed generators to all printed digits and $m_\eta=494.10$ MeV (test). The amplitudes below keep the entries $(\lambda_P)_{qq}$ as symbols, so every statement holds for any values of them.
2. **Isospin limit and first order in $m_d-m_u$** (derived from the matrix, not quoted). For $m_u=m_d$, $\lambda_3$ is an eigenvector with eigenvalue $2B_0m_u$, so $\lambda_{\pi^0}=\lambda_3$, and $\lambda_\eta,\lambda_{\eta'}$ have equal $uu$ and $dd$ entries. Non-degenerate perturbation theory in $\delta=m_d-m_u$ gives
$$
\lambda_{\pi^0}=\lambda_3+(m_d-m_u)\,{\rm diag}\!\Big(\frac{m_0^2+6B_0(m_s-\hat m)}{4m_0^2(m_s-\hat m)},\ \frac{m_0^2+6B_0(m_s-\hat m)}{4m_0^2(m_s-\hat m)},\ -\frac1{2(m_s-\hat m)}\Big)+\mathcal O\big((m_d-m_u)^2\big),
$$
   $\hat m=\tfrac12(m_u+m_d)$, with no first-order shift of $m_{\pi^0}^2$. For $m_0\to\infty$ this is $\lambda_3+\epsilon\lambda_8$ with $\epsilon=\sqrt3(m_d-m_u)/(4(m_s-\hat m))$, the $\pi^0$-$\eta$ angle of [@Gan:2020aco].
3. **Comparison with the printed generators of [@Gan:2020aco].** Its $2T_{\pi^0}={\rm diag}(1+\sqrt3\epsilon,-1+\sqrt3\epsilon,-2\epsilon/\sqrt3)$ has the same $ss$ entry as item 2, while the common shift of its $uu$ and $dd$ entries, $\sqrt3\epsilon$, equals the one of item 2 only for $m_0^2=3B_0(m_s-\hat m)$. At that value of $m_0^2$, Gan's isospin-limit $2T_\eta={\rm diag}(2,2,-2)/\sqrt6$ and $2T_{\eta'}={\rm diag}(1,1,2)/\sqrt3$ are exact eigenvectors of the mass matrix, and the first-order parts of all three printed generators agree with perturbation theory (checked). So the printed matrices are consistent with this mass matrix in these conventions ($\lambda=2T$; no difference of basis or normalization): they are its first-order eigenvectors at the particular value $m_0^2=3B_0(m_s-\hat m)$. The fit of [@Alda:2026nrd] gives $m_0^2=0.671$ GeV$^2$, against $3B_0(m_s-\hat m)=0.680$ GeV$^2$ from the same fit (arithmetic). The difference noted in an earlier version of this record came from comparing with the $m_0\to\infty$ limit.
4. **Odd moments and $C$.** For every flavour-diagonal component $q\bar q$ of a neutral $C$ eigenstate ($\pi^0,\eta,\eta'$; and $\rho^0,\omega,\phi$ for both polarizations), the DA is symmetric under $x\leftrightarrow1-x$, so all odd moments vanish **exactly**, for any $m_u$, $m_d$, $m_s$ and with electromagnetism. For a charged or strange meson, $C$ relates the meson to its antiparticle, $a_n(\bar H)=(-1)^na_n(H)$, and does not forbid odd moments. Isospin breaking from $m_d\neq m_u$ therefore reaches the DAs of $\pi^0,\eta,\eta'$ through the entries of $\lambda_P$ and through different even shapes of the $u\bar u$ and $d\bar d$ components. Odd moments can appear only for $\pi^\pm$, $K^\pm$, $K^0$, $\bar K^0$ (and $\rho^\pm$, $K^*$).
5. **Exact zeros.** With general flavour-dependent DAs (only the exact $C$ constraints of item 4 imposed) and general diagonal $\lambda_P$, the flavour projection vanishes for exactly those channels forbidden by charge, strangeness or $C$ (all 60 channel and coupling combinations of the table). Parity is a separate kinematic zero from [pqcd-alp-helicity-counting.md](pqcd-alp-helicity-counting.md).
6. **Isospin and $G$-parity zeros are limits.** In the isospin limit (item 2 for $\lambda_P$, $m_d=m_u$ in the sources, isospin-symmetric DAs) the projection vanishes for exactly the channels forbidden by charge, strangeness, $C$ or $G$-parity. The zeros that are lifted for $m_u\neq m_d$ are $c_{GA}\to\pi^0\pi^+\pi^-$, $3\pi^0$, $\eta\eta\pi^0$, $\eta\eta'\pi^0$, $\rho^+\pi^-$.
7. **$a\to\pi^0\pi^+\pi^-$ through $c_{GA}$, exact in $\lambda_{\pi^0}$.** With isospin-symmetric DA shapes (the sourced moments) and mesons $(1,2,3)=(\pi^0,\pi^+,\pi^-)$:
$$
\mathcal M(\pi^0\pi^+\pi^-)=\sum_{n}\Big[2\big((\lambda_{\pi^0})_{uu}+(\lambda_{\pi^0})_{dd}\big)\,t_{(2,3,1)}^{(n)}+2\operatorname{tr}\lambda_{\pi^0}\;t_{(1,3,2)}^{(n)}\Big]a_{n_1}^{\pi}a_{n_2}^{\pi}a_{n_3}^{\pi},
$$
   summed over even $n_i$, $a_0^\pi=1$. The first term is the $C$-even pair of single traces, $W_{(2,3,1)}+W_{(3,1,2)}=\operatorname{tr}(\omega_{\pi^0}\{\omega_{\pi^+},\omega_{\pi^-}\})$; the second is $\operatorname{tr}\omega_{\pi^0}\operatorname{tr}(\omega_{\pi^+}\omega_{\pi^-})$, the only word that depends on $(\lambda_{\pi^0})_{ss}$. The other double traces vanish. Both coefficients vanish for $\lambda_{\pi^0}=\lambda_3$.
8. **$a\to3\pi^0$ through $c_{GA}$, exact in $\lambda_{\pi^0}$:**
$$
\mathcal M(3\pi^0)=\sum_n\Big[2\operatorname{tr}\lambda_{\pi^0}^3\,t^{(n)}_{(2,3,1)}+\operatorname{tr}\lambda_{\pi^0}\operatorname{tr}\lambda_{\pi^0}^2\big(t^{(n)}_{(1,3,2)}+t^{(n)}_{(2,1,3)}+t^{(n)}_{(3,2,1)}\big)+\big(\operatorname{tr}\lambda_{\pi^0}\big)^3t^{(n)}_{(1,2,3)}\Big]\prod_ia^\pi_{n_i},
$$
   with $\operatorname{tr}\lambda_{\pi^0}^2=2$.
9. **First order in $m_d-m_u$ (checked limit, not the definition).** Inserting the first-order $\lambda_{\pi^0}$ of item 2 (with $S_\ell$ and $S_s$ its common $uu$, $dd$ shift and its $ss$ shift per unit of $m_d-m_u$, in this item only): $\pi^0\pi^+\pi^-$ has coefficients $4S_\ell(m_d-m_u)$ and $2(2S_\ell+S_s)(m_d-m_u)=6B_0(m_d-m_u)/m_0^2$; $3\pi^0$ has $12S_\ell(m_d-m_u)$, $6B_0(m_d-m_u)/m_0^2$ for each of the three double traces, and no triple trace. At $m_0^2=3B_0(m_s-\hat m)$ (item 3) these become $4\sqrt3\epsilon$, $\tfrac{8\sqrt3}{3}\epsilon$, $12\sqrt3\epsilon$, $\tfrac{8\sqrt3}{3}\epsilon$, the coefficients of the earlier version of this record (checked).
10. **What the charged-pion odd moments add (conjecture).** With $a_1^{\pi^+}=-a_1^{\pi^-}\neq0$ (no source), $\mathcal M(\pi^0\pi^+\pi^-)$ receives $2\big((\lambda_{\pi^0})_{uu}-(\lambda_{\pi^0})_{dd}\big)a_1^{\pi^+}\big[t_{(2,3,1)}^{(001)}-t_{(2,3,1)}^{(010)}\big]$ plus higher-moment terms. Only single-trace flows contribute, because a flow equal to its reverse (the double traces) cannot carry an odd total moment order. $C$ makes the full amplitude symmetric under exchange of the $\pi^+$ and $\pi^-$ momenta, so this term can interfere with the term of item 7. Different even shapes of the $u\bar u$ and $d\bar d$ components of $\pi^0$ (also no source) add $-2(\lambda_{\pi^0})_{dd}(a_2^{\pi^0,u}-a_2^{\pi^0,d})[t_{(2,3,1)}^{(200)}+t_{(1,3,2)}^{(200)}]$. $3\pi^0$ receives no odd-moment term (item 4), only the admixtures and the even-shape difference.
11. **ChPT comparison for $c_{GA}\to\pi^0\pi^+\pi^-$.** At first order in $m_d-m_u$, the LO ChPT amplitude (Alda:2026nrd sources with the exact ALP-meson mixing) has two pieces: a **direct** piece with $\omega_{\pi^0}=\lambda_3$, from the isovector part of the diagonal source $Y=-\mathbb M_a^{-1}(-\tfrac{m_0^2}{3}c_{GA}\mathbf 1)$, which is not proportional to $\mathbf 1$ when $m_u\neq m_d$ (kinetic and mass terms), and a **mixing** piece with the first-order part of $\lambda_{\pi^0}-\lambda_3$ of item 2, which comes only from the mass term (its kinetic part vanishes). At large $m_a$, leading power:
$$
\text{direct (mass)}\simeq\frac{4M\,c_{GA}m_0^2}{3m_a^2}(m_d-m_u),\qquad
\text{direct (kinetic)}\simeq\frac{8B_0K\,c_{GA}m_0^2}{3m_a^4}(2p\cdot p_{\pi^0}-p\cdot p_{\pi^+}-p\cdot p_{\pi^-})(m_d-m_u),
$$
$$
\text{mixing (mass)}\simeq-\frac{2M\,c_{GA}\,\hat m\,\big(m_0^2+6B_0(m_s-\hat m)\big)}{(m_s-\hat m)\,m_a^2}(m_d-m_u),
$$
   with $K=1/(6f_af_\pi)$, $M=-B_0/(6f_af_\pi)$. At $m_0^2=3B_0(m_s-\hat m)$ the mixing piece equals $-6Mc_{GA}m_0^2\hat m(m_d-m_u)/((m_s-\hat m)m_a^2)$, the expression of the earlier version (checked). Both descriptions give an amplitude proportional to $m_d-m_u$. What differs:
   - pQCD at leading power has **no direct piece**: its $c_{GA}$ source is $\mathbf 1$, which has no isovector part. The ChPT direct piece corresponds to a power correction in pQCD.
   - In ChPT the mixing piece is suppressed by $\hat m/(m_s-\hat m)$ relative to the direct one, because the identity part of the ChPT source drops out of the kinetic term and the remaining source is proportional to $m_q$. In pQCD the mixing piece is the leading term.
   - pQCD has the extra double-trace word $\operatorname{tr}\omega_{\pi^0}\operatorname{tr}(\omega_{\pi^+}\omega_{\pi^-})$, which LO ChPT does not have, and the odd-moment and even-shape terms of item 10, which have no LO ChPT counterpart.
12. **Same flavour invariants as ChPT.** The LO ChPT $a\to3P$ tensors are the $C$-even single-trace words, the pair labelled by the meson $b$ not next to $X$ having coefficients $K(m_a^2-3p\cdot p_b)$ (kinetic) and $M$ (mass term). The ALP-meson mixing matrix is $\mathcal C=-B_0\{m_q,c_q^{AP}\}-\frac{m_0^2}{N_f}c_{GA}\mathbf 1$. The words are multilinear in the meson matrices, so the admixtures and the flavour-dependent moments do not leave this span: the pQCD amplitude is in the span of the ChPT single-trace words plus the multi-trace words.
13. **Chirality-suppressed couplings.** $\{m_q,c_q^{AP}\}$ with an isoscalar coupling $c^{AP}_u=c^{AP}_d$ gives $\pi^0\pi^+\pi^-$ with flavour coefficients such as $4c^{AP}_u\big((\lambda_{\pi^0})_{uu}m_u+(\lambda_{\pi^0})_{dd}m_d\big)$ and one term with $c^{AP}_sm_s(\lambda_{\pi^0})_{ss}$; all vanish in the isospin limit. An isovector coupling $c^{AP}_u\neq c^{AP}_d$ conserves isospin and gives $3\pi$ also for $m_u=m_d$. $[m_q,c_q^{VS}]$ has no diagonal entries, so $a\to\pi\pi$ vanishes for every $m_u$, $m_d$; its two-body channels are $K\pi$, $K\eta$, $K\eta'$ with the ChPT word $\operatorname{tr}([m_q,c_q^{VS}]\{\omega_i,\omega_j\})$.

Script: [`scripts/derive_alp_pqcd_flavour_projection.py`](../../../scripts/derive_alp_pqcd_flavour_projection.py); tests: [`scripts/test_alp_pqcd_flavour_projection.py`](../../../scripts/test_alp_pqcd_flavour_projection.py).

```text
.venv/bin/python scripts/derive_alp_pqcd_flavour_projection.py                                   # about 30 s
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_flavour_projection.py           # about 60 s
```

# Conventions and units

- Quark flavour order $(u,d,s)$; $m_q={\rm diag}(m_u,m_d,m_s)$ symbolic (values at $\overline{\rm MS}$, $\mu=2$ GeV are in [pqcd-isospin-breaking-inputs.md](pqcd-isospin-breaking-inputs.md)). The script calls $\hat m$ `m_ell` and $m_d-m_u$ `delta`. Numbers enter only as arguments of `numerical_physical_generators(B0 m_u, B0 m_d, B0 m_s, m_0^2)`.
- Generators as in [@Alda:2026nrd]: $\Phi=\sum_P\lambda_PP$, $\operatorname{tr}(\lambda_i\lambda_j)=2\delta_{ij}$, $\lambda_3={\rm diag}(1,-1,0)$, $\lambda_8={\rm diag}(1,1,-2)/\sqrt3$, $\lambda_0=\sqrt{2/3}\,\mathbf 1$ ([neutral-meson-matrices.md](../../nlo/neutral-meson-matrices.md)); $\lambda=2T$ relative to the generators $T$ of [@Gan:2020aco]. $\omega$, $\phi$ use ${\rm diag}(1,1,0)$ and $\sqrt2\,{\rm diag}(0,0,1)$ with the angle $\theta_V$, as before.
- Outgoing meson matrix $\omega=\lambda^\dagger$ ([chi-minus-meson-source-convention.md](../shared/chi-minus-meson-source-convention.md)): row index antiquark flavour, column index quark flavour. Under $C$: $P\to P^T$, $V\to-V^T$.
- DA of a flavour component: $\phi(x)=6x(1-x)\sum_na_nC^{3/2}_n(2x-1)$, $a_0=1$, $x$ the momentum fraction of the quark ([pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md)). Moments are truncated at $n=2$ in the script; every statement on zeros holds order by order in $n$.
- Flow labels as in the hard-scattering record: $(2,3,1)$ has word $\operatorname{tr}(\omega_1\omega_2\omega_3)$, $(1,3,2)$ has $\operatorname{tr}\omega_1\operatorname{tr}(\omega_2\omega_3)$, $(1,2,3)$ has $\operatorname{tr}\omega_1\operatorname{tr}\omega_2\operatorname{tr}\omega_3$. In the script a $C$-even pair is named by the first of its two flows, e.g. `t_{(2,3,1)}^{(000)}` for the pair $(2,3,1)$, $(3,1,2)$. The names do not depend on the mesons, so the same hard coefficient appears in different channels with the same slot order (used for the $K\bar K\pi$ relations). For a quark vertex the ALP vertex is object $0$ and the name lists $(\sigma(0),\sigma(1),\dots)$.
- `meson(name, include_mixing=True)` uses $\lambda_P$ with symbolic entries; `include_mixing=False` uses their isospin-limit form ($\lambda_{\pi^0}=\lambda_3$, equal $uu$ and $dd$ entries of $\lambda_\eta,\lambda_{\eta'}$), used only for limit checks. The hard-scattering and convolution scripts use the default (symbolic $\lambda_P$, and numerical $\lambda_P$ from `numerical_physical_generators` in the convolution).

# Inputs

1. **Source matrices and operator parities** ([pqcd-alp-helicity-counting.md](pqcd-alp-helicity-counting.md), step 5); invariants $c_{GA}$, $c_q^{AP}$, $c_q^{VS}$ defined in [alp-general-chiral-redefinition-invariants.md](../shared/alp-general-chiral-redefinition-invariants.md) [@Alda:2026nrd].
2. **Collinear factorization** ([pqcd-collinear-factorization.md](pqcd-collinear-factorization.md)) [@Lepage:1980fj], and the $C$ relation $T_{\sigma^{-1}}(x)=\eta\,T_\sigma(1-x)$ of the hard amplitude ([pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md), item 6).
3. **Leading-twist DA definition** ([pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md)) [@Ball:2006wn]: nonlocal matrix elements of $\bar q(z)\gamma^\mu\gamma_5[z,-z]q(-z)$ (pseudoscalars), $\bar q\gamma^\mu q$ and $\bar q\sigma^{\mu\nu}q$ (longitudinal and transverse vectors), with the Fourier factor $e^{i(2x-1)p\cdot z}$.
4. **Neutral mass matrix and physical generators**: leading Lagrangian and topological term ([lo-topological-action.md](../../extracts/Alda:2026nrd/lo-topological-action.md)), quark spurion $\chi_0=2B_0m_q$ ([appendix-a-expansion.md](../../extracts/Alda:2026nrd/appendix-a-expansion.md)), quadratic blocks ([finite-alp-meson-mixing.md](../shared/finite-alp-meson-mixing.md)), and the generators, sign convention and fit inputs of [neutral-meson-generators.md](../../extracts/Alda:2026nrd/neutral-meson-generators.md) [@Alda:2026nrd].
5. **$\epsilon$ and the printed $T_{\pi^0},T_\eta,T_{\eta'}$** ([extract](../../extracts/Gan:2020aco/pi0-eta-etaprime-mixing-leading-order.md)) [@Gan:2020aco]: used only in the comparison of item 3 and the limit checks.
6. **Odd moments** ([pqcd-isospin-breaking-inputs.md](pqcd-isospin-breaking-inputs.md), [pqcd-da-inputs-pseudoscalar-kaon.md](pqcd-da-inputs-pseudoscalar-kaon.md)): $a_1^\pi=0$ only in the isospin limit [@Ball:2006wn; @Khodjamirian:2004ga; @RQCD:2019osh]; $a_1^K$ sourced only as an isospin average; $a_1^{\pi^\pm}$ for $m_d\neq m_u$ and $a_1^{K^+}-a_1^{K^0}$ have no source.
7. **ChPT flavour structure**: LO $a\to3P$ tensors ([alp-three-meson-amplitudes-widths.md](../three-pseudoscalar/alp-three-meson-amplitudes-widths.md), [alp-phi3-lo-chipt-derivation.md](../three-pseudoscalar/alp-phi3-lo-chipt-derivation.md)); sources $\widehat c_q^A=-\mathbb M_a^{-1}(\mathcal C)$, $\widehat c_q^P=-c_q^{AP}-\mathbb M_a^{-1}(\mathcal C)$ with $\mathbb M_a(X)=B_0\{m_q,X\}+\frac{m_0^2}{N_f}\operatorname{tr}(X)\mathbf 1-m_a^2X$ ([alp-finite-mixing-three-pion-amplitudes.md](../three-pseudoscalar/alp-finite-mixing-three-pion-amplitudes.md), [finite-alp-meson-mixing.md](../shared/finite-alp-meson-mixing.md)); two-meson words ([alp-flavour-violating-two-pseudoscalar-amplitudes.md](../two-pseudoscalar/alp-flavour-violating-two-pseudoscalar-amplitudes.md)).

# Assumptions and approximations

- **Lowest order in $\alpha_s$, leading twist, one ALP vertex** (approximation). Gluonic Fock states of $\eta,\eta'$ are not included.
- **$\lambda_P$ from the leading-order chiral mass matrix** (approximation of [@Alda:2026nrd]: quark masses and topological term only). The amplitudes of items 7 and 8 do not depend on this, since they are written for any diagonal $\lambda_{\pi^0}$; the values of the entries do.
- **Decay constants of the flavour components** are not part of this script; they multiply the flavour matrices in the convolution ([pqcd-alp-da-convolution.md](pqcd-alp-da-convolution.md)). The amplitudes of items 7 and 8 are written with one DA normalization per meson.
- **Not included** (no source): isospin breaking in decay constants ($f_{\pi^+}$ against $f_{\pi^0}$), $\rho$-$\omega$ mixing, electromagnetic corrections to the DAs.
- **Weak interactions** are neglected; they are the only part of the Standard Model that violates $C$.
- The coupling matrices commute with the electric charge; the $d$-$s$ entry is a complex symbol. The hard coefficients $t_\sigma^{(n)}$ are free symbols: the script decides zeros and flavour coefficients, not magnitudes.

# Sourced inputs, exact zeros and conjectures

The central value uses only sourced inputs. Three cases must be kept apart:

| Quantity | Status | Central value | Uncertainty budget |
|---|---|---|---|
| odd moments of the $q\bar q$ components of $\pi^0,\eta,\eta'$ ($\rho^0,\omega,\phi$) | **exactly zero by $C$** (derived here, Step 1), for any quark masses | $0$ | not varied |
| $a_n(\bar H)=(-1)^na_n(H)$ | exact ($C$) | imposed | not varied |
| entries of $\lambda_{\pi^0},\lambda_\eta,\lambda_{\eta'}$ | eigenvectors of the LO mass matrix; inputs $B_0m_q$, $m_0^2$ sourced [@Alda:2026nrd] (or $m_q$ from [@FlavourLatticeAveragingGroupFLAG:2024oxs] with a value of $B_0$) | from the eigenvectors | through the inputs (task 4.3) |
| $a_1^K$, $a_2^\pi$, $a_2^K$, $\eta^{(\prime)}$ moments | sourced, isospin averages | isospin-symmetric values | varied within the sourced ranges |
| $a_1^{\pi^\pm}$ (and $a_3^{\pi^\pm}$, $a_1^{\rho^\pm}$) for $m_d\neq m_u$ | **no source**; the sources state only $a_1^\pi=0$ in the isospin limit | $0$ (the isospin-limit value, not a statement that it is zero for $m_u\neq m_d$) | conjecture parameter, must be varied |
| $a_n^{K^+}-a_n^{K^0}$, $a_n^{H,u}-a_n^{H,d}$ (even shapes of neutral mesons) | no source | $0$ | conjecture parameters, must be varied |

So the zero of $a_1^{\pi^0}$ is a theorem, while the zero of $a_1^{\pi^+}$ in the central value is only the absence of a sourced value.

# Method (steps executed by the script)

1. **$C$ and DA symmetry.** With explicit Dirac matrices and $C=i\gamma^2\gamma^0$, the transformation $q\to C\bar q^T$, $\bar q\to q^TR$ ($R=\gamma^{0*}C^\dagger\gamma^0$, computed) and the minus sign from reordering the two fermion fields give $\bar q_a(z)\Gamma q_b(-z)\to\eta_\Gamma\,\bar q_b(-z)\Gamma q_a(z)$ with $\eta_\Gamma=+1$ for $1$, $i\gamma_5$, $\gamma^\mu\gamma_5$ and $-1$ for $\gamma^\mu$, $\sigma^{\mu\nu}$. The Wilson line transforms into the line of the reflected path. For a flavour-diagonal component ($a=b$) of a neutral meson with $C|H\rangle=\eta_H|H\rangle$, $\langle H|O(z)|0\rangle=\eta_H\eta_\Gamma\langle H|O(-z)|0\rangle$. The script checks that $z\to-z$ in $e^{i(2x-1)p\cdot z}$ equals $x\to1-x$, so $\phi(x)=\eta_H\eta_\Gamma\,\phi(1-x)$. For $\pi^0,\eta,\eta'$ with $\gamma^\mu\gamma_5$, and for $\rho^0,\omega,\phi$ with $\gamma^\mu$ or $\sigma^{\mu\nu}$, $\eta_H\eta_\Gamma=+1$. Solving $\phi(x)=\phi(1-x)$ for the Gegenbauer expansion to $n=4$ gives $a_1=a_3=0$. For $a\neq b$, $C$ maps $H$ to $\bar H$ and gives $\phi_{\bar H}(x)=\phi_H(1-x)$, i.e. $a_n(\bar H)=(-1)^na_n(H)$. The physical $\pi^0$ stays a $C$ eigenstate for $m_u\neq m_d$ because the mass terms $m_q\bar qq$ are $C$-even (row "1" of the table), so the QCD and QED Hamiltonian commutes with $C$ for any diagonal mass matrix.
2. **Physical neutral generators.** Builds $M^2$ in the basis $\lambda_3,\lambda_8,\lambda_0$ from $\mathbb M$, checks that it equals the same operator on the diagonal entries after the orthogonal change of basis, checks the exact eigenvector of item 1 (the residual $\mathbb M(\lambda_P)-m_P^2\lambda_P$ is proportional to the secular function, and $\operatorname{tr}\lambda_P^2=2$), checks that $\lambda_3$ is an eigenvector at $m_u=m_d$, solves the eigenvalue equation at first order in $m_d-m_u$ (item 2), and compares with the printed generators of [@Gan:2020aco] (item 3).
3. **Sources.** Prints the three source matrices and checks $\mathcal C+B_0\{m_q,c_q^{AP}\}+\frac{m_0^2}{N_f}c_{GA}\mathbf 1=0$.
4. **ChPT words.** Expands the ChPT tensors with non-commuting symbols and assigns each word to its flow (item 12); expands $\widehat c_q^A$ and $\{\widehat c_q^P,m_q\}$ in $1/m_a^2$.
5. **Channel table.** For each channel and coupling it forms every $C$-even combination $W_\sigma+\eta(-1)^{|n|}W_{\sigma^{-1}}$ with the moment matrices (a flow equal to its reverse contributes only if $\eta(-1)^{|n|}=+1$), with symbolic diagonal entries of $\lambda_P$, and tests each combination for zero exactly (polynomial test; for $\theta_V$ the remainder modulo $\cos^2+\sin^2-1$). The isospin limit replaces the entries of $\lambda_P$ by their isospin-limit form (item 2), sets $m_d=m_u$, and replaces each $d$-component moment by the $u$-component one, $a_n^{\pi^+}$ by $a_n^{\pi^0,u}$ (odd: $0$), $a_n^{K^0}$ by $a_n^{K^+}$, and similarly for vectors. Independently, the quantum numbers give the reasons: charge, strangeness, and $C$ or $G$-type parities ($G$ for isospin, and its V-spin and U-spin analogues) when the source and all meson matrices are eigenstates.
6. **$a\to\pi^0\pi^+\pi^-$, $3\pi^0$ through $c_{GA}$.** Amplitudes of items 7 and 8, coefficients of $a_1^{\pi^+}$ and of $a_2^{\pi^0,u}-a_2^{\pi^0,d}$ (item 10), and the first-order limit (item 9).
7. **$c_q^{AP}\to\pi^0\pi^+\pi^-$** with $c^{AP}_u=c^{AP}_d$ (item 13).
8. **ChPT $c_{GA}\to\pi^0\pi^+\pi^-$.** Solves $\mathbb M_a(Y)=-\frac{m_0^2}{3}c_{GA}\mathbf 1$ exactly, builds the kinetic word sum $K\sum_b(m_a^2-3p\cdot p_b)W_b[Y]$ and the mass word sum $M\sum_bW_b[\{Y,m_q\}]$, sets $m_{u,d}=\hat m\mp\tfrac12(m_d-m_u)$, and extracts the coefficient of $m_d-m_u$ for $\omega_{\pi^0}=\lambda_3$ (direct) and for the first-order part of $\lambda_{\pi^0}-\lambda_3$ (mixing); then the large-$m_a$ expansion (item 11).

# Channel table (script output)

"Zero" means zero for general flavour-dependent DAs and general diagonal $\lambda_P$; "limit" means zero only in the isospin limit.

| channel | $c_{GA}$ | $c_q^{AP}$ | $c_q^{VS}$ |
|---|---|---|---|
| $\pi^+\pi^-$, $\pi^0\pi^0$ | parity | parity | zero (no diagonal entries) |
| $K^0\pi^0$, $K^0\eta$ | zero (strangeness), parity | parity | allowed, $\propto c^{VS}_{ds}(m_d-m_s)$ |
| $\pi^0\pi^+\pi^-$, $3\pi^0$ | limit ($G$): through $\lambda_{\pi^0}-\lambda_3$, $a_1^{\pi^+}$, $a_2^{\pi^0,u}-a_2^{\pi^0,d}$ | allowed | zero, parity |
| $\pi^+\pi^0\pi^0$ | zero (charge) | zero (charge) | zero |
| $K\bar K\pi$ (four charge states) | allowed; $I=0$ relations broken through $\lambda_{\pi^0}-\lambda_3$ and by $a_1^{K^+}\neq a_1^{K^0}$ | allowed | zero, parity |
| $K^+\pi^-\pi^0$ | zero (strangeness) | allowed, needs $c^{AP}_{ds}$ | parity |
| $\eta\pi^0\pi^0$, $\eta\pi^+\pi^-$ | allowed | allowed | zero, parity |
| $\eta\eta\pi^0$, $\eta\eta'\pi^0$ | limit ($G$): nonzero in the central value only through the isospin-breaking parts of $\lambda_P$ | allowed | zero, parity |
| $\rho^0\pi^0$, $\rho^0\eta$ | zero ($C$) | zero ($C$) | zero, parity |
| $\rho^+\pi^-$ | limit ($G$): only through $a_1^{\rho^+}$, $a_1^{\pi^+}$; central value $0$ | allowed | zero, parity |
| $K^{*+}K^-$ | allowed (V-spin $G$ is broken by the sourced $a_1^K$, $a_1^{K^*}$ and $m_s\neq m_u$) | allowed | zero, parity |

For $K\bar K\pi$: in the isospin limit $\mathcal M(K^+K^-\pi^0)=-\mathcal M(K^0\bar K^0\pi^0)=\mathcal M(K^+\bar K^0\pi^-)/\sqrt2$ term by term.

# New notation (needs user approval)

- $t_\sigma^{(n_1\dots n_k)}$: Gegenbauer projection of the hard amplitude $T_\sigma$ of flow $\sigma$ (definition in the Result).
- $\omega_H^{(n)}$: meson matrix with each flavour entry multiplied by the moment $a_n$ of that component.
- $a_n^{H,q}$: Gegenbauer moment of the $q\bar q$ component of a neutral meson $H$ (e.g. $a_2^{\pi^0,u}$).

No symbol is introduced for the neutral mixing: the physical generators $\lambda_P$, their entries $(\lambda_P)_{qq}$ and the masses $m_P^2$ are those of [@Alda:2026nrd]. $\mathbb M$ (no $a$ index) denotes Alda's $\mathbb M_a$ at $m_a=0$.

# Undecided

- Sizes of the conjectured inputs $a_1^{\pi^\pm}$, $a_n^{K^+}-a_n^{K^0}$, $a_n^{H,u}-a_n^{H,d}$, and of $\rho$-$\omega$ mixing (the only isospin breaking in $\rho^+\pi^-$ besides odd moments).
- Decay constants of the flavour components of $\pi^0$ in the convolution (one normalization per meson is used here).
- The values of $t_\sigma^{(n)}$ beyond the asymptotic DA, and the relative sign and size of the mixing and odd-moment terms of $a\to\pi^0\pi^+\pi^-$ (tasks 3.1, 3.2).
- Whether the odd-moment words map onto specific higher-order ChPT operators.
- The gluonic components of $\eta,\eta'$: singlet and $C$-even, so they cannot evade the $C$ zeros, but they can add to allowed channels and, through the admixtures in $\lambda_{\pi^0}$, to $a\to3\pi$.
- Resolved (tasks 3.1, 3.2): the downstream scripts ([pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md), [pqcd-alp-da-convolution.md](pqcd-alp-da-convolution.md)) no longer call `include_mixing=False`; the isospin limit enters there only as a limit check. The relative sign and size of the mixing and odd-moment terms of $a\to\pi^0\pi^+\pi^-$ are given in [pqcd-alp-da-convolution.md](pqcd-alp-da-convolution.md) (the odd-moment term as a function of $a_1^{\pi^+}$).

# Verification

- `.venv/bin/python scripts/derive_alp_pqcd_flavour_projection.py` prints Steps 1 to 8 (about 30 s).
- `.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_flavour_projection.py`: 41 tests, all passing (2026-11-29). They cover:
  - Step 1: the $C$ signs of the five Dirac structures, $a_1=a_3=0$ for neutral mesons, $a_n(\bar H)=(-1)^na_n(H)$, and that dropping the $C$ constraint on the $\rho^0$ DA would remove the $\rho^0\pi^0$ zero;
  - mass matrix: entries against the formula of [finite-alp-meson-mixing.md](../shared/finite-alp-meson-mixing.md), equality with the form on diagonal entries, the exact eigenvector (symbolic and at a numerical root), reproduction of the generators and of $m_\eta$ of [@Alda:2026nrd] from its fit inputs, the first-order $\lambda_{\pi^0}$ (eigenvalue equation to second order, no mass shift, $m_0\to\infty$ limit $\lambda_3+\epsilon\lambda_8$), the comparison with [@Gan:2020aco] of item 3, and the isospin-limit generators;
  - exact zeros: charge (generic neutral source), strangeness, $C$ for $\rho^0\pi^0$ and $\rho^0\eta$ with general $\lambda_P$ and flavour-dependent moments;
  - $a\to\pi\pi$: parity, the $c_q^{VS}$ zero for $m_u\neq m_d$ and in the limit, the $K\pi$ word against ChPT;
  - $a\to3\pi$: nonzero for $m_u\neq m_d$ and zero in the limit; the exact coefficients of items 7 and 8; the first-order limit of item 9 and the earlier coefficients at $m_0^2=3B_0(m_s-\hat m)$; the $a_1^{\pi^+}$ term and its limit; no odd-moment term for $3\pi^0$; $c_q^{AP}$ with isoscalar coupling;
  - $a\to K\bar K\pi$: allowed; $I=0$ relations exact in the limit, broken through $\lambda_{\pi^0}-\lambda_3$ and by $a_1^{K^+}\neq a_1^{K^0}$;
  - $G$-parity-violating cases: $\eta\eta\pi^0$ (from the admixtures; zero in the limit) and $\rho^+\pi^-$ (only from conjectured odd moments; zero in the central value and in the limit);
  - table: zero exactly when charge, strangeness or $C$ forbids (60 combinations); zero in the limit exactly when one of these or $G$-parity forbids; the set of lifted $G$ zeros;
  - parity rule against [pqcd-alp-helicity-counting.md](pqcd-alp-helicity-counting.md);
  - ChPT: mixing-matrix identity, word decomposition, large-$m_a$ sources, the direct and mixing pieces of $c_{GA}\to3\pi$ and their vanishing for $m_d=m_u$, the leading mixing piece and its value at $m_0^2=3B_0(m_s-\hat m)$, and the absence of a direct piece in pQCD.
- Counting-rule and helicity-counting tests (`-p "test_alp_pqcd_[ch][oe]*.py"`, 34 tests), DA-convolution tests (13 tests) and hard-scattering tests (21 tests, about 9 minutes; its $\eta$ check now accepts the entries of $\lambda_\eta$ as free symbols) pass with this version.
