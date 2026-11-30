---
title: Convolution of flavour-dependent meson distribution amplitudes with the lowest-order hard-scattering amplitude of a -> P1 P2 P3
status: numerical
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Lepage:1980fj, Ball:2006wn, RQCD:2019osh, Feldmann:1998vh, Kroll:2002nt, FlavourLatticeAveragingGroupFLAG:2024oxs, Khodjamirian:2004ga]
provenance: numerical-computation
---

# Result

At leading twist, leading power and order $\alpha_s^3$, with $T_\sigma$ taken unchanged from [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md). No isospin symmetry is assumed: $\pi^0,\eta,\eta'$ are the physical generators $\lambda_P$ of Alda:2026nrd computed from explicit $m_u$, $m_d$, $m_s$, $B_0$, $m_0^2$, every flavour component has its own distribution amplitude, and odd moments are explicit parameters (revision of task 3.2, 2026-11-29).

1. **Convergence for amplitudes that vanish linearly.** With $\phi=6x(1-x)$ at $s_{12}=s_{13}=s_{23}=m_a^2/3$:
$$
\frac{m_a^2f_a}{\alpha_s^3c_{GA}}\int[dx]\,\phi\phi\phi\,T_{(2,3,1)}=-1257.4968236,\qquad
\frac{m_a^2f_a}{\alpha_s^3c_{GA}}\int[dx]\,\phi\phi\phi\,T_{(1,3,2)}=-110.277601,
$$
   stable to $10^{-10}$ and $4\times10^{-8}$ relative between 64 and 96 points per variable. This agrees with, and sharpens, the values $-1257.50$ and $\simeq-110.3$ of the $T_H$ record. Every diagram of the flows $(2,3,1)$ and $(1,3,2)$ converges separately ($p<2k$ at all 26 corners); the other flows follow from these by renaming and charge conjugation. With the cut $x_i\in[\delta,1-\delta]$ the result tends to the uncut value linearly in $\delta$ ($-1173.8$, $-1248.9$, $-1256.6$, $-1257.41$ for $\delta=10^{-2},\dots,10^{-5}$).
2. **Power divergence for an amplitude that does not vanish at the end points.** For the flat amplitude $\phi=1$, the flow sums have corners with $p=k+1$ ($k$ the number of momentum fractions that go to an end point together). In flow $(2,3,1)$ these are the corners where all three fractions are at end points, except the two with all quarks (or all antiquarks) soft. In flow $(1,3,2)$ they include the two-fraction corners $(x_2,x_3)\to(0,1)$ and $(1,0)$, where both ends of quark line $L_2$ are soft. A corner with $p=k+1$ gives a power divergence $1/\delta$. With the cut $\delta$:
   - flow $(2,3,1)$: $\delta\cdot I=-52.0,-21.8,-8.73,-5.34,-4.65$ for $\delta=10^{-2},\dots,10^{-6}$, so $I\propto1/\delta$ with large logarithmic corrections;
   - flow $(1,3,2)$: $\delta\cdot I=-10.8,-21.1,-30.9,-40.0,-49.0$, which grows by about $9$ per decade, so $I\propto\ln(1/\delta)/\delta$.

   The leading-twist description therefore requires distribution amplitudes that vanish at the end points. The asymptotic and Gegenbauer forms satisfy this. The statement in [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md), item 5, has been corrected accordingly.
3. **Dependence on $a_2$.** At $(s_{12},s_{23})/m_a^2=(0.5,0.2)$, with the same $a_2$ for all mesons and flavour components and no odd moments, the amplitude relative to the asymptotic one is:

| $a_2$ | $0.106$ | $0.116$ | $0.17$ | $0.25$ | $0.40$ |
|---|---|---|---|---|---|
| $K^+K^-\pi^0$ | $1.404$ | $1.447$ | $1.694$ | $2.110$ | $3.063$ |
| $\eta\pi^+\pi^-$ | $1.426$ | $1.472$ | $1.737$ | $2.188$ | $3.240$ |

   The amplitude is a cubic polynomial in $a_2$ (one factor per meson), so the width changes by a factor $\simeq2$ between the lattice value [@RQCD:2019osh] and the sum-rule value [@Ball:2006wn] at $\mu=2$ GeV. This is a central-value issue, in line with [pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md).
4. **Small invariant mass of two mesons: a pole in every pair.** Near each edge $s_{ij}\to0$ of the massless Dalitz plane the amplitude grows as $m_a^2/s_{ij}$, **for all three pairs**, as predicted by the flavour rule of [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md), item 8 (in $B\to3\pi$ only the opposite-charge pair has the pole, [pqcd-b-decay-dalitz-edge-divergence-and-matching.md](pqcd-b-decay-dalitz-edge-divergence-and-matching.md)). With the other two invariants equal, $y_{ij}\mathcal M\,m_a^2f_a/(\alpha_s^3c_{GA})$ in GeV$^3$ for $y_{ij}=s_{ij}/m_a^2=10^{-2},10^{-3},10^{-4}$ (Ball:2006wn set at 2 GeV, Alda:2026nrd fit for $\lambda_P$, $a_1^{\pi^+}=0$):

| channel | pair | $y=10^{-2}$ | $10^{-3}$ | $10^{-4}$ |
|---|---|---|---|---|
| $\pi^0\pi^+\pi^-$ | $\pi^0\pi^\pm$ | $-9.961\times10^{-3}$ | $-8.594\times10^{-3}$ | $-8.386\times10^{-3}$ |
| $\pi^0\pi^+\pi^-$ | $\pi^+\pi^-$ | $-1.5649\times10^{-2}$ | $-1.4593\times10^{-2}$ | $-1.4437\times10^{-2}$ |
| $3\pi^0$ | any | $-3.556\times10^{-2}$ | $-3.177\times10^{-2}$ | $-3.120\times10^{-2}$ |
| $K^+K^-\pi^0$ | $K^+K^-$ | $-0.4173$ | $-0.3658$ | $-0.3582$ |
| $K^+K^-\pi^0$ | $K^\pm\pi^0$ | $-0.4264$ | $-0.3747$ | $-0.3671$ |
| $K^+\bar K^0\pi^-$ | $K^+\bar K^0$ | $-0.5748$ | $-0.5021$ | $-0.4915$ |
| $K^+\bar K^0\pi^-$ | $K^+\pi^-$, $\bar K^0\pi^-$ | $-0.5990$ | $-0.5267$ | $-0.5161$ |
| $\eta\pi^+\pi^-$ | $\eta\pi^\pm$ | $-0.4703$ | $-0.4074$ | $-0.3979$ |
| $\eta\pi^+\pi^-$ | $\pi^+\pi^-$ | $-0.6737$ | $-0.6219$ | $-0.6143$ |

   $y\mathcal M$ tends to a nonzero constant in every row (quadrature errors below $2\times10^{-7}$ GeV$^3$), so each pair has a simple pole with finite residue; $|\mathcal M|^2\propto m_a^4/s_{ij}^2$ and the integral of $|\mathcal M|^2$ over the massless Dalitz plane diverges as $m_a^2/s_{\rm min}$. With $y_{\min}=\min_{ij}s_{ij}/m_a^2$, the fraction of $\int|\mathcal M|^2\,ds_{12}\,ds_{23}$ (over $y_{\min}>y_{\rm low}$) that comes from $y_{\rm low}<y_{\min}<0.1$ is:

| $y_{\rm low}$ | $0.05$ | $0.01$ | $0.001$ |
|---|---|---|---|
| $K^+K^-\pi^0$ | $0.58$ | $0.90$ | $0.986$ |
| $\eta\pi^+\pi^-$ | $0.61$ | $0.92$ | $0.990$ |
| $\pi^0\pi^+\pi^-$ | $0.61$ | $0.93$ | $0.991$ |

   The leading-power width, including the isospin-breaking $a\to3\pi$, is dominated by the region where two mesons have a small invariant mass, which is outside the factorized description (spec scenario "Soft sub-system"). Since all three edges carry a pole, the two-meson description of tasks 4.1–4.2 is needed at every edge of the Dalitz plane, including the $\pi^0\pi^\pm$, $\pi^0\pi^0$, $K\pi$ and $\eta\pi$ pairs, not only the opposite-charge pair.
5. **Scaling.** At fixed $s_{ij}/m_a^2$ and fixed $\alpha_s$, $d\ln|\mathcal M|/d\ln m_a=-2.0000000000$ for $m_a=2$–$8$ GeV, for $K^+K^-\pi^0$ and for $\pi^0\pi^+\pi^-$, i.e. $\mathcal M\propto(c_{GA}/f_a)\,m_a^{-2}\prod_if_i$ as required by the counting rule with $N=6$ ([pqcd-alp-counting-rule-derivation.md](pqcd-alp-counting-rule-derivation.md)). The scaling is not put in by hand: $T_\sigma$ is evaluated at the dimensionful $s_{ij}$. The isospin-breaking factor of $a\to3\pi$ does not depend on $m_a$.
6. **Selection rules without isospin symmetry.**
   - Exact zeros: $\pi^+\pi^0\pi^0$ (charge) and $K^+\pi^-\pi^0$ (strangeness) are exactly zero, also with odd moments $a_1^{\pi^+}$, $a_1^{K^0}\neq a_1^{K^+}$. An odd moment of a flavour-diagonal component of $\pi^0,\eta,\eta'$ is rejected by the code ($C$).
   - $\pi^0\pi^+\pi^-$, $3\pi^0$, $\eta\eta\pi^0$ are nonzero for $m_u\neq m_d$ and vanish (below $10^{-12}$ relative to $K^+K^-\pi^0$) for $m_u=m_d$, where the code gives $\lambda_{\pi^0}=\lambda_3$ to $10^{-12}$ and equal $uu$, $dd$ entries of $\lambda_\eta$. $\pi^0\pi^+\pi^-$ is linear in $m_d-m_u$ (ratio $2.000$ between $m_d-m_u=0.1$ and $0.05$ MeV at fixed $\hat m$; the linear extrapolation to the full $m_d-m_u$ agrees with the exact value to $10^{-3}$). At $m_u=m_d$ an odd moment $a_1^{\pi^+}\neq0$ alone makes $\pi^0\pi^+\pi^-$ nonzero, so the limit needs both $m_d-m_u\to0$ and no odd moment.
   - **$\eta\eta'\pi^0$ vanishes also for $m_u\neq m_d$** (to $10^{-15}$) when all flavour components share one distribution amplitude shape and one decay constant. Reason (derived in Step 1 of the script, SymPy): for the three eigenvectors of the leading-order mass matrix, $(\lambda_P)_{qq}\propto1/(m_P^2-2B_0m_q)$; partial fractions in the eigenvalues and the secular equation $\sum_q1/(m_P^2-2B_0m_q)=N_f/m_0^2$ (the same for every root) give $\sum_q(\lambda_{\pi^0})_{qq}(\lambda_\eta)_{qq}(\lambda_{\eta'})_{qq}=0$, so the single-trace word vanishes, and $\operatorname{tr}(\lambda_P\lambda_Q)=2\delta_{PQ}$ removes the double-trace words. This zero is specific to the leading-order eigenvectors (for general $\lambda_P$ the word is nonzero, [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md), item 6). $\eta\eta'\pi^0$ becomes nonzero through different even shapes of the flavour components (test with $a_2^{\pi^0,u}=0.20$, a conjecture) or flavour-dependent decay constants, neither of which has a source.
   - The $I=0$ relations $A(K^+K^-\pi^0)=-A(K^0\bar K^0\pi^0)=A(K^+\bar K^0\pi^-)/\sqrt2$ hold (to $10^{-12}$) for $m_u=m_d$, also with the sourced $a_1^K\neq0$, and are broken for $m_u\neq m_d$ through $\lambda_{\pi^0}$: with the Alda:2026nrd fit, $A(K^+K^-\pi^0)+A(K^0\bar K^0\pi^0)$ is $1.4$–$1.7\%$ of $A(K^+K^-\pi^0)$ (channel table).
   - $\eta'\eta'\eta'$, $3\pi^0$ are symmetric under exchange of mesons, $\eta\pi^0\pi^0$ under exchange of the two $\pi^0$. $\pi^0\pi^+\pi^-$ is symmetric under exchange of the $\pi^+$ and $\pi^-$ momenta ($s_{12}\leftrightarrow s_{13}$) also with $a_1^{\pi^+}\neq0$, as required by $C$ with $a_n(\pi^-)=(-1)^na_n(\pi^+)$.
7. **$a\to\pi^0\pi^+\pi^-$ through $c_{GA}$.** The amplitude is a polynomial of degree two in the conjectured $a_1^{\pi^+}$:
$$
\mathcal M(\pi^0\pi^+\pi^-)=\mathcal M_0+a_1^{\pi^+}\mathcal M_1+(a_1^{\pi^+})^2\mathcal M_2 .
$$
   $\mathcal M_0$ comes from the isospin-breaking entries of $\lambda_{\pi^0}$ (the admixture of $\eta,\eta'$ through the leading-order mass matrix); all its inputs are sourced and it is the central value. $\mathcal M_1$, $\mathcal M_2$ multiply a parameter with no source and are reported only as coefficients. In units of $\alpha_s^3c_{GA}/(m_a^2f_a)$, GeV$^3$:

| $\lambda_P$ inputs | DA set | $(y_{12},y_{23})$ | $\mathcal M_0$ | $\mathcal M_1$ | $\mathcal M_2$ |
|---|---|---|---|---|---|
| Alda:2026nrd fit | asymptotic | $(1/3,1/3)$ | $-0.07389$ | $0$ | $+0.01895$ |
| Alda:2026nrd fit | asymptotic | $(0.5,0.2)$ | $-0.08929$ | $-0.6368$ | $+0.00405$ |
| Alda:2026nrd fit | asymptotic | $(0.2,0.5)$ | $-0.08051$ | $+0.6717$ | $+0.04042$ |
| Alda:2026nrd fit | Ball:2006wn, 2 GeV | $(1/3,1/3)$ | $-0.12713$ | $0$ | $+0.02268$ |
| Alda:2026nrd fit | Ball:2006wn, 2 GeV | $(0.5,0.2)$ | $-0.15622$ | $-0.8704$ | $+0.00596$ |
| Alda:2026nrd fit | Ball:2006wn, 2 GeV | $(0.2,0.5)$ | $-0.13781$ | $+0.9024$ | $+0.04749$ |
| Alda:2026nrd fit | RQCD:2019osh, 2 GeV | $(1/3,1/3)$ | $-0.10802$ | $0$ | $+0.02149$ |
| Alda:2026nrd fit | RQCD:2019osh, 2 GeV | $(0.5,0.2)$ | $-0.13207$ | $-0.7927$ | $+0.00535$ |
| FLAG masses | asymptotic | $(0.5,0.2)$ | $-0.11145$ | $-0.6367$ | $+0.00501$ |
| FLAG masses | Ball:2006wn, 2 GeV | $(1/3,1/3)$ | $-0.15869$ | $0$ | $+0.02828$ |
| FLAG masses | Ball:2006wn, 2 GeV | $(0.5,0.2)$ | $-0.19501$ | $-0.8703$ | $+0.00740$ |
| FLAG masses | RQCD:2019osh, 2 GeV | $(0.5,0.2)$ | $-0.16486$ | $-0.7926$ | $+0.00664$ |

   ("$0$": below $10^{-15}$.) With the Ball:2006wn set at 2 GeV and the Alda:2026nrd fit, $\mathcal M_0(\pi^0\pi^+\pi^-)/\mathcal M(K^+K^-\pi^0)=0.0269$ at $(0.5,0.2)$. The FLAG masses (same $B_0$, $m_s$, $m_0^2$; $m_u/m_d=0.455$ instead of $0.559$) increase $\mathcal M_0$ by $25\%$, in proportion to $B_0(m_d-m_u)$ ($6462$ against $5172$ MeV$^2$). $\mathcal M_1$ hardly depends on the $\lambda_P$ inputs, because its flavour factor is $(\lambda_{\pi^0})_{uu}-(\lambda_{\pi^0})_{dd}\simeq2$ ([pqcd-alp-flavour-projection.md](pqcd-alp-flavour-projection.md), item 10). $\mathcal M_1$ vanishes at the symmetric point and changes sign across the Dalitz plane: negative at the points with $s_{+-}<m_a^2/3$ computed ($(0.5,0.2)$, $(0.4,0.2)$, $(0.45,0.1)$, $(0.3,0.1)$; $-0.87$ to $-2.66$) and positive at $(0.2,0.5)$, $(0.25,0.5)$. The odd-moment term equals the mixing term for $|a_1^{\pi^+}|\approx0.18$ at $(0.5,0.2)$; for the order-of-magnitude scaling $a_1^{\pi^\pm}\sim10^{-3}$ of [pqcd-isospin-breaking-inputs.md](pqcd-isospin-breaking-inputs.md) (item 9, a conjecture) it would be below $1\%$ of $\mathcal M_0$. This is a statement about the size of the coefficient, not a prediction of $a_1^{\pi^+}$.

   **Dalitz-integrand behaviour of $a\to\pi^0\pi^+\pi^-$.** $\mathcal M_0$ has the simple pole of Result 4 at every edge ($s_{0+}$, $s_{0-}$ and $s_{+-}$), with residues $y\mathcal M\to-8.39\times10^{-3}$ ($\pi^0\pi^\pm$) and $-1.44\times10^{-2}$ ($\pi^+\pi^-$) GeV$^3$ (Ball:2006wn 2 GeV, Alda:2026nrd fit). The share of $\int|\mathcal M|^2$ from the edges is the same as for the isospin-allowed channels ($0.61$, $0.93$, $0.991$ for $y_{\rm low}=0.05$, $0.01$, $0.001$), so the isospin-breaking factor does not change the edge problem.

Channel values, $\mathcal M\,m_a^2f_a/(\alpha_s^3c_{GA})$ in GeV$^3$ (they contain $f_1f_2f_3$), massless mesons, $\lambda_P$ from the Alda:2026nrd fit, $\eta,\eta'$ in the leading-order mass-matrix scheme, $a_1^{\pi^+}=0$:

| set | point $(y_{12},y_{23})$ | $K^+K^-\pi^0$ | $K^0\bar K^0\pi^0$ | $K^+\bar K^0\pi^-$ | $\eta\pi^+\pi^-$ | $\eta'\eta'\eta'$ | $\pi^0\pi^+\pi^-$ | $3\pi^0$ | $\eta\eta\pi^0$ |
|---|---|---|---|---|---|---|---|---|---|
| asymptotic | $(1/3,1/3)$ | $-3.01690$ | $+2.96971$ | $-4.23394$ | $-3.45907$ | $-5.13440$ | $-0.073892$ | $-0.22162$ | $+0.088481$ |
| asymptotic | $(0.5,0.2)$ | $-3.41316$ | $+3.36919$ | $-4.79671$ | $-4.11805$ | $-6.21398$ | $-0.089286$ | $-0.25505$ | $+0.10345$ |
| Ball:2006wn, 1 GeV | $(1/3,1/3)$ | $-6.31565$ | $+6.20222$ | $-8.85308$ | $-7.41641$ | $-12.2115$ | $-0.15958$ | $-0.47862$ | $+0.18036$ |
| Ball:2006wn, 1 GeV | $(0.5,0.2)$ | $-7.23680$ | $+7.13333$ | $-10.1631$ | $-9.01108$ | $-14.9045$ | $-0.19744$ | $-0.55583$ | $+0.21538$ |
| Ball:2006wn, 2 GeV | $(1/3,1/3)$ | $-5.08073$ | $+4.99323$ | $-7.12466$ | $-5.92190$ | $-9.44671$ | $-0.12713$ | $-0.38130$ | $+0.14638$ |
| Ball:2006wn, 2 GeV | $(0.5,0.2)$ | $-5.80980$ | $+5.72904$ | $-8.16067$ | $-7.15327$ | $-11.5050$ | $-0.15622$ | $-0.44176$ | $+0.17372$ |
| RQCD:2019osh, 2 GeV | $(1/3,1/3)$ | $-4.25840$ | $+4.18763$ | $-5.97333$ | $-5.03949$ | $-7.85910$ | $-0.10802$ | $-0.32396$ | $+0.12596$ |
| RQCD:2019osh, 2 GeV | $(0.5,0.2)$ | $-4.86283$ | $+4.79650$ | $-6.83142$ | $-6.06120$ | $-9.55504$ | $-0.13207$ | $-0.37464$ | $+0.14882$ |

$\eta\eta'\pi^0$, $\pi^+\pi^0\pi^0$ and $K^+\pi^-\pi^0$ are zero (Result 6). Quadrature errors (difference between 64 and 32 points) are below $10^{-9}$ relative for $K^+\bar K^0\pi^-$ and below $4\times10^{-5}$ GeV$^3$ for the others; the $s\bar s$ admixture of $\pi^0$ enters the slower transposition flows. For comparison, the quark-flavour basis of [@Feldmann:1998vh] for $\eta,\eta'$ (sourced, isospin symmetric decay constants) gives at $(0.5,0.2)$ with Ball:2006wn at 2 GeV: $\eta\pi^+\pi^-$ $-6.8676$, $\eta\pi^0\pi^0$ $-6.8669$, $\eta'\eta'\eta'$ $-22.184$, $\eta\eta\pi^0$ $-0.0487$. The $\eta'\eta'\eta'$ value differs by a factor $1.9$ between the schemes ($f_s=1.34f_\pi$ against $f_\pi$), and $\eta\eta\pi^0$ changes sign. The sign of all entries depends on the orientation of $\widetilde G$ (see the $T_H$ record).

Script: [`scripts/derive_alp_pqcd_da_convolution.py`](../../../scripts/derive_alp_pqcd_da_convolution.py); tests: [`scripts/test_alp_pqcd_da_convolution.py`](../../../scripts/test_alp_pqcd_da_convolution.py).

```text
.venv/bin/python -W ignore scripts/derive_alp_pqcd_da_convolution.py            # about 11 minutes
.venv/bin/python -W ignore scripts/derive_alp_pqcd_da_convolution.py --skip-flow-sums   # without the exact corner powers of the flow sums
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_da_convolution.py   # about 1.5 minutes
```

For task 4.1 the entry point is `amplitude(channel, s12, s23, parameters)` (and `amplitude_with_error`), with `channel` a tuple of three names among `pi+ pi- pi0 K+ K- K0 K0bar eta eta'`. `parameters` is a `ConvolutionParameters` object whose isospin-breaking fields have no default: `up_quark_mass`, `down_quark_mass`, `strange_quark_mass` (GeV), `condensate_parameter` ($B_0$, GeV), `singlet_mass_squared` ($m_0^2$, GeV$^2$), and `gegenbauer` with the per-meson moments including the odd ones (`"pi+"`, `"K+"`, `"K0"`; flavour components of `"pi0"`, `"eta"`, `"eta'"`). `parameters_from_input_set(name, alpha_s, alp_mass, isospin_breaking_inputs, charged_pion_odd_moments, neutral_kaon_odd_moments=None)` builds it from a sourced set; `ISOSPIN_BREAKING_INPUT_SETS` holds the two input sets below.

# Conventions and units

- Natural units, GeV. Amplitude convention $S=1+iT$ with vertex $i\mathcal M$, Dalitz invariants $s_{ij}=(p_i+p_j)^2$ and $s_{12}+s_{13}+s_{23}=m_a^2+\sum_im_i^2$, as in [alp-three-meson-amplitudes-widths.md](../three-pseudoscalar/alp-three-meson-amplitudes-widths.md). The three-body amplitude has mass dimension 0.
- $T_\sigma$, the flavour flows $\sigma$, the words $W_\sigma$ and the momentum fraction $x_i$ of the quark of meson $i$ are those of [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md):
$$
\mathcal M(a\to P_1P_2P_3)=c_{GA}\sum_{\rm components}\sum_{\sigma}W_\sigma(f_1\omega_1,f_2\omega_2,f_3\omega_3)\int[dx]\,\phi_1(x_1)\phi_2(x_2)\phi_3(x_3)\,\frac{T_\sigma}{c_{GA}},
$$
  with decay constants in the $f_\pi=93$ MeV convention of Alda:2026nrd and the matrices $\omega_i$ of [pqcd-alp-flavour-projection.md](pqcd-alp-flavour-projection.md). For a neutral meson the sum runs over its flavour components $q\bar q$, with matrix $f_\pi(\lambda_P)_{qq}E_{qq}$ ($E_{qq}$ the matrix with a single 1 at $(q,q)$) and its own $\phi$; this is the moment matrix $\omega_H^{(n)}$ of the flavour-projection record contracted with the Gegenbauer basis.
- **Physical generators.** $\lambda_{\pi^0},\lambda_\eta,\lambda_{\eta'}$ are the eigenvectors of the leading-order neutral mass matrix of Alda:2026nrd, $\mathbb M(X)=B_0\{m_q,X\}+\frac{m_0^2}{N_f}\operatorname{tr}(X)\mathbf 1$, normalized to $\operatorname{tr}\lambda_P^2=2$ with the sign convention of Alda:2026nrd (`numerical_physical_generators` of the flavour-projection script). Only the products $B_0m_q$ and $m_0^2$ enter (test).
- **Mass prescription (choice).** $T_\sigma$ is a function of $2p_i\cdot p_j$ for massless mesons. The code evaluates it at $2p_i\cdot p_j=s_{ij}-m_i^2-m_j^2$ from the Dalitz invariants. The default meson masses are zero, and then $2p_i\cdot p_j=s_{ij}$ with $s_{12}+s_{13}+s_{23}=m_a^2$. Other choices differ by terms of order $m_P^2/m_a^2$ (power corrections, task 4.3).
- **Gegenbauer expansion.** $\phi(x)=6x(1-x)[1+a_1C_1^{3/2}(2x-1)+a_2C_2^{3/2}(2x-1)]$ in the quark fraction $x$ [@Ball:2006wn], with moments given per meson: `"pi+"` ($x$ of the $u$ quark), `"K+"` ($u$ quark), `"K0"` ($d$ quark). The antiparticles follow from $C$, $a_n(\bar H)=(-1)^na_n(H)$. The sourced kaon coefficients refer to a kaon containing an $s$ quark ($a_1^K>0$: the strange quark carries more momentum), so $a_1(K^+)=a_1(K^0)=-a_1^K$ and $a_1(K^-)=a_1(\bar K^0)=+a_1^K$. Flavour components of $\pi^0,\eta,\eta'$ have even moments only.
- **$\eta$, $\eta'$ (choice, parameter `eta_scheme`).** Default "leading-order mass matrix": $f_\pi\lambda_P$ as for $\pi^0$, in the conventions of Alda:2026nrd, with the isospin-breaking entries. Option "quark-flavour basis" [@Feldmann:1998vh]: $f_\eta\omega_\eta=f_q\cos\phi\,\omega_q-f_s\sin\phi\,\omega_s$ and $f_{\eta'}\omega_{\eta'}=f_q\sin\phi\,\omega_q+f_s\cos\phi\,\omega_s$, with $\omega_q={\rm diag}(1,1,0)$ and $\omega_s=\sqrt2\,{\rm diag}(0,0,1)$ (isospin symmetric, sourced SU(3) breaking in the decay constants). The default was chosen so that $\pi^0,\eta,\eta'$ come from one mass matrix, as required by the use of $\lambda_P$ from the flavour projection; it drops the sourced $f_s\neq f_q$. The size of the difference is given above.

# Inputs

| input | value | source / record |
|---|---|---|
| $T_\sigma$ (48 nonzero diagrams, six flows) | reused, not re-derived | [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md) |
| DA definition, normalization, $\sqrt2$ between conventions, leading-log evolution | — | [pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md), [@Ball:2006wn] |
| $f_\pi$ | $0.093$ GeV | Alda:2026nrd, [chi-minus-meson-source-convention.md](../shared/chi-minus-meson-source-convention.md) |
| $f_K$ | $0.160/\sqrt2=0.11314$ GeV | [@Ball:2006wn], [pqcd-da-inputs-pseudoscalar-kaon.md](pqcd-da-inputs-pseudoscalar-kaon.md) |
| $a_2^\pi$, $a_1^K$, $a_2^K$ at 1 GeV | $0.25(15)$, $0.06(3)$, $0.25(15)$ | [@Ball:2006wn], same record |
| $a_2^\pi$, $a_1^K$, $a_2^K$ at 2 GeV | $0.17(10)$, $0.05(2)$, $0.17(10)$ | [@Ball:2006wn], same record |
| $a_2^\pi$, $a_1^K$, $a_2^K$ at 2 GeV ($\overline{\rm MS}$, lattice) | $0.116^{+19}_{-20}$, $0.0525^{+31}_{-33}$, $0.106^{+15}_{-16}$ | [@RQCD:2019osh], same record |
| $B_0m_u$, $B_0m_d$, $B_0m_s$, $m_0^2$ (Alda:2026nrd LO fit) | $6568$, $11740$, $235921$ MeV$^2$; $0.67124$ GeV$^2$ | [neutral-meson-generators.md](../../extracts/Alda:2026nrd/neutral-meson-generators.md) [@Alda:2026nrd] |
| $m_u$, $m_d$, $m_s$ ($\overline{\rm MS}$, 2 GeV, $N_f=2+1+1$) | $2.14$, $4.70$, $93.46$ MeV | [pqcd-isospin-breaking-inputs.md](pqcd-isospin-breaking-inputs.md) [@FlavourLatticeAveragingGroupFLAG:2024oxs] |
| $B_0$ | $(B_0m_s)_{\rm Alda}/m_s^{\rm FLAG}=2.52430$ GeV | arithmetic from the two rows above (stated choice, see below) |
| $a_1^{\pi^+}$ for $m_u\neq m_d$, $a_1^{K^+}-a_1^{K^0}$, $a_2^{H,u}-a_2^{H,d}$ | no source: explicit parameters, no value assigned | [pqcd-isospin-breaking-inputs.md](pqcd-isospin-breaking-inputs.md), items 1, 3, 5 |
| odd moments of the flavour components of $\pi^0,\eta,\eta'$ | $0$ exactly ($C$) | [pqcd-alp-flavour-projection.md](pqcd-alp-flavour-projection.md), item 4 |
| $f_q/f_\pi$, $f_s/f_\pi$, $\phi$ (option) | $1.07$, $1.34$, $39.3^\circ$ | [@Feldmann:1998vh], [pqcd-da-inputs-eta-etaprime.md](pqcd-da-inputs-eta-etaprime.md) |
| $\alpha_s(\mu)$, $\mu$, $c_{GA}$, $f_a$, $m_a$ | explicit parameters, no default for $\alpha_s$ | the tables above are given per unit $\alpha_s^3c_{GA}/f_a$ |
| $\beta_0=(11N_c-2N_f)/3$ | — | [@Ball:2006wn], extract [k-pi-leading-twist-da-definition.md](../../extracts/Ball:2006wn/k-pi-leading-twist-da-definition.md) |

**Isospin-breaking input sets.** Alda:2026nrd gives only the products $B_0m_q$. The code takes $m_q$ and $B_0$ separately, so $B_0$ is fixed by $(B_0m_s)_{\rm Alda}$ divided by the FLAG $m_s$ (stated choice; it only decides how the products are split). Two sets are provided:
- "Alda:2026nrd fit" (central): $m_q=(B_0m_q)_{\rm Alda}/B_0$, i.e. $m_u=2.6019$, $m_d=4.6508$, $m_s=93.46$ MeV. It reproduces the products and the generators of Alda:2026nrd, $\lambda_{\pi^0}={\rm diag}(1.01707,-0.98257,-0.01140)$, $\lambda_\eta={\rm diag}(0.79999,0.83749,-0.81156)$, $\lambda_{\eta'}={\rm diag}(0.57060,0.57721,1.15812)$, $m_\eta=494.10$ MeV.
- "FLAG 2+1+1 masses, $B_0$ and $m_0^2$ of Alda:2026nrd": FLAG $m_q$ with the same $B_0$ and $m_0^2$: $\lambda_{\pi^0}={\rm diag}(1.02125,-0.97819,-0.01420)$, $\lambda_\eta={\rm diag}(0.79565,0.84245,-0.81069)$, $\lambda_{\eta'}={\rm diag}(0.56920,0.57744,1.15870)$.

The first set is the central one because it is the calibration of the leading-order mass matrix that defines $\lambda_P$ in the conventions of the project; the FLAG set mixes lattice quark masses with that calibration. Their difference ($25\%$ in $\mathcal M_0$) belongs to the isospin-breaking line of the uncertainty budget (task 4.3).

# Assumptions and approximations

- Leading twist, leading power, lowest order in $\alpha_s$, gluonic Fock states of $\eta^{(\prime)}$ omitted: inherited from the $T_H$ record.
- **Truncation at $n=2$ (approximation).** No source provides $a_4$ for $\pi$, $K$ or the $\eta$ quark components, nor $a_3$ ([pqcd-da-inputs-pseudoscalar-kaon.md](pqcd-da-inputs-pseudoscalar-kaon.md), [pqcd-da-inputs-eta-etaprime.md](pqcd-da-inputs-eta-etaprime.md)), so they are not included. The code accepts any $a_n$ up to the index `MAXIMUM_GEGENBAUER_INDEX`.
- **$\lambda_P$ from the leading-order mass matrix** (approximation of Alda:2026nrd, quark masses and topological term only; its fit predicts $m_\eta=494$ MeV).
- **Flavour components of $\pi^0$, $\eta$, $\eta'$ (assumption).** They take the pion $a_2$ of the chosen set: the quark amplitudes of $\pi$, $\eta_8$ and $\eta_1$ agree within errors [@Kroll:2002nt] and the lattice $a_2^{\eta_8}$ agrees with $\pi$ and $K$ [@RQCD:2019osh]. Different even shapes of the $u\bar u$, $d\bar d$, $s\bar s$ components have no source; they can be set per component.
- **One decay constant per meson** ($f_\pi$ for the neutral mesons in the default scheme). Isospin breaking in decay constants has no source.
- **Central value of the odd moments.** $a_1^{\pi^+}=0$ and $a_1^{K^0}=a_1^{K^+}$ in the central value are the absence of a sourced value, not a statement that they vanish; the $a_1^{\pi^+}$ dependence is given separately (Result 7).
- **Scale.** The Gegenbauer coefficients are used at the scale of their input set; the quark masses are at $2$ GeV. Evolution to another scale uses the leading-log formula of [@Ball:2006wn] (`evolve_gegenbauer_coefficient`); it needs $\alpha_s$ at both scales as inputs. The choice of scale and of $\alpha_s$ is left to task 4.3.
- **Mass prescription** in the Conventions: a choice among prescriptions that differ by power corrections.

# Method (steps executed by the script)

1. **Inputs.** The script prints the inputs above, the two isospin-breaking sets with their $\lambda_P$ and masses, the basis functions $b_n(x)=6x(1-x)C_n^{3/2}(2x-1)$ (SymPy) and the leading-log exponent $\gamma_2^{(0)}/(2\beta_0)=50/81$ for $N_f=3$. It derives with SymPy that $\sum_q(\lambda_{\pi^0})_{qq}(\lambda_\eta)_{qq}(\lambda_{\eta'})_{qq}=0$ (Result 6): the partial-fraction identity simplifies to $0$, and after inserting the secular equation the sum simplifies to $0$; numerically $10^{-15}$ for both sets.
2. **$T_\sigma$.** The script imports the diagram generator of `derive_alp_pqcd_three_pseudoscalar_hard_scattering.py` and takes the Feynman-gauge contribution of each diagram to $T_\sigma/c_{GA}$ (4, 4, 16, 16, 4 nonzero diagrams in the flows $(1,3,2)$, $(2,1,3)$, $(2,3,1)$, $(3,1,2)$, $(3,2,1)$; none in the identity flow).
3. **Exact reduction.** For every diagram, each momentum fraction that enters the denominator only through $x_i$ and $1-x_i$ is integrated exactly (SymPy) against the amplitude with symbolic $a_1^{(i)}$, $a_2^{(i)}$. In flow $(2,3,1)$, 1 diagram becomes fully exact, 9 keep two integrations and 6 keep three; in flow $(1,3,2)$ all 4 keep three. The fully exact diagram (ALP-three-gluon vertex) gives
$$
\int[dx]\,\phi_1\phi_2\phi_3\,\frac{T}{c_{GA}}=-\frac{48\pi\alpha_s^3\,(1+a_2^{(1)})(1+a_2^{(2)})(1+a_2^{(3)})\,(s_{12}s_{13}+s_{12}s_{23}+s_{13}s_{23})}{f_a\,s_{12}s_{13}s_{23}},
$$
   independent of $a_1$, because $\int_0^1dx\,C_n^{3/2}(2x-1)$ is $1$ for even $n$ and $0$ for odd $n$. A full analytical evaluation of the other diagrams would give polylogarithms of three variables. That is not attempted.
4. **Quadrature.** Product Gauss-Legendre rule in $t\in[0,1]$ for each fraction, with $x=t^3(10-15t+6t^2)$ and $dx/dt=30t^2(1-t)^2$, which makes the integrand smooth at the faces and corners of the cube. Each diagram is evaluated separately, with the numerator and every denominator factor written as polynomials in $x_i$ and $\bar x_i=1-x_i$ (Bernstein form), with $\bar x_i$ computed from $g(1-t)$, so that no cancellation occurs near the corners. The convolution is linear in each amplitude, so the code computes the tensor $\int[dx]\,b_{n_1}b_{n_2}b_{n_3}T_\sigma$ and contracts it with the flavour words and coefficient vectors of every combination of flavour components. The error estimate is the difference between $N$ and $N/2$ points per variable.
5. **Exact against numerical.** For the 10 diagrams with at least one exact integration, the reduced result plus quadrature over the remaining fractions agrees with the full three-dimensional quadrature to $5.6\times10^{-14}$ relative, at $(2p_1\cdot p_2,2p_1\cdot p_3,2p_2\cdot p_3)=(0.9,1.4,0.7)$ GeV$^2$ with different Gegenbauer amplitudes (including $a_1$) for the three mesons.
6. **End points.** Corner powers $p$ of the flow sums come from `endpoint_singularity_power` of the $T_H$ script (exact rational arithmetic). The flat amplitude is then integrated over $[\delta,1-\delta]^3$ for $\delta=10^{-2},\dots,10^{-6}$ with 128 points per variable.
7. **Channels**, 8. **$a_2$ dependence** and 9. **scaling** as in the Result.
10. **Small invariant mass.** $y_{ij}\mathcal M$ for $y_{ij}=10^{-2},10^{-3},10^{-4}$ for each of the three pairs, with the other two invariants equal (96 points per fraction). Then $|\mathcal M|^2$ is integrated over the massless Dalitz triangle, split into the three regions in which $y_{12}$, $y_{13}$ or $y_{23}$ is the smallest; the smallest $y$ uses a Gauss-Legendre rule in $\ln y$ and the second variable a linear rule (6×6 nodes per region and interval, 32 points per momentum fraction).
11. **$a\to\pi^0\pi^+\pi^-$.** $\mathcal M_0$, $\mathcal M_1$, $\mathcal M_2$ from the exact polynomial dependence on $a_1^{\pi^+}$ (evaluations at $a_1^{\pi^+}=0,\pm1$), for both input sets and three DA sets; the limit $m_d-m_u\to0$ at fixed $\hat m$.

# Verification

`.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_da_convolution.py`: 22 tests, all passing (2026-11-29, 79 s):

- convergence of the asymptotic convolution ($10^{-8}$ and $10^{-7}$ relative between point numbers) and agreement with the $T_H$ record values; $p<2k$ for every diagram of the flows $(2,3,1)$ and $(1,3,2)$ at every corner;
- the cut dependence vanishes for the asymptotic amplitude; for the flat amplitude the integral grows by more than a factor 6 per decade of $\delta$, and by a factor between 7 and 11 from $\delta=10^{-5}$ to $10^{-6}$ for the single-trace flow (power divergence $1/\delta$);
- exact against numerical: the fully exact diagram and three partly reduced diagrams agree with quadrature to $10^{-9}$; the exact diagram is proportional to $\prod_i(1+a_2^{(i)})$ and does not depend on $a_1$;
- scaling: $\mathcal M(2\,{\rm GeV})/\mathcal M(8\,{\rm GeV})=16$ to $10^{-10}$ at fixed $s_{ij}/m_a^2$, for $K^+K^-\pi^0$ and $\pi^0\pi^+\pi^-$;
- exchange symmetry for $\eta\pi^0\pi^0$, $\eta'\eta'\eta'$, $3\pi^0$, and the $\pi^+\leftrightarrow\pi^-$ symmetry of $\pi^0\pi^+\pi^-$ with $a_1^{\pi^+}=0.3$;
- exact charge and strangeness zeros with odd moments; rejection of an odd moment of a neutral flavour component;
- $\lambda_P$ of the Alda:2026nrd fit reproduce the displayed generators to $10^{-5}$; only the products $B_0m_q$ enter;
- with the FLAG masses and $B_0$, $m_0^2$ of Alda:2026nrd passed explicitly, $\pi^0\pi^+\pi^-$, $3\pi^0$, $\eta\eta\pi^0$ are nonzero (between $10^{-3}$ and $0.5$ of $K^+K^-\pi^0$); for $m_u=m_d$, $\lambda_{\pi^0}=\lambda_3$ to $10^{-12}$ and the four $G$-parity channels vanish below $10^{-12}$ relative; an $a_1^{\pi^+}=0.01$ alone lifts the zero of $\pi^0\pi^+\pi^-$; linearity in $m_d-m_u$ to $10^{-3}$;
- triple product of the generators: SymPy identity and result zero, numerical value below $10^{-14}$; $\eta\eta'\pi^0$ zero with one DA shape and nonzero with $a_2^{\pi^0,u}\neq a_2^{\pi^0,d}$;
- $K\bar K\pi$ isospin relations broken for $m_u\neq m_d$ and exact for $m_u=m_d$ with $a_1^K\neq0$; $\phi_{K^+}(x)=\phi_{K^-}(1-x)$;
- simple pole in every pair of $\pi^0\pi^+\pi^-$ ($y\mathcal M$ nonzero and stable to $10\%$ between $y=10^{-3}$ and $10^{-4}$);
- quadrature error estimate below $10^{-5}$ relative for $K^+K^-\pi^0$ (the $s\bar s$ admixture of $\pi^0$ enters the transposition flows, which converge more slowly); leading-log exponent $50/81$.

The other pQCD suites pass with this version (2026-11-29): counting rule (10 tests), helicity counting (24), flavour projection (41), hard scattering (27, 563 s).

# Open points

- **Edge of the Dalitz plane** (Result 4): every pair has a pole, so the two-meson description of tasks 4.1–4.2 must be supplied for $\pi^0\pi^\pm$, $\pi^0\pi^0$, $K\pi$, $\eta\pi$ and $K\bar K$ pairs, not only $\pi^+\pi^-$; sourced timelike form factors may not exist for all of them (design, Risks).
- **Choice of isospin-breaking input set** for the central value (Alda:2026nrd fit against FLAG masses with the Alda:2026nrd $B_0$, $m_0^2$) and the split of $B_0m_q$ into $B_0$ and $m_q$: to be confirmed.
- **$\eta,\eta'$ scheme**: the leading-order mass-matrix scheme (default) and the quark-flavour basis differ by up to a factor $1.9$ in $\eta'\eta'\eta'$; flavour-dependent decay constants of the components of $\lambda_P$ are not included.
- **Conjectured inputs**: $a_1^{\pi^+}$, $a_1^{K^+}-a_1^{K^0}$, the even-shape differences of the neutral flavour components; varied only in the uncertainty budget (task 4.3).
- **Mass prescription** in $T_\sigma$ for massive mesons (Conventions): to be varied in the power-correction line of task 4.3.
- **Scale and $\alpha_s$**: no value is chosen here; the tables are per unit $\alpha_s^3c_{GA}/f_a$.
