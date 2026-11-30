---
title: Helicity and chirality counting for exclusive hadronic ALP decays
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Brodsky:1981kj, Lepage:1980fj, Chernyak:1983ej, Ball:2007zt]
provenance: analytical-derivation
---

# Result

At leading power in $1/m_a$ and lowest order in $\alpha_s$, and to first order in $1/f_a$:

1. **$c_{GA}$ is the only invariant coupling with leading-power amplitudes.** The amplitudes proportional to $c_q^{AP}$ and $c_q^{VS}$ vanish for massless quarks. They enter only through the chirality-flipping vertices $\{c_q^{AP},m_q\}\gamma_5$ and $[m_q,c_q^{VS}]$, which carry a factor $m_q/m_a$ relative to the counting rule.
2. **Hadron helicity rule.** With the chirality-conserving coupling $c_{GA}$, the smallest number of extra chirality flips equals $|\sum_i\lambda_i|$. Leading power therefore requires $\sum_i\lambda_i=0$, and each unit of violation costs one power $\Lambda_{\rm QCD}/m_a$. With one flipping ALP vertex ($c_q^{AP}$, $c_q^{VS}$), the number of extra flips is $|\sum_i\lambda_i|-1$ for $\sum_i\lambda_i\neq0$ and $1$ for $\sum_i\lambda_i=0$.
3. **Exact zeros.** In two-body decays of the spin-zero ALP, $\lambda_1=\lambda_2$ (angular momentum). The operator multiplying $a$ is $0^-$ for $c_{GA}$ and $c_q^{AP}$ and $0^+$ for $c_q^{VS}$, and parity then removes further helicity combinations. These zeros hold to all orders.
4. **Open points of task 2.1, now resolved.** No $a\to VV$ helicity combination and no $a\to B\bar B$ helicity combination is leading power, for any coupling. The counting-rule powers $\Gamma\propto m_a^{-1}$ ($VV$) and $m_a^{-5}$ ($B\bar B$) in [pqcd-alp-counting-rule-derivation.md](pqcd-alp-counting-rule-derivation.md) are only upper bounds. The largest allowed powers are $\Gamma(a\to V_TV_T)\propto m_a^{-5}$ and $\Gamma(a\to B\bar B)\propto m_a^{-7}$.

Amplitude suppression relative to $\mathcal M\propto(c/f_a)\,m_a^{4-N}\prod_if_{H_i}$, and the resulting width power ($\Gamma\propto m_a^k$ at fixed $m_q$, $\Lambda_{\rm QCD}$ and decay constants). $\Lambda_{\rm QCD}$ stands for any hadronic scale that can supply a chirality flip: a hadron mass, a quark transverse momentum, a light-quark mass, or the chirally enhanced $\mu_P$ of the twist-3 pseudoscalar distribution amplitude. Helicities are those of the hadrons in the ALP rest frame. In two-body rows particle 2 moves along $-z$, so $J_z=\lambda_1-\lambda_2$.

| Channel | $\sum_i\lambda_i$ | counting $k$ | $c_{GA}$ | $c_q^{AP}$ | $c_q^{VS}$ |
|---|---|---|---|---|---|
| $a\to PP$ | 0 | $-1$ | forbidden (parity) | forbidden (parity) | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ |
| $a\to PPP$ | 0 | $-3$ | leading; $k=-3$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-7$ | forbidden (parity) |
| $a\to PPPP$ | 0 | $-5$ | leading; $k=-5$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-9$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-9$ |
| $a\to V_LP$ | 0 | $-1$ | leading; $k=-1$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ | forbidden (parity) |
| $a\to V_T(\pm1)P$ | $\pm1$ | $-1$ | forbidden (ang. mom.) | forbidden (ang. mom.) | forbidden (ang. mom.) |
| $a\to V_LV_L$ | 0 | $-1$ | forbidden (parity) | forbidden (parity) | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ |
| $a\to V_T(\pm1)V_T(\pm1)$ | $\pm2$ | $-1$ | $\big(\frac{\Lambda_{\rm QCD}}{m_a}\big)^2$; $k=-5$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ |
| $a\to V_T(\pm1)V_T(\mp1)$ | 0 | $-1$ | forbidden (ang. mom.) | forbidden (ang. mom.) | forbidden (ang. mom.) |
| $a\to V_LV_T(\pm1)$ | $\pm1$ | $-1$ | forbidden (ang. mom.) | forbidden (ang. mom.) | forbidden (ang. mom.) |
| $a\to V_LPP$ | 0 | $-3$ | forbidden (parity) | forbidden (parity) | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-7$ |
| $a\to V_T(\pm1)PP$ | $\pm1$ | $-3$ | $\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ | $\frac{m_q}{m_a}$; $k=-5$ | $\frac{m_q}{m_a}$; $k=-5$ |
| $a\to\gamma PP$ | 0 | $-1$ | leading; $k=-1$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ | $\frac{m_q}{m_a}\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-5$ |
| $a\to B(\pm\frac12)\bar B(\pm\frac12)$ | $\pm1$ | $-5$ | $\frac{\Lambda_{\rm QCD}}{m_a}$; $k=-7$ | $\frac{m_q}{m_a}$; $k=-7$ | $\frac{m_q}{m_a}$; $k=-7$ |
| $a\to B(\pm\frac12)\bar B(\mp\frac12)$ | 0 | $-5$ | forbidden (ang. mom.) | forbidden (ang. mom.) | forbidden (ang. mom.) |

The rows for $V_T(-1)$ and the photon with helicity $-1$ follow from those with $+1$ by parity. The script evaluates the $+1$ rows, and the $(-1,-1)$ vector-pair row as a check. "Leading" means "not removed by helicity, parity or angular momentum". Flavour, $C$, $G$-parity and isospin zeros are decided in task 2.3 (see below).

Script: [`scripts/derive_alp_pqcd_helicity_counting.py`](../../../scripts/derive_alp_pqcd_helicity_counting.py); tests: [`scripts/test_alp_pqcd_helicity_counting.py`](../../../scripts/test_alp_pqcd_helicity_counting.py).

```text
.venv/bin/python scripts/derive_alp_pqcd_helicity_counting.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_helicity_counting.py
```

# Conventions and units

- Natural units, metric $(+,-,-,-)$, $\epsilon^{0123}=+1$ (only zeros and ratios of Levi-Civita contractions are used).
- Dirac matrices in the Weyl representation, $\gamma_5=i\gamma^0\gamma^1\gamma^2\gamma^3={\rm diag}(-1,-1,1,1)$, $P_{R,L}=(1\pm\gamma_5)/2$. Antiquark spinors are charge conjugates, $v_h=i\gamma^2u_h^*$.
- Polarization vectors along $+z$: $\varepsilon(\pm1)=\mp(0,1,\pm i,0)/\sqrt2$, $\varepsilon(0)=(|\mathbf p|,0,0,E)/m$. Outgoing particles carry $\varepsilon^*$. Particle 2 of a two-body decay is obtained by a rotation by $\pi$ about the $y$ axis.
- Feynman rule $=i\times$ (coefficient in $\mathcal L$), incoming ALP, $\partial_\mu a\to-ip_{a\mu}$.

# Inputs

1. **ALP Lagrangian and invariants** ([alp-general-chiral-redefinition-invariants.md](../shared/alp-general-chiral-redefinition-invariants.md), [finite-mixing-baryon-couplings.md](../baryon/finite-mixing-baryon-couplings.md), [@Alda:2026nrd]): $\frac{\partial_\mu a}{f_a}\bar q\gamma^\mu(c_q^V+c_q^A\gamma_5)q-\bar q_RMq_L-\bar q_LM^\dagger q_R$ with $M=S+iP$, $S=m_q+i\frac a{f_a}[c_q^S,m_q]$, $P=\frac a{f_a}\{c_q^P,m_q\}$, and the gluon term with $c_G\,a\,G\widetilde G$. The invariants are $c_q^{AP}=c_q^A-c_q^P$, $c_q^{VS}=c_q^V-c_q^S$, $c_{GA}=c_G+\operatorname{tr}c_q^A$. The anomalous $\operatorname{tr}c_q^A$ shift of the gluon coefficient is taken from these records and is not re-derived here.
2. **Leading-twist distribution amplitudes and $L_z=0$** ([pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md), [pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md), [pqcd-da-inputs-vector-mesons.md](pqcd-da-inputs-vector-mesons.md), [pqcd-nucleon-three-quark-da.md](pqcd-nucleon-three-quark-da.md)). Pseudoscalars use the axial current, longitudinal vectors the vector current, and transverse vectors the tensor current (twist 2, constant $f_V^\perp$) [@Ball:2007zt; @Chernyak:1983ej, Eq. (2.1)]. The DA is the $L_z=0$ projection, so the hadron helicity is the sum of the quark helicities [@Brodsky:1981kj, Eq. (6)]. Baryons use three quarks with helicities summing to $\pm\frac12$.
3. **Cost of a chirality flip** ([pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md)). Each extra unit of helicity flip costs a factor $m/Q$, $M_R/|q|$ or $k_\perp/|q|$ [@Lepage:1980fj, Sec. 6; @Chernyak:1983ej, Secs. 2.1.1, 2.1.2]. Here $Q\to m_a$.
4. **Counting rule** ([pqcd-alp-counting-rule-derivation.md](pqcd-alp-counting-rule-derivation.md)): $\mathcal M\propto(c/f_a)\,m_a^{4-N}\prod_if_{H_i}$, $\Gamma\propto m_a^{3-2N+2n}$.

# Assumptions and approximations

- **Leading power (approximation).** In $T_H$ the quarks are massless and collinear, and hadron masses are dropped. Every flip not produced by the ALP vertex costs one power of a hadronic scale over $m_a$ (input 3). The suppression powers in the table are therefore minimum suppressions: a coefficient can vanish further, but it cannot be larger.
- Lowest order in $\alpha_s$, one ALP vertex (first order in $1/f_a$), QCD and QED conserve parity. Electric-charge conservation requires $[c_q^{V,A},Q]=0$, so the redefinitions do not generate photon terms.
- **ALP parity.** No intrinsic parity is assigned to $a$. Only the parity of the local operator multiplying $a$ enters: $G\widetilde G$ (input) and $\bar q\gamma_5q$ are $0^-$, $\bar qq$ is $0^+$. With the usual $0^-$ assignment, $c_q^{VS}$ is the parity-violating coupling. Because each amplitude is linear in a single coupling, the classification holds coupling by coupling even when all three are nonzero.
- **Not included.** The gluonic Fock components of $\eta$ and $\eta'$ are not included: the gluon helicity is not protected [@Chernyak:1983ej, Sec. 2.2.3]. These states have helicity zero, so they can only add to channels already marked leading for $c_{GA}$. A direct ALP-photon vertex in $a\to\gamma PP$ involves a photon coupling outside $c_{GA},c_q^{AP},c_q^{VS}$ and is not counted.

# Method (steps executed by the script)

1. **Chirality of the vertices.** For each Dirac structure $\Gamma$ the script tests whether $P_L\Gamma P_L=P_R\Gamma P_R=0$ (chirality preserving) or $P_L\Gamma P_R=P_R\Gamma P_L=0$ (flipping). Result: $\gamma^\mu$ (gluon, photon, $c_q^V$ current) and $\gamma^\mu\gamma_5$ ($c_q^A$ current) preserve chirality; $1$, $i\gamma_5$ and $\sigma^{\mu\nu}$ flip it.
2. **Massless spinors.** For $p=E(1,0,0,1)$ the script solves $\slashed pu_h=0$, $\gamma_5u_h=2hu_h$ and builds $v_h=i\gamma^2u_h^*$. Output: $\Sigma^3u_h=2h\,u_h$, and $\gamma_5v_h=\Sigma^3v_h=-2h\,v_h$, so $v_h$ describes an antiquark of helicity $h$ (its physical spin is opposite to the $\Sigma^3$ eigenvalue).
3. **Helicity content of the projectors.** The meson projector replaces $v_{h'}\bar u_h$ for an outgoing collinear pair. The script solves $\Pi=\sum c_{hh'}v_{h'}\bar u_h$:
   - $\slashed p\gamma_5$ ($P$): $c_{+\frac12,-\frac12}=1$, $c_{-\frac12,+\frac12}=-1$, so the quark and antiquark have opposite helicities and $\lambda=0$;
   - $\slashed p$ ($V_L$): $c_{+\frac12,-\frac12}=c_{-\frac12,+\frac12}=-1$, $\lambda=0$;
   - $\slashed\varepsilon^*(\pm1)\slashed p$ ($V_T$): only $c_{\pm\frac12,\pm\frac12}=-\sqrt2$, so both have helicity $\pm\frac12$ and $\lambda=\pm1$;
   - $\gamma_5$ (twist-3 pseudoscalar, coefficient $\mu_P$): no collinear solution. Its nonzero chirality blocks are $(+\frac12,+\frac12)$ and $(-\frac12,-\frac12)$, which have total quark helicity $\pm1$ in a $\lambda=0$ meson, so $L_z=\mp1$ (higher twist).
4. **Line rule.** For quark lines with up to three vertices (generic vertex vectors and propagator momenta), $P_Y[\text{line}]P_X\neq0$ only for $(h_q,h_{\bar q})=(\pm\frac12,\mp\frac12)$ when the number of flipping vertices is even, and only for $(\pm\frac12,\pm\frac12)$ when it is odd. A closed loop needs an even number of flips.
5. **Ward identities.** The script derives the operator identities
$$
\slashed q\gamma_5=(\slashed k+\slashed q-m_i)\gamma_5+\gamma_5(\slashed k-m_j)+(m_i+m_j)\gamma_5,\qquad
\slashed q=(\slashed k+\slashed q-m_i)-(\slashed k-m_j)+(m_i-m_j).
$$
Between propagators, the first two terms of each identity become contact terms, which cancel between neighbouring insertions on an on-shell line. The ALP vertex is a colour singlet, so the gluon colour matrices are common to all insertions. The remaining mass term combines with the $c_q^P$ and $c_q^S$ vertices, $[(m_j-m_i)c^S_{ij}-(m_i+m_j)c^P_{ij}\gamma_5]/f_a$ (from $-\bar q_RMq_L-{\rm h.c.}=-\bar q(S-iP\gamma_5)q$, also checked). The total chirality-flipping vertex is (script output)
$$
f_a\times\text{vertex}_{ij}=c^{AP}_{ij}(m_i+m_j)\,\gamma_5+c^{VS}_{ij}(m_i-m_j)
=\{m_q,c_q^{AP}\}_{ij}\gamma_5+[m_q,c_q^{VS}]_{ij}.
$$
Only the invariant combinations appear. The coefficients vanish for massless quarks ($c_q^{AP}$) and for degenerate masses ($c_q^{VS}$). This agrees with the $[c_q^{VS},\chi]$ structure of the existing records, for example [alp-vpp-amplitude.md](../vector-two-pseudoscalar/alp-vpp-amplitude.md). On-shell check: for lines with one and two off-shell gluons, $(\slashed p_1+m_i)\big[\sum_{\rm insertions}(\text{derivative vertex}-\text{flip vertex})\big](\slashed p_2-m_j)=0$ for massless and for massive quarks with $m_i\neq m_j$ (rational kinematics).
6. **Exact two-body constraints.** The script computes the helicity amplitudes of all independent structures for a spin-zero source: $PP$ ($1$; $\epsilon$ needs four vectors, so there is none), $VP$ ($\varepsilon_1^*\cdot p_2$; none with $\epsilon$), $VV$ ($\varepsilon_1^*\cdot\varepsilon_2^*$, $(\varepsilon_1^*\cdot p_2)(\varepsilon_2^*\cdot p_1)$; $\epsilon_{\mu\nu\rho\sigma}\varepsilon_1^{*\mu}\varepsilon_2^{*\nu}p_1^\rho p_2^\sigma$), and $B\bar B$ ($\bar uv$ for $0^+$, $\bar u\gamma_5v$ for $0^-$). Results:
   - every structure vanishes for $\lambda_1\neq\lambda_2$;
   - the $\epsilon$ structure of $VV$ is nonzero only for $(\pm1,\pm1)$, with amplitudes $\mp iP\,(E_1+E_2)$, and it vanishes for $(0,0)$;
   - $\varepsilon_1^*\cdot\varepsilon_2^*$ gives $(+1,+1)=(-1,-1)$ and $(0,0)$; $(\varepsilon_1^*\cdot p_2)(\varepsilon_2^*\cdot p_1)$ gives only $(0,0)$;
   - $VP$ is nonzero only for $\lambda_V=0$;
   - $\bar uv$ and $\bar u\gamma_5v$ are nonzero only for $\lambda_B=\lambda_{\bar B}$; $\bar u\gamma_5v$ is not suppressed by the baryon mass.

   An $\epsilon$ tensor is required when the product of the naturalities $(-1)^JP$ of the source operator and of all final bosons is $-1$ ($P$: $-1$; $V$, $\gamma$: $+1$). This reproduces the naturality argument of [@Chernyak:1983ej, Sec. 2.2.3].
7. **Exact constraints for three and four bodies.** At a generic rational phase-space point, the script evaluates every structure of the required type: with an $\epsilon$ tensor (four vectors from the momenta and polarizations, each polarization used once), or without one. For the photon only the gauge-invariant combination $k^\mu\varepsilon^\nu-k^\nu\varepsilon^\mu$ is used. Results: $PPP$ needs an $\epsilon$ for a $0^+$ source and has only three independent momenta, so it is forbidden for $c_q^{VS}$. A longitudinal polarization lies in the span of $p_V$ and $p_a$, so $\epsilon(\varepsilon_L,p_V,p_1,p_2)=0$ and $a\to V_LPP$ is forbidden for $c_{GA}$ and $c_q^{AP}$. This agrees with the $\epsilon$ structure of the $c_q^A$ term and the $\varepsilon_V\cdot p_i$ structure of the $c_q^{VS}$ term in [alp-vpp-amplitude.md](../vector-two-pseudoscalar/alp-vpp-amplitude.md).
8. **Counting of flips.** For each channel the script takes the parton helicities of every meson from step 3 and of every baryon from input 2. It joins quarks and antiquarks into open lines in all possible ways and counts the lines whose ends need an odd number of flips (step 4). It then minimizes the extra flips: their number is equal to the number of odd lines without a flipping ALP vertex. With a flipping ALP vertex it is the number of odd lines minus one, or one if no line is odd. The suppression is $(m_q/m_a)^{a}(\Lambda_{\rm QCD}/m_a)^{b}$, with $a=1$ for $c_q^{AP},c_q^{VS}$ (from step 5) and $b$ the minimal number of extra flips. The width power is $k=3-2N+2n-2(a+b)$.
9. **$C$ of flavour-singlet $VP$ (input for task 2.3).** With $P\to P^T$ and $V\to-V^T$ the script finds that $\operatorname{tr}(VP)$ and $\operatorname{tr}V\operatorname{tr}P$ are $C$-odd.

# Derived results versus interpretation

- **Derived (script):** the vertex chiralities, the helicity content of the twist-2 projectors, the line rule, the Ward-identity reduction to $\{m_q,c_q^{AP}\}\gamma_5$ and $[m_q,c_q^{VS}]$, the exact zeros from angular momentum and parity, and the minimal flip counts. The sum rule "extra flips $=|\sum_i\lambda_i|$ for $c_{GA}$" is checked for every combination of up to four mesons and for baryon pairs with and without an extra meson. This reproduces the rule $\sum_i\lambda_i=0$ for a spin-zero parent, which [pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md) had listed as an interpretation.
- **Literature input, not derived here:** that each extra flip costs exactly one power of a hadronic scale (input 3).
- **Interpretation:** the numerical size of the extra flip. For $c_q^{AP}$ and $c_q^{VS}$ with helicity-zero mesons, the flip can come from the twist-3 distribution amplitude with $\mu_P=m_P^2/(m_{q_1}+m_{q_2})$. Then $m_q\mu_P\sim m_P^2$, which mirrors the $\{c_q^{AP},\chi\}$ and $[c_q^{VS},\chi]$ structures of chiral perturbation theory. The power is the same as for a mass insertion, but the size is much larger ($\mu_\pi\approx2$ GeV is not small for $m_a$ of a few GeV).

# Undecided by this counting

- Whether the leading-power coefficient is nonzero after the sum over diagrams and the convolution with the DAs, for $c_{GA}$ in $a\to PPP$, $PPPP$, $V_LP$, $\gamma PP$. This requires $T_H$ (task 3.1). For $a\to PPP$ it is nonzero: [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md).
- Flavour, $C$, $G$-parity and isospin zeros (task 2.3, now derived in [pqcd-alp-flavour-projection.md](pqcd-alp-flavour-projection.md)). Two examples already follow:
  - $a\to3\pi$ with $c_{GA}$ has $G$-parity $-1$ in the final state and needs isospin breaking;
  - all $VP$ structures of a flavour-singlet source in the SU(3) limit are $C$-odd (step 9), so $a\to V_LP$ through $c_{GA}$ survives only in $C$-even $K^*\bar K$ combinations, through SU(3)-breaking (odd Gegenbauer) DA terms. The leading power of this channel may therefore come with a small coefficient.
- Which hadronic scale dominates the extra flip in each channel: a mass insertion, $\mu_P$, a hadron mass, or $k_\perp$.
- The gluonic components of $\eta$ and $\eta'$, and possible end-point enhancements of helicity-flip terms. Helicity-flip terms vanish near the end points at the order considered in [@Lepage:1980fj, Sec. 4]; beyond that order this is not checked.

# Verification

- `.venv/bin/python scripts/derive_alp_pqcd_helicity_counting.py` prints all steps (about 10 s), with expressions in LaTeX from the SymPy printer.
- `.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_helicity_counting.py` runs 24 tests, all passing (2026-11-29). They cover:
  - vertex chiralities, spinor helicities, projector content, the twist-3 projector, and the line rule;
  - the Ward operator identities and the eight on-shell line checks;
  - the dependence on $c_q^{AP}$ and $c_q^{VS}$ only, including invariance under $c_q^{A,P}\to c_q^{A,P}+\kappa$ and $c_q^{V,S}\to c_q^{V,S}+\kappa$, and the vanishing for massless or degenerate quarks;
  - two-body angular momentum, the $VV$ helicity amplitudes ($LL$ zero for the $\epsilon$ structure, $A_{++}=-A_{--}$), and the $B\bar B$ same-helicity rule;
  - the classification of transverse and longitudinal vector pairs, pseudoscalar, $VP$, $VPP$, photon and baryon channels;
  - the $\sum_i\lambda_i$ rule for zero and one flipping ALP vertex, and the chirality bookkeeping (number of odd lines $\ge|\sum_i\lambda_i|$, with the same parity);
  - width powers, and the $C$-odd flavour-singlet $VP$ structures.
