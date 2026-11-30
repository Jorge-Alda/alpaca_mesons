---
title: Dimensional counting rule for exclusive hadronic ALP decays
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Brodsky:1973kr, Matveev:1973ra, Lepage:1980fj, Brodsky:1981kj, Chernyak:1983ej, Chernyak:1984bm, Ball:2006wn, Ball:2007zt]
provenance: analytical-derivation
---

# Result

For $a\to H_1\cdots H_n$ with $N_i$ valence constituents in $H_i$ and $N=\sum_iN_i$, the largest power of $m_a$ allowed by dimensional analysis at leading power is

$$
\mathcal M\propto\frac{c}{f_a}\,m_a^{4-N}\prod_{i=1}^n f_{H_i},\qquad
\Gamma\propto\frac{c^2}{f_a^2}\,m_a^{3-2N+2n}\prod_{i=1}^n f_{H_i}^2 ,
$$

with $c$ any one of the invariant couplings $c_{GA}$, $c_q^{AP}$, $c_q^{VS}$, and with the dimensionless factors ($\alpha_s$, $e$, colour factors, integrals over the distribution amplitudes) dropped. For $n$ mesons, $N=2n$ and $\Gamma\propto m_a^{3-2n}$. This is the decay version of the fixed-angle rule $\mathcal M\sim Q^{4-n}$ in [pqcd-dimensional-counting-rule.md](pqcd-dimensional-counting-rule.md), and it settles the item listed there as not yet derived.

Script: [`scripts/derive_alp_pqcd_counting_rule.py`](../../../scripts/derive_alp_pqcd_counting_rule.py); tests: [`scripts/test_alp_pqcd_counting_rule.py`](../../../scripts/test_alp_pqcd_counting_rule.py).

```text
.venv/bin/python scripts/derive_alp_pqcd_counting_rule.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_counting_rule.py
```

# Conventions and units

- Natural units; all dimensionful quantities in powers of GeV; metric $(+---)$.
- Relativistic states, $\langle p'|p\rangle=2E\,(2\pi)^3\delta^3(\mathbf p'-\mathbf p)$, and $\langle f|iT|a\rangle=(2\pi)^4\delta^4(p_a-\sum_ip_i)\,i\mathcal M$.
- $\Gamma=\frac{1}{2m_aS}\int|\mathcal M|^2d\Phi_n$, with $d\Phi_n=(2\pi)^4\delta^4(p_a-\sum_ip_i)\prod_i\frac{d^3p_i}{(2\pi)^32E_i}$ and $S$ the symmetry factor. This is the normalization $d^2\Gamma/(ds_{12}\,ds_{23})=|\mathcal M|^2/(S\,256\pi^3m_a^3)$ of [alp-three-meson-amplitudes-widths.md](../three-pseudoscalar/alp-three-meson-amplitudes-widths.md) and [alp-photon-pp-width.md](../photon-two-pseudoscalar/alp-photon-pp-width.md); the script checks that its $\Phi_3$ agrees with it.
- $f_\pi=93$ MeV normalization of Alda:2026nrd; the counting does not depend on this choice, since the $\sqrt2$ between conventions is dimensionless ([pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md)).

# Inputs

1. ALP interactions: one insertion of a term of the partonic Lagrangian of Alda:2026nrd, $\frac{\partial_\mu a}{f_a}\bar q\gamma^\mu(\dots)q$ or the gluon term, with dimensionless coefficients. Only the invariant combinations $c_{GA}$, $c_q^{AP}$, $c_q^{VS}$ appear: [alp-general-chiral-redefinition-invariants.md](../shared/alp-general-chiral-redefinition-invariants.md), [finite-mixing-baryon-couplings.md](../baryon/finite-mixing-baryon-couplings.md). Hence $[c/f_a]=-1$.
2. Decay constants are defined by vacuum-to-hadron matrix elements of local operators of $N_i$ quark fields at leading twist: mesons [pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md) and [pqcd-da-inputs-vector-mesons.md](pqcd-da-inputs-vector-mesons.md) (both $f_V^\parallel$ and $f_V^\perp$), the nucleon $f_N$ in [pqcd-nucleon-three-quark-da.md](pqcd-nucleon-three-quark-da.md).
3. Collinear factorization, with only the valence Fock state at leading power and all masses neglected in $T_H$: [pqcd-collinear-factorization.md](pqcd-collinear-factorization.md).
4. Counting of constituents, with photons and leptons counted as elementary fields: [pqcd-dimensional-counting-rule.md](pqcd-dimensional-counting-rule.md) [@Lepage:1980fj; @Brodsky:1981kj].

# Assumptions

- **Leading power (approximation).** Hadron masses, quark masses and $\Lambda_{\rm QCD}$ are set to zero in $T_H$. Then $m_a$ and the $f_{H_i}$ are the only dimensionful quantities. An amplitude proportional to a quark mass (for example through the quark-mass terms of the ALP couplings) carries an extra $m_q/m_a$ and is outside the rule.
- **No small invariant masses.** All $s_{ij}$ are fixed fractions of $m_a^2$. Regions where two final hadrons have a small invariant mass are outside the rule (spec requirement on failure regions).
- **Logarithms dropped.** The running of $\alpha_s(m_a)$ and the scale dependence of the distribution amplitudes and of $f_V^\perp$ are not counted.
- **Upper bound only.** The rule gives the largest power of $m_a$ that dimensional analysis allows. Helicity selection rules can make the coefficient of this power vanish; that is decided in task 2.2 with [pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md).
- **Photon and lepton assignment (choice, documented below).** A real photon or a lepton in the final state is an elementary field with $N_i=1$ and no decay constant.

# Method (steps executed by the script)

1. **State dimension.** From the state normalization, $2[|p\rangle]=[E]+[\delta^3]=1-3$, so $[|p\rangle]=-1$.
2. **Amplitude dimension.** From the definition of $\mathcal M$, $(n+1)[|p\rangle]=[\delta^4]+[\mathcal M]$, so $[\mathcal M]=3-n$.
3. **Decay-constant dimension.** $\langle0|O|H_i(p)\rangle=f_{H_i}\times$(kinematic factor). The operator is a product of $N_i$ quark fields, $[O]=3N_i/2$. At leading twist, the twist (dimension minus spin component along the hadron momentum) equals $N_i$, so the kinematic factor has dimension $N_i/2$: $p^\mu$ for a meson, $p^\mu$ times a nucleon spinor for a baryon. Then $[O]+[|p\rangle]=[f_{H_i}]+N_i/2$ gives $[f_{H_i}]=N_i-1$: $[f_P]=[f_V]=1$, $[f_N]=2$ (consistent with the GeV$^2$ values in [pqcd-nucleon-three-quark-da.md](pqcd-nucleon-three-quark-da.md)). For $N_i=1$ the same expression gives $0$, matching an elementary field without a decay constant.
4. **Sum over the final state.** $\sum_{i=1}^n[f_{H_i}]=N-n$ (SymPy sum over an indexed $N_i$).
5. **Amplitude power.** Write $\mathcal M=(c/f_a)\,m_a^p\prod_if_{H_i}$ and solve $-1+p+(N-n)=3-n$, which gives $p=4-N$.
6. **Phase space, by counting.** $[d^3p/(2E)]=2$ per particle and $[\delta^4]=-4$ give $[d\Phi_n]=2n-4$.
7. **Phase space, explicitly.** The two-body phase space with one massless particle and one of mass squared $q^2$ is $\Phi_2=|\mathbf p|/(4\pi\sqrt s)=(s-q^2)/(8\pi s)$, from the Källén function. The recursion $\Phi_n(s)=\int_0^s\frac{dq^2}{2\pi}\Phi_2(s;q^2,0)\,\Phi_{n-1}(q^2)$, with $\Phi_{n-1}\propto(q^2)^k$, gives a power $k+1$ of $s$, hence $\Phi_n\propto s^{n-2}$. The constant follows as a SymPy product:
$$
\Phi_n=\frac{2^{5-4n}\pi^{3-2n}}{(n-1)!\,(n-2)!}\,m_a^{2n-4},
$$
equal to the standard $(2\pi)^{4-3n}(\pi/2)^{n-1}s^{n-2}/[(n-1)!(n-2)!]$, with $\Phi_2=1/(8\pi)$ and $\Phi_3=m_a^2/(256\pi^3)$. The repository Dalitz normalization with the massless Dalitz area $m_a^4/2$ gives the same $\Phi_3$.
8. **Width power.** $\Gamma\propto m_a^{-1}\,(m_a^{4-N})^2\,m_a^{2n-4}=m_a^{3-2N+2n}$.
9. **Width dimension, general.** $-1+2(3-n)+(2n-4)=1$, and independently from the monomial, $2(-1)+2(N-n)+(3-2N+2n)=1$, for symbolic $n$ and $N$.
10. **Width dimension, per channel.** For each channel the script builds the monomials for $\mathcal M$ and $\Gamma$ and computes their mass dimension by rescaling each dimensionful symbol $X\to\lambda^{[X]}X$.

# Channels

| Channel | $(N_i)$ | $n$ | $N$ | $\mathcal M\propto$ | $\Gamma\propto m_a^{k}$, $k=$ |
|---|---|---|---|---|---|
| $a\to P_1P_2P_3$ | $(2,2,2)$ | 3 | 6 | $(c/f_a)\,m_a^{-2}f_{P_1}f_{P_2}f_{P_3}$ | $-3$ |
| $a\to\gamma P_1P_2$ | $(1,2,2)$ | 3 | 5 | $e\,(c/f_a)\,m_a^{-1}f_{P_1}f_{P_2}$ | $-1$ |
| $a\to VP_1P_2$ | $(2,2,2)$ | 3 | 6 | $(c/f_a)\,m_a^{-2}f_Vf_{P_1}f_{P_2}$ | $-3$ |
| $a\to P_1P_2P_3P_4$ | $(2,2,2,2)$ | 4 | 8 | $(c/f_a)\,m_a^{-4}\prod_if_{P_i}$ | $-5$ |
| $a\to B\bar B$ | $(3,3)$ | 2 | 6 | $(c/f_a)\,m_a^{-2}f_Bf_{\bar B}$ | $-5$ |
| $a\to H_1H_2$ (two mesons) | $(2,2)$ | 2 | 4 | $(c/f_a)\,f_{H_1}f_{H_2}$ | $-1$ |
| $a\to\gamma\gamma$ | $(1,1)$ | 2 | 2 | $\alpha\,(c/f_a)\,m_a^2$ | $3$ |
| $a\to\ell^+\ell^-$ | $(1,1)$ | 2 | 2 | $(c/f_a)\,m_a^2$ (upper bound) | $3$ (upper bound) |

$[\Gamma]=1$ holds in every row (script output). The $3P$ row reproduces the spec scenario $\Gamma\propto m_a^{-3}$.

# Photon and lepton assignment

- **Photon.** The real photon couples point-like to quarks with the dimensionless coupling $e$, and its wave function is a dimensionless polarization vector. It therefore counts as one elementary field, $N_\gamma=1$, in both $N$ and $n$, as in the counting of [@Lepage:1980fj, Sec. 6; @Brodsky:1981kj], where transversely polarized photons are counted. For $a\to\gamma PP$: $N=5$, $n=3$, so $\mathcal M\propto m_a^{-1}$ and $\Gamma\propto m_a^{-1}$. The width exponent $3-2N+2n=3-2\sum_i(N_i-1)$ depends only on $N-n$, to which an elementary field contributes $N_i-1=0$, so it does not change if the photon is left out of both $N$ and $n$. The amplitude exponent $4-N$ and $[\mathcal M]=3-n$ do change, and they are consistent only if the photon is counted in both. Counting the photon in $n$ but not in $N$ ($N=4$, $n=3$) is inconsistent: it gives $\mathcal M\propto m_a^0$, so $[\mathcal M]=1\neq3-n=0$, and $\Gamma\propto m_a^{+1}$. Contributions in which the photon comes from the ALP-photon coupling ($a\to\gamma\gamma^*\to\gamma PP$ with the pion form factor $\propto f_\pi^2/s$) have the same power of $m_a$. The hadronic component of the photon (vector-meson-like part) is power suppressed at large $m_a$ and is not counted.
- **Photon pair check.** The power $\Gamma(a\to\gamma\gamma)\propto m_a^3$ agrees with $\Gamma(a\to\gamma\gamma)=\frac{\pi\alpha^2}{4}|F_{a\gamma\gamma}|^2m_a^3$ in [alp-lepton-pair-normalization.md](../lepton-pair/alp-lepton-pair-normalization.md) (unit test).
- **Lepton pair.** Leptons count as elementary fields, $N_\ell=1$, and the rule gives $\Gamma\propto m_a^3$. This is only an upper bound. For a spin-zero parent and massless leptons the amplitude needs a chirality flip, so the true width carries $m_\ell^2$: the two-photon contribution in [alp-lepton-pair-normalization.md](../lepton-pair/alp-lepton-pair-normalization.md) is $\Gamma\propto\alpha^4m_\ell^2|F_{a\gamma\gamma}|^2m_a$, a suppression $(m_\ell/m_a)^2$ relative to the counting. The lepton pair is not a hadronic channel and is listed only as a check of the bookkeeping.
- **Baryon pair (observation, to be decided in task 2.2).** For a spin-zero parent, angular momentum along the decay axis requires $\lambda_B=\lambda_{\bar B}$, while the helicity rule as read in [pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md) requires $\lambda_B+\lambda_{\bar B}=0$. Both together are impossible for spin $1/2$, so the counting power $m_a^{-5}$ is probably an upper bound for $a\to B\bar B$, with at least one extra power $m_B/m_a$ in the amplitude. The same argument applies to $a\to VV$ in the two-meson row for transverse helicities. Decided in [pqcd-alp-helicity-counting.md](pqcd-alp-helicity-counting.md): no $B\bar B$ and no $VV$ helicity combination is leading power, the largest allowed powers being $\Gamma(a\to B\bar B)\propto m_a^{-7}$ and $\Gamma(a\to V_TV_T)\propto m_a^{-5}$.

# Verification

- `.venv/bin/python scripts/derive_alp_pqcd_counting_rule.py` prints every step in LaTeX (SymPy printer).
- `.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_counting_rule.py` runs 10 tests: $[\mathcal M]=3-n$; $[f_{H_i}]=N_i-1$ with the meson, baryon and elementary values; $p=4-N$; $\Gamma\propto m_a^{3-2N+2n}$; $[\Gamma]=1$ for symbolic $n,N$; $\Phi_n$ power and constant against the standard formula; $\Phi_3$ against the repository Dalitz normalization; $[\Gamma]=1$ and the expected $(n,N,k)$ for each channel; the $a\to\gamma\gamma$ power against the existing width record. All pass (2026-11-29).
- Not checked here: whether the coefficient of the leading power is nonzero in each channel (task 2.2 and section 3 of the change).
