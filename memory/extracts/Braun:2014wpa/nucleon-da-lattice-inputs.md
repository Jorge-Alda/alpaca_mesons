---
title: Nucleon three-quark leading-twist DA definition, f_N and shape parameters (lattice, Nf=2)
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Braun:2014wpa]
provenance: literature
---

Source: [@Braun:2014wpa] (arXiv 1403.4189); TeX in `memory/sources/Braun:2014wpa/tex/DAs_Schiel.tex`. Two flavours of dynamical clover fermions, pion masses down to about 150 MeV.

# Definition and normalization

- Leading-twist nucleon DA $\varphi_N(x_i)$ [@Braun:2014wpa, Eq. (`varphi-N`)]:
$$
\langle0|\epsilon^{ijk}\big(u_i^\uparrow(a_1n)C\slashed n\,u_j^\downarrow(a_2n)\big)\slashed n\,d_k^\uparrow(a_3n)|N(p)\rangle=-\tfrac12f_N\,(p\cdot n)\,\slashed n\,u_N^\uparrow(p)\int[dx]\,e^{-ip\cdot n\sum x_ia_i}\,\varphi_N(x_i),
$$
with chiral quark fields $q^{\uparrow\downarrow}=\tfrac12(1\pm\gamma_5)q$, light-like $n$, charge-conjugation matrix $C$, Wilson lines implied, and relativistic spinor and state normalization.
- Normalization (Eq. (`norm`)): $\int[dx]\,\varphi_N(x_i)=1$, so $\varphi_{00}^N=1$; $f_N$ is the nucleon wave function at the origin (position space) and scales as $f_N(\mu)=f_N(\mu_0)(\alpha_s(\mu)/\alpha_s(\mu_0))^{2/(3\beta_0)}$.
- Shape parameters $\varphi_{nk}^N$ are the coefficients of the expansion in orthogonal polynomials, ordered by increasing anomalous dimension; relations to older coefficients: $\varphi_{10}^N=c_{11}/21$, $\varphi_{11}^N=c_{10}/7$, $\varphi_{20}^N=10c_{22}/63$, $\varphi_{21}^N=2c_{21}/63$, $\varphi_{22}^N=5c_{20}/9$. Momentum fractions: $\langle x_1\rangle=\tfrac13+\varphi_{10}+\tfrac13\varphi_{11}$, $\langle x_2\rangle=\tfrac13-\tfrac23\varphi_{11}$, $\langle x_3\rangle=\tfrac13-\varphi_{10}+\tfrac13\varphi_{11}$.

# Results

- $f_N=2.84(1)(33)\times10^{-3}$ GeV$^2$ at $\mu^2=4$ GeV$^2$ (first error statistical including chiral extrapolation, second from the continuum extrapolation); about $30\%$ smaller than earlier sum-rule estimates [@Braun:2014wpa, Sec. 1].
- Higher-twist couplings at the same scale: $\lambda_1m_N=-3.88(2)(19)\times10^{-2}$ GeV$^3$ and $\lambda_2m_N=7.69(4)(37)\times10^{-2}$ GeV$^3$ (table of results).
- Shape parameters of the nucleon at $\mu^2=2$ GeV$^2$ (comparison table with models): $\varphi_{10}=0.030(7)$, $\varphi_{11}=0.031(4)$, $\varphi_{20}=-0.01(9)$, $\varphi_{21}=-0.06(12)$, $\varphi_{22}=-0.02(15)$. Shape parameters were not extrapolated to the continuum. The valence quarks share the proton momentum in the proportion $37\%:31\%:31\%$ with the larger share on the $u$ quark carrying the proton helicity, and the higher-order moments are compatible with zero within errors [@Braun:2014wpa, abstract and Tables].
- In the same table, the model sets labelled CZ, COZ, KS and SB have $\varphi_{10}\approx0.15$-$0.19$, $\varphi_{11}\approx0.17$-$0.25$, $\varphi_{20}\approx0.3$-$0.65$; the lattice result is about an order of magnitude smaller for the first moments and compatible with zero for the second moments. Interpretation: the old sum-rule models of the nucleon DA (the models labelled CZ, COZ, KS, SB in the source table) are disfavoured at the level of shape parameters.

# Baryon limitation

See the discussion in `../Bali:2015ykx/baryon-octet-da-lattice-inputs.md`.
