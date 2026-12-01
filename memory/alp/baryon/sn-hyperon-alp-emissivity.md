---
title: PNS ALP emissivity from hyperon transitions with a massive ALP
status: numerical
created: 2026-11-30
updated: 2026-11-30
bibtex_keys: [Alda:2026nrd]
provenance: numerical-evaluation
---

# PNS ALP emissivity from $\Lambda\to na$, $\Sigma^0\to na$, $\Sigma^+\to pa$

## Assumptions and inputs

- Pointlike LO baryon vertex of [Alda:2026nrd, Sec. V] as in [finite-mixing-baryon-couplings.md](finite-mixing-baryon-couplings.md), $\mathcal L=\partial_\mu a\,\bar B_f\gamma^\mu(c^V+c^A\gamma_5)B_i/f_a$, with $D_B=0.80$, $F_B=0.46$. No form factors; pole normalisation $1+O(f_\pi^2/f_a^2)$ dropped.
- Only the $sd$ sources are on: $c^{VS}_{ds}=c^{VS}_{sd}=v$, $c^{AP}_{ds}=c^{AP}_{sd}=a$, real. Off-diagonal sources are traceless, so $c_{GA}=0$ and no $\pi^0,\eta$ mixing arises.
- PNS model and emissivity formula of Camalich et al. (arXiv:2002.04623, Sec. III.D, Eq. 13), generalised to $m_a\neq0$ and to Σ channels: free finite-$T$ Fermi gases, chemical equilibrium $\mu_i=B_i\mu_n+Q_i(\mu_\nu-\mu_e)$ ($\mu_{\Lambda}=\mu_{\Sigma^0}=\mu_n$, $\mu_{\Sigma^+}=\mu_p$), $n_B=0.16\,\mathrm{fm}^{-3}$, $Y_L=0.3$, $T=30$ MeV. Hyperon potentials and ALP trapping are ignored; the ALP escapes freely.

## Couplings and width

For $B_1$ final, $B_2$ initial, with $X=\mathbb M_a^{-1}(\mathcal C)$ and unit $sd$ sources,

$$
X_{ds}=-\frac{m_K^2}{m_K^2-m_a^2}\,c^{AP}_{ds},\qquad m_K^2=B_0(m_d+m_s).
$$

The Section V coefficients reproduce the Camalich et al. table: $\Lambda\to n$ has $|c^V|=\sqrt{3/2}$, $|c^A|=(D+3F)/\sqrt6$ at $m_a=0$; $\Sigma^+\to p$ has $1$ and $|D-F|$; $\Sigma^0\to n$ has $c^V$ smaller than that of $\Sigma^+\to p$ by $1/\sqrt2$.

Using $\bar u_f\slashed q u_i=(m_i-m_f)\bar u_fu_i$ and $\bar u_f\slashed q\gamma_5u_i=-(m_i+m_f)\bar u_f\gamma_5u_i$, the spin-summed rate has no V–A interference:

$$
\Gamma=\frac{|\vec p|}{8\pi m_i^2f_a^2}\Bigl\{(m_i-m_f)^2c_V^2\bigl[(m_i+m_f)^2-m_a^2\bigr]
+(m_i+m_f)^2c_A^2\bigl[(m_i-m_f)^2-m_a^2\bigr]\Bigr\},
$$

with $|\vec p|=\lambda^{1/2}(m_i^2,m_f^2,m_a^2)/2m_i$. The axial term vanishes at $m_a=m_i-m_f$ faster than the vector term, in addition to the shared $|\vec p|$ factor.

## Emissivity

For a free-streaming ALP of energy $E_a=E_i-E_f$,

$$
Q=\int\!\frac{2\,d^3p}{(2\pi)^3}\,f_i(E)\,\frac{m_i}{E}\,\Gamma\;
\frac{1}{E_+-E_-}\int_{E_-}^{E_+}\!dE_f\,(E-E_f)\bigl[1-f_f(E_f)\bigr],
$$

$$
E_\pm=\frac{E E^*\pm p k^*}{m_i},\qquad E_+-E_-=\frac{2pk^*}{m_i},
$$

where $E=\sqrt{p^2+m_i^2}$, $\Gamma$ is the rest-frame width, $m_i/E$ is the time-dilation factor, and $E^*,k^*$ are the final-baryon energy and momentum in the initial-baryon rest frame. The inner integral divided by $E_+-E_-$ is the average over the final-baryon lab energy $E_f$ of the energy carried off, $E_a=E-E_f$, weighted by the final-state blocking factor $1-f_f$. The density in $E_f$ is flat on $[E_-,E_+]$ because the rest-frame decay is isotropic ($E_f$ is linear in $\cos\theta^*$ and $\cos\theta^*$ is uniform). For $m_a=0$ this is Eq. (13) of Camalich et al. The prefactor derived here is $m_i^3$ where their printed Eq. (13) has $m_n^3$; the Boltzmann non-relativistic limit reproduces their Eq. (14) within 15% (unit test).

## Results ($T=30$ MeV, $\rho=2.68\times10^{14}$ g/cm$^3$)

Emissivity coefficients in erg s$^{-1}$ g$^{-1}$ per $(c/f_a)^2=1\,\mathrm{GeV}^{-2}$, $m_a=0$; V per $(c^{VS}_{ds}/f_a)^2$, A per $(c^{AP}_{ds}/f_a)^2$:

| channel | V | A |
|---|---|---|
| $\Lambda\to na$ | $6.7\times10^{38}$ | $3.5\times10^{38}$ |
| $\Sigma^0\to na$ | $7.7\times10^{37}$ | $8.9\times10^{36}$ |
| $\Sigma^+\to pa$ | $4.8\times10^{37}$ | $5.5\times10^{36}$ |

- Dividing by $f_1^2=3/2$ or $g_1^2$, the Λ result is $4.5\times10^{38}$ for each, versus $3.6\times10^{38}$ in their Eq. (15), a 25% difference under the map $1/F^{V,A}\leftrightarrow c^{V,A}/f_a$.
- The Σ channels add 19% (V) and 4% (A) at $T=30$ MeV, and 36% (V) and 10% (A) at $T=40$ MeV. Σ$^-\to na$ is forbidden by charge conservation.

Sum over the three channels, relative to $m_a=0$:

| $m_a$ (MeV) | V | A |
|---|---|---|
| 50 | 0.96 | 0.90 |
| 100 | 0.84 | 0.62 |
| 150 | 0.56 | 0.19 |
| 170 | 0.33 | 0.04 |

The suppression begins well below the $\Lambda\to na$ threshold $m_\Lambda-m_n=176$ MeV. It comes from the width factors above, from stronger Pauli blocking of the slower recoil neutron, and for A it partly cancels against the kaon-pole enhancement $(1-m_a^2/m_K^2)^{-2}$, about 1.2 at 150 MeV. The Σ channels open at about 250 MeV, so their relative weight grows with $m_a$.

## Caveats

No hyperon potentials (Σ repulsion would reduce the Σ gain), no realistic EoS or temperature profile, no ALP trapping or absorption (likely important for $m_a\sim100$ MeV). The $T$ dependence is strong (their quoted factor ~100 for $T=20$–$40$ MeV).

## Reproducibility

[`scripts/sn_hyperon_alp_emissivity.py`](../../../scripts/sn_hyperon_alp_emissivity.py); the module exposes `epsilon(cA_over_fa, cV_over_fa, ma, T, nB=0.16, YL=0.3, lambda_only_gas=False, boltzmann=False)`, with couplings in GeV$^{-1}$ ($c^{AP}_{ds}/f_a$, $c^{VS}_{ds}/f_a$) and $m_a$, $T$ in GeV (all dimensionful quantities in the script are in GeV or powers of GeV, except $\epsilon$), returning $\epsilon$ in erg s$^{-1}$ g$^{-1}$ for each of the three channels. Checks: `python -m unittest scripts/sn_hyperon_alp_emissivity.py`. Follow-ups are tracked in Beads issue alp-62s.
