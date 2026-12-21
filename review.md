I read the whole draft, worked out several of its formulas by hand and with a throwaway Python check in the scratch directory, and compared it with the project extracts for Ruiz-Femenia:2003jdx and Kampf:2011ty. No repository files were changed, so there is no commit message. Findings are ordered by how much they affect the headline results.

## A. Problems that affect the central claims

**1. The $U(3)$ EOM patch is a choice of a free coupling, not a consistency requirement** (`sec_odd_rcht.tex`, Eqs. u3-eom-patch and rf-kampf-dictionary)
- In Ruiz-Femenia:2003jdx, $\mathcal O^1_{VVP}$ (coefficient $d_1$) contains $\nabla u$ and $\mathcal O^2_{VVP}$ (coefficient $d_2$) is a genuine $\langle\{V,V\}\chi_-\rangle$ operator. The $\langle VVP\rangle$ OPE fixes only the sum $d_1+8d_2$, and $\kappa_2^{VV}=d_1/8+d_2$.
- With the octet EOM the split between them is unobservable. In $U(3)$ it is observable, because $\chi_-$ and $-2i\nabla u$ differ by the $m_0^2$ term.
- The dictionary sets $d_2=0$, and the patch then applies the $m_a^2$ substitution to all of $\kappa_2^{VV}$. The "bare $\chi_-$" column of Table `u3-eom-pole-test` corresponds to the opposite extreme ($d_1=0$). It is not "unphysical" or "spurious"; it is another value of a parameter the OPE leaves free.
- Consequence: some value of $d_2$ will reproduce $F_{\eta'\gamma\gamma}^{\rm exp}$. The text currently presents the patch as a derived result (abstract, conclusions). It should be stated as an assumption, and $d_2$ should be varied.

**2. The $\eta'$ deficit comes from the $\mathcal O(m_P^2/M_V^4)$ term, not from $F_0\neq f_\pi$**
- Every entry in the $U(3)$ column of Table `u3-eom-pole-test` (degenerate $M_V$) equals $F_{\rm WZW}\,(1-x)$ with $x=4\pi^2 f_\pi^2 m_P^2/(N_c M_V^4)$:
  - $x = 0.57\%$ for $\pi^0$ ($0.2775$, matches)
  - $x = 7.7\%$ for $\eta$ ($0.2704$, matches)
  - $x = 28.9\%$ for $\eta'$ ($0.2594$, matches)
- The leading-order WZW value for $\eta'$ ($0.3648$) is already close to experiment ($0.3437$). The deficit is created by the same term that produces the spurious sign flip at $1.78\,\mathrm{GeV}$, and that term depends on $d_2=0$ (point 1).
- So the statements "independent confirmation … deficit originates in even-parity singlet mixing" (`sec_nlo_comparison.tex`) and the $F_0/f_\pi$ attribution in (v) are not supported by the draft's own numbers.

**3. The uncertainty budget leaves out effects the draft itself documents** (Tables `unc-ee`/`unc-mumu`)
- **The $m_a^2$ term carries no error**, yet it is 31% of the anomaly at $m_a=1\,\mathrm{GeV}$. Its coefficient $d_1-d_3=-f_\pi^2/(8F_V^2)$ is justified only by an unspecified "leading off-shell chiral relation".
- **Degenerate versus split masses inside this term** already moves the $\eta'$ value by 5.6% ($0.2593$ vs $0.2739$). This is not in the budget either.
- **Leading order versus NNLO at $m_a\to0$:** the draft's own comparison with Li:2026xhe gives a 3.4–5.4% shift on the amplitude, i.e. 7–11% on the rate. The budget quotes $\mathrm{Tot}_\eta = 0.70\%$ at $0.05\,\mathrm{GeV}$ and $0.47\%$ at $0.25\,\mathrm{GeV}$.
- **The leading-order $m_\eta$ offset (54 MeV)** shifts both the pole and $m_a^*$. Quoting $m_a^*=0.6263\,\mathrm{GeV}$ to four digits is not justified.
- **"16–20%" is used as the headline** (three-regime table, `sec_nlo_comparison.tex`, conclusions), and `sec_nlo_comparison.tex` calls it the "$\eta'$ normalization systematic". In the tables, 16–20% is the $\eta$ bound; the $\eta'$ envelope is 62–79%.

**4. The recommended baseline and the published predictions do not match**
- Hypothesis 3 is declared the clean baseline (abstract, Sec. 4.3, Table `three-regime`), but Tables `gluophilic-ee`/`-mumu`, Eq. `zero-crossing-rates` and the collider numbers are all computed in Hypothesis 2.
- Table `pole-validation` uses narrow $\omega/\phi$ at the $\eta'$ mass, while the predictions at $0.85$–$1.0\,\mathrm{GeV}$ use dressed $\omega/\phi$. The validation therefore does not test the configuration used for the predictions.

**5. The singly virtual $1/Q^2$ coefficient is not the Brodsky–Lepage value, and it is inconsistent with the doubly virtual one**
- In Hypothesis 3, $\lim Q^2F(-Q^2,0)$ equals $N_cM_V^2/(24\pi^2f_\pi^2)\approx0.88$ of the OPE value $\bar F^a_{\rm asym}$ (0.89 with $f_\pi=92.32$). The text claims "Brodsky–Lepage scaling" but shows only the $1/Q^2$ falloff, not the coefficient.
- The singly virtual tail scales as $N_cM_V^2\langle Q^2\hat c^A\rangle$ with no singlet evolution. The doubly virtual tail uses $f_\pi^2$ and $E_0$. Both are fixed by the same axial matrix element, so they should be normalized together.
- Dispersive dressing ($R^{\rm eff}\neq R$) shifts the singly virtual coefficient further, and the softened scheme does not compensate for it.
- $E_0(\mu\to\infty)$ is used, although the virtualities that matter in the loop are $\sim s_m$.

**6. The "asymptotic" piece reaches into the resonance region near $m_a=1\,\mathrm{GeV}$** (Eq. `s-thr-asym`)
- At $m_a=1\,\mathrm{GeV}$, the branch point is $\sqrt{s_{\rm thr}}=0.62\,\mathrm{GeV}$ for $s_m=1.5$ and $0.52\,\mathrm{GeV}$ for $s_m=1.3$, i.e. below $M_\rho$. This contradicts "neither distorts low-energy observables".
- At $s_m=1.3$ the bound $s_m>\tfrac54m_a^2$ holds with only a 4% margin. "Satisfies … cleanly" overstates it.

**7. The $3\pi\gamma$ cut is missing over most of its range**
- $\omega$ is narrow for $m_a<0.75\,\mathrm{GeV}$, so the $3\pi\gamma$ cut is absent between $3M_\pi$ and $0.75\,\mathrm{GeV}$.
- The abstract, Sec. 5 and the conclusions nevertheless claim the draft captures the cuts "above $2M_\pi$".

## B. Statements contradicted by the draft's own tables

- **"H2→H3 shifts Re $\mathcal A_\ell$ by at most 0.55%":** for $\eta'\to\mu\mu$ the shift is $2.85\to2.75$, i.e. 3.5%. For $\eta\to\mu\mu$ it is 1.3%.
- **Selective validation:** the text omits $\eta'\to\mu\mu$ (Re $\mathcal A$ off by 2.0–2.8σ) and $\eta\to\mu\mu$ (3.3σ). The $\eta$ row compares amplitudes evaluated at different masses, so it is not a validation, and the attribution "tracks the mass offset" is never demonstrated.
- **"Hadronic cuts reduce $|\mathrm{Im}\,\mathcal M|$ below $|\mathrm{Im}_{\gamma\gamma}|$":** at $0.65\,\mathrm{GeV}$, $|\mathrm{Im}\,\mathcal M| > |\mathrm{Im}_{\gamma\gamma}|$ in both channels.
- **"$\mu\mu$ exceeds $ee$ by 500–1000× everywhere above $2m_\mu$":** the ratio is 1853 at $0.65\,\mathrm{GeV}$ and 8554 at $m_a^*$.
- **Table `decay-regimes`:** the range $\Gamma_{\mu\mu}/\Gamma_{\gamma\gamma}=(4.7\text{–}6.5)\times10^{-6}$ excludes the $0.65\,\mathrm{GeV}$ point ($1.50\times10^{-5}$).
- **"Bounded $\mathcal O(m_q/M_P^2)$" H2–H3 shift:** by Eq. `pi1300-suppression` the factor is $m_a^2/(M_P^2-m_a^2)$, which is about 1.4 at $1\,\mathrm{GeV}$. The range is written "3.4–4.3%" in one place and "3.5–4.3%" in another.
- **$\bar F^{\eta'}_{\rm asym}$ shortfall:** it is 10–22%, not "10–20%".
- **$f_\pi$:** $93$ and $92.32\,\mathrm{MeV}$ are mixed between sections.
- **Factor of 2:** $8\pi^2f_aF(0,0)=2\hat c_\gamma$, which does not equal $\hat c_\gamma/c_G$ unless it is normalized per $C_G=2c_G$. This needs to be stated explicitly.
- **$\pi(1300)$ scan:** it uses constant complex widths, which the preceding bullet says break analyticity.
- **"Chiral limit $m_a\to0$":** $m_a$ is an external mass; the chiral limit is $m_q\to0$.
- **Hypothesis 1** is never defined.
- **Conclusions:** "Three extensions" is followed by four bullets.

## C. Collider section: claims beyond what is computed

- **No widths or production rates for these claims:** Br and $c\tau$ for $405$–$1000\,\mathrm{MeV}$, the "LHCb $f_a\sim0.3$–$5\,\mathrm{TeV}$" reach, and "dimuons outperform $\gamma\gamma$". The draft computes no $\Gamma(3\pi)$, $\Gamma(\pi\pi\gamma)$, $\Gamma(\eta\pi\pi)$, and no production rates.
- **The Dalitz decay $a\to\gamma\mu^+\mu^-$ is missing.** It follows directly from the draft's own $F(s,0)$. By analogy with $\eta$ ($3.1\times10^{-4}$ vs $5.8\times10^{-6}$), it is the larger dimuon source.
- **"Suppressed by $m_d-m_u$"** ($\rho^\pm\to\pi^\pm a$, $\omega/\phi\to\rho a$): the draft's own ~17% isospin enhancement of $\hat c_\gamma$ shows that $(m_d-m_u)/(m_d+m_u)\approx0.28$ is not small. The actual suppression depends on $m_a$.

## D. Magnetic field and astrophysics

The magnetic-field formulas are internally consistent: Eqs. `bfield-continuum-ratio` and `bfield-lll-ratio` both follow from Eq. `rest-frame-bfield-width`. The problems are in `sec_astrophysics.tex`:

- **Table `astro-scoping`, row 1 is kinematically impossible.** $E_a=m_a=100\,\mathrm{MeV}$ gives $|\vec p|=0$, but $p_\perp=70\,\mathrm{MeV}$ is used, and $\ell_{\gamma\gamma}$ is computed with $\beta\gamma=1$.
- **The table's assumptions are spatially incompatible.** It assumes a uniform field over $R_B=10\,\mathrm{km}$ and $\omega_p\ll m_a$. But inside $10\,\mathrm{km}$ the text itself gives $\omega_p\sim6$–$11\,\mathrm{MeV}$, and degenerate electrons ($\mu_e\gg E_e$) Pauli-block the pairs, which is not mentioned. Outside, $B\propto r^{-3}$.
- **The deposition is placed "behind the shock at 20–100 km"**, but the conversion is computed for $r\le10\,\mathrm{km}$.
- **$|\Pi|\sim(0.5$–$1\,\mathrm{MeV})^2$ uses the lowest-Landau-level Schwinger mass**, while in the same benchmark $n_{\max}\gg1$ ($8B_e=4.7\times10^{-4}\ll p_\parallel^2=5\times10^{-3}\,\mathrm{GeV}^2$). At $10^{15}\,\mathrm{G}$ that formula would give $0.17\,\mathrm{MeV}$ anyway.
- **The pair-production row** depends on $\Pi(p;B)$ at finite $p_\perp$, which the section itself lists as an open ingredient.
- **The "strong-coupling window" is not free.** $g_{a\gamma\gamma}\sim10^{-7}$–$10^{-5}\,\mathrm{GeV}^{-1}$ corresponds, through the draft's own relation with $\hat c_\gamma=-1.858\,c_G$, to $f_a/c_G\approx0.4$–$43\,\mathrm{TeV}$. "At fixed $g_{a\gamma\gamma}$" is therefore not an independent choice for a gluophilic ALP, and the $10^{52}$–$10^{53}\,\mathrm{erg}$ emission assumes free streaming without checking reabsorption at these $f_a$.

## E. Checks that came out consistent

- Width formulas, the $\gamma\gamma$-cut values, $\Gamma_{ee}(0.05)$, the widths at $m_a^*$, the quadrature totals and the $c\tau$ values.
- Hypothesis 3 is exactly the $M_P\to\infty$ limit of Hypothesis 2 at the coupling level.
- The algebra behind $s_m>\tfrac54m_a^2$, which is consistent with the Passarino–Veltman internal masses.
- The sign-flip mass of $1.78\,\mathrm{GeV}$, the threshold coefficients in $E_0$, and the LEC numerics in Sec. 7.
- The kinematic reaches in Sec. 6 and the $C$/$G$ selection rules.

I can file beads issues for these items or hand the text fixes to the `drafter`. Points A1–A3 need new numerical runs (varying $d_2$ and the coefficient of the $m_a^2$ term), which would go to the `coder`.