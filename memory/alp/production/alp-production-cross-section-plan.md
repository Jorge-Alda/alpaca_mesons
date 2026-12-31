---
title: Plan for the production cross section of a light ALP in pp collisions at the LHC
status: mixed
created: 2026-12-31
updated: 2026-12-31
bibtex_keys: [Alda:2026nrd, Kyselov:2025uez, Ovchynnikov:2025gpx, Blinov:2021say, Chakraborty:2021wda, Bali:2021qem, ALICE:2024vgi, LHCb:2023iyw, Glimos:2026zko, Aloni:2018vki, Fariborz:1999gr, Co:2022bqq, Piparo:2023yam, LHCf:2015rcj, LHCf:2021nbg, Piparo:2023dgd, Fieg:2023kld, Foroughi-Abari:2024xlj, FASER:2018eoc, FASER:2024bbl]
provenance: assumption
---

# Plan for the production cross section of a light ALP in pp collisions at the LHC

**No step has been started.** The user has decided that the very forward region is included; decisions 2–4 of section 7 are open. Statements are labelled [literature], [derived] or [assumption]. Numbers labelled [hand] are order-of-magnitude estimates made for this plan. No script reproduces them, and they must not be quoted as results.

## Summary

- The rate at $p_T\gtrsim5$ GeV is calculable in perturbation theory.
- At lower $p_T$ two parts are under control: decays of narrow hadrons into an ALP, and the neighbourhood of the $\pi^0$, $\eta$ and $\eta'$ poles. Emission in the soft collision at other masses is a model. At 0.6–0.9 GeV we can only give an order of magnitude.
- For the gluonic ALP the decays $\eta,\eta'\to\pi\pi a$ are probably the largest contribution for $m_a\lesssim0.23$ GeV and may be so up to about 0.5 GeV. The pole estimate used in our records does not contain them. They come first in the plan.
- Measured meson spectra contain the squared pole terms of proton bremsstrahlung, but not their interference or the term without a pole. We add this missing part in the very forward region, as a range. At $|y|<4$ no formula for it exists.
- Five steps give the result for $|y|<4$. The sixth gives the very forward region, where only $\pi^0$ and $\eta$ are measured, in part of the range. The rest depends on event generators.

## 1. Goal

$$
\frac{d^2\sigma(pp\to aX)}{dp_T\,dy}\qquad\text{at }\sqrt s=13.6\text{ TeV},\quad m_a<1\text{ GeV},
$$

at order $1/f_a^2$, as a quadratic form in the couplings of the [invariant operator](alp-production-operator.md): $c_{GA}$, the diagonal $c_q^{AP}$ for $u,d,s$, and the off-diagonal $c_q^{AP}$, $c_q^{VS}$ for $s\to d$ and $b\to s$. The diagonal $c_q^{VS}$ drop out in QCD, because they commute with $m_q$ [derived]. The gluonic ALP ($c_{GA}=1$, $c_q^{AP}=c_q^{VS}=0$) is the reference case. The output is one table in $(m_a,p_T,y)$ per product of couplings, with an uncertainty.

Prompt ALPs and ALPs from $K_S$ and $B$ decays are given separately, because the latter two start at a displaced vertex.

### Accuracy to be expected

These are expectations [assumption], to be replaced by the results of the steps. "Pole windows" are the mass ranges around $\pi^0$, $\eta$, $\eta'$ where the pole term dominates.

**Region $|y|<4$:**

| region | what controls it | expected accuracy |
|---|---|---|
| $p_T>5$ GeV, outside the pole windows | collinear factorisation, $a+$jet | about 30% at NLO; LO only to a factor of about 2 |
| $p_T<5$ GeV, $m_a\lesssim0.23$ GeV | $\eta\to\pi\pi a$ with the measured $\eta$ spectrum | factor 1.5–2 |
| $p_T<5$ GeV, $0.23$–$0.5$ GeV | $\eta'\to\pi\pi a$ and soft emission | factor 3 or worse now; about 2 if step 1 succeeds |
| $m_a$ close to $m_\eta$ | pole residue and measured $\eta$ | 20–30% |
| $m_a$ close to $m_{\eta'}$ | pole residue; $\eta'$ measured only above 5 GeV (3 GeV forward) | factor 2 at low $p_T$ |
| $p_T<5$ GeV, $0.6$–$0.9$ GeV | soft emission between the poles | **order of magnitude only**; the variants of step 3 alone differ by a factor 3–5, which does not cover terms without a pole |
| $m_a\to1$ GeV above the $\eta'$ | heavier pseudoscalars missing | **no reliable prediction** |

At $p_T=2$–5 GeV the soft and hard parts are comparable, and the LO scale variation at 3 GeV is a factor of 8 ([record](alp-parton-emission-vs-measured-mesons.md)). There a factor 2–3 is realistic.

**Region $y>4$, $p_T\lesssim1$ GeV.** The data of LHCf cover $x_F>0.25$ ($\pi^0$) and $0.37<x_F<0.93$ ($\eta$), with $x_F=2p_z/\sqrt s$. At 13.6 TeV this means $y\gtrsim8$–9, depending on $m_T$ [hand].

| region | what controls it | expected accuracy |
|---|---|---|
| $4<y\lesssim8.8$ or $x_F$ outside the measured range, all $m_a$ | generator only; no data found | **order of magnitude**, also for $\pi^0$ and $\eta$. The spread of the generators is not an uncertainty |
| $x_F>0.25$, $m_a$ close to $m_{\pi^0}$ | LHCf $\pi^0$, scaled from 7 to 13.6 TeV | 30–50% for $p_T<0.4$ GeV |
| $x_F>0.25$, $m_a\lesssim0.23$ GeV outside the $\pi^0$ window | $\eta\to\pi\pi a$, LHCf $\eta$; $p_T$ dependence from a generator | factor 2–3 |
| $x_F>0.25$, $0.23$–$0.5$ GeV | $\eta'\to\pi\pi a$ without any forward $\eta'$ data; difference (1) | factor 3–5, and this cannot be tested |
| $x_F>0.37$, $m_a$ close to $m_\eta$ | LHCf $\eta$ | 20–35% integrated over $p_T<1.1$ GeV, for $x_F<0.79$; factor 1.5–2 inside the FASER angle |
| $m_a$ close to $m_{\eta'}$ | generator only | **order of magnitude** |
| $0.6$–$0.9$ GeV | soft emission; the negative difference (1) of section 2 can cancel most of the pole terms | **order of magnitude for the upper end; the lower end may remain undetermined** |
| $m_a\to1$ GeV above the $\eta'$ | heavier pseudoscalars missing | **no reliable prediction** |

## 2. Structure of the calculation

$$
d\sigma_a=\underbrace{\sum_H d\sigma_H\otimes{\rm BR}(H\to aX)}_{\text{(A) decays of narrow hadrons}}
+\underbrace{d\sigma_a^{\rm soft}}_{\text{(B) everything else at low }p_T}
+\underbrace{\sum_{ij}f_if_j\otimes d\hat\sigma(ij\to a+\text{jet})}_{\text{(C) hard emission}}
$$

**(A) Decays.** If $\Gamma_H\ll M_H$, production and decay of $H$ factorise up to corrections of order $\Gamma_H/M_H$. The branching ratio is an on-shell amplitude, so it does not depend on the parametrisation [derived]. The hadron yield is measured or measurable.

**(B) Soft emission.** This part is defined as what remains at low $p_T$ after (A). It includes hadronisation and emission from the protons. Its amplitude cannot be calculated. It is fixed at three masses by the poles:

$$
d\sigma_a\;\xrightarrow{\;m_a\to m_P\;}\;\frac{|\langle0|O_a|P\rangle|^2}{f_a^2\,(m_P^2-m_a^2)^2}\,d\sigma_P^{\rm measured},\qquad P=\pi^0,\eta,\eta'.
$$

- This holds for all mechanisms together, because $d\sigma_P^{\rm measured}$ contains all of them [derived]. It requires $|m_a-m_P|$ to be larger than the width of $P$ and than the range where first-order mixing fails.
- (B) at $m_a=m_P$ is therefore the measured spectrum minus the calculated feed-down from the decays in (A). With this definition the sum has the correct limit, and the feed-down is not counted twice.
- The residues are already known well enough. For $c_{GA}$ they are the lattice matrix elements $a_\eta=0.0170(10)$ and $a_{\eta'}=0.0381(84)$ GeV$^3$ at 2 GeV [@Bali:2021qem] [literature]. The LO value $f_\pi\frac{m_0^2}{3}\operatorname{tr}\lambda_P$ from our [content record](alp-neutral-meson-content.md) gives 0.0172 and 0.0480 GeV$^3$ [hand]. The equality of the two normalisations is read from the source and must be checked. The error on the rate is then about 12% for $\eta$ and 45% for $\eta'$.
- Between the poles no theorem applies. The $m_a$ dependence there is an assumption. The spread between acceptable assumptions is only a part of the uncertainty, because terms without a pole are missing.

**(C) Hard emission.** For $p_T\gg1$ GeV collinear factorisation applies. The leading term is $a+$jet, which relative to jets grows as $p_T^2/f_a^2$. A parton that hadronises into an ALP through the poles gives a contribution without this growth, of order $f_\pi^2/f_a^2$. Since $g^*\to ga$ has [no collinear logarithm](alp-gluon-splitting.md), no subtraction is needed and the two can be added at leading power [derived, by power counting]. Near the crossing the possible interference, at most $\pm2\sqrt{d\sigma_{\rm soft}\,d\sigma_{\rm hard}}$, is included in the uncertainty.

**Proton bremsstrahlung.** The measured spectra contain the squared $\pi^0$, $\eta$ and $\eta'$ pole terms of $p\to p\,a$, each in its own spectrum. They contain neither the interference between the poles nor the term without a pole, $-\widetilde S_Bc_{GA}$ [derived; [record](alp-proton-vertex-poles.md)]. The part that is not contained is

$$
d\sigma_{\rm brem}(c^A_{pp})-\sum_{P=\pi^0,\eta,\eta'}d\sigma_{\rm brem}\big(c^A_{pp}\big|_P\big),\qquad\text{all terms at }m_a.\tag{1}
$$

We add the difference (1) to the pole terms with measured spectra. This prescription is our own [assumption]; Foroughi-Abari:2024xlj and Kyselov:2025uez give none. The formula is that of Blinov:2021say; $z$, $H$, $F_1$, $F_{pp^*}$ and $\Lambda$ are defined there and in the record.

- Close to a pole it is negligible relative to the squared pole term, so the limit above is unchanged [derived].
- Elsewhere it can be large and negative. For the gluonic ALP and $\widetilde S_B=0.025$, relative to the sum of the squared pole terms *of bremsstrahlung* (not of all production), it is:

  | $m_a$ [GeV] | 0.05 | 0.25 | 0.40 | 0.65 | 0.75 | 0.85 | 1.0 |
  |---|---|---|---|---|---|---|---|
  | (1) / squared pole terms | +1.28 | −0.42 | +0.14 | −0.84 | −0.96 | −0.54 | +0.19 |

  This does not depend on $y$, $p_T$ or $\Lambda$ if all terms have the same form factors. It depends on $\widetilde S_B$: 0.89 to 1.67 at 0.05 GeV.
- It is added only to variant (i) of step 3, because variant (ii) already has interference between mesons. The interference between emission from the proton and other emission is left out.
- **It is not used for $|y|<4$.** There $H/z\approx m_T\sqrt s\,e^{-y}$: the intermediate proton is off shell by more than 100 GeV$^2$ for $m_a=0.5$ GeV, and still by more than 10 GeV$^2$ for 0.05 GeV [hand]. The formula has no meaning, and the missing terms are an unknown part of the uncertainty.

**The absolute size of (1) is not predicted.** For $m_a=0.5$ GeV and $p_T=0.1$–0.5 GeV, $H/z$ never falls below 0.7–1.1 GeV$^2$: the proton is never close to its mass shell. $F_{pp^*}^2$ changes by orders of magnitude for $\Lambda=0.5$–2 GeV: from 0.006 to 0.91 at $p_T=0.1$ GeV and $y=9$. Step 6 uses LHCf data to limit it.

## 3. Size of the contributions

Gluonic ALP, $|y|<0.8$, per unit of $y$, in pb for $f_a=1$ TeV, all $p_T$ unless stated. All entries are [hand].

| $m_a$ [GeV] | pole estimate, LO (measured) $m_\eta$ | $\eta\to\pi\pi a$ | $\eta'\to\pi\pi a$ | $K_S\to\pi^0a$ | $B\to X_sa$ | $a+$jet, $p_T>3$ (5) GeV |
|---|---|---|---|---|---|---|
| 0.05 | 190 (170) | 2900 | 12–1100 | 100 | ~80 | 55 (38) |
| 0.25 | 150 (100) | 55 | 9–860 | 60 | ~80 | 55 (38) |
| 0.4 | 590 (230) | closed | 9–600 | closed | ~80 | 55 (38) |
| 0.65 | 170 (310) | closed | ~0 | closed | ~80 | 55 (38) |
| 0.85 | 270 (270) | closed | closed | closed | ~80 | 55 (38) |

Inputs:
- $d\sigma_\eta/dy=13.8$ mb from the [data comparison](alp-parton-emission-vs-measured-mesons.md); $\eta'/\eta=0.3$ at all $p_T$ [assumption]; $\pi^0/\eta$ from the generator yields of Co:2022bqq; 0.2 $K_S$ per unit of $y$ and 80 mb [assumption].
- $\eta\to\pi\pi a$ and $K_S\to\pi^0a$: LO amplitudes of the [extract](../../extracts/Blinov:2021say/alp-from-meson-decays.md) [@Blinov:2021say].
- $\eta'\to\pi\pi a$: the lower value is that LO amplitude without the empirical rescaling of the source. The upper value is read by eye from the LHC figure for the gluonic ALP of Kyselov:2025uez, divided by an assumed 0.48 $\eta'$ per collision. **The range of about 100 is the largest uncertainty of a part that is in principle calculable.**
- $B\to X_sa$: read from the same figure, where $c_G=1$ is defined at 1 TeV, and spread over 8 units of $y$ [assumption]. It is zero if $c_q^{VS}$ and $c_q^{AP}$ have no $b\to s$ entry at low energy.

Consequences:
- For $m_a\lesssim0.23$ GeV the rate is dominated by a decay with a measured parent. This is the best controlled low-$p_T$ region outside the pole windows.
- $\eta\to\pi\pi a$ conserves isospin, unlike $\eta\to3\pi$. This is why it is not a small correction [derived].

**Decays that matter depend on the couplings** [derived, from isospin, $C$ and $G$ parity]:

| decay | gluonic ALP | $c_{uu}^{AP}\neq c_{dd}^{AP}$ |
|---|---|---|
| $\eta,\eta'\to\pi\pi a$ | allowed | allowed |
| $K^*\to Ka$ ($m_a<0.40$ GeV) | allowed; about 30% of the pole estimate at 0.25 GeV [hand] | allowed |
| $\rho^\pm\to\pi^\pm a$, $\omega\to\pi\pi a$, $\Delta\to Na$ | isospin violating, negligible away from $m_{\pi^0}$ | allowed, probably large |
| $\rho,\omega,\phi\to\gamma a$ | allowed, small | allowed; $\omega\to\gamma a$ relevant |
| $\rho^0\to\pi^0a$ | forbidden by $C$ | forbidden by $C$ |

$K^*\to Ka$ is in neither of the decay lists of Kyselov:2025uez and Ovchynnikov:2025gpx.

## 4. Steps

Order: 1, 2, 3, 5 for $|y|<4$; step 4 is independent and enters in step 5. Step 6 needs steps 1–3 and generator tables, but not step 4. The result for $|y|<4$ does not wait for step 6. Its limit on $\Lambda$ needs only LHCf data and can be obtained first.

### Step 1. Decay rates into an ALP

- **Question:** what is ${\rm BR}(H\to aX)/f_a^{-2}$ for $\eta$, $\eta'$, $K^*$, $K_S$, and for $\rho,\omega,\Delta$ with quark couplings?
- **Why needed:** probably the largest contribution at low mass, and the part with the largest reducible uncertainty.
- **Inputs:** $\eta\to\pi\pi a$ in the [six-process record](../shared/alp-six-process-amplitudes.md) (existing). $\eta'\to\pi\pi a$ has the same LO form. $a\to\eta\pi\pi$ with scalar resonances in Aloni:2018vki (literature; this part is not yet extracted), taken there from the $\eta'\to\eta\pi\pi$ fit of Fariborz:1999gr. $K\to\pi a$ in [Blinov:2021say](../../extracts/Blinov:2021say/alp-from-meson-decays.md) and in the [flavour-changing amplitudes](../two-pseudoscalar/alp-flavour-violating-two-pseudoscalar-amplitudes.md). $B\to Ka$ in the [extract](../../extracts/Chakraborty:2021wda/b-to-s-alp-gluon-coupling.md). $K^*\to Ka$ is missing. Measured $\eta'\to\eta\pi\pi$ and $\eta\to3\pi$ widths and Dalitz distributions are missing from the bibliography.
- **Method:** crossing of existing amplitudes. For $\eta'$, add scalar exchange and $\pi\pi$ rescattering, fixed by the measured $\eta'\to\eta\pi\pi$. For $m_a\to m_\eta$ the amplitude must reduce to the residue times $\eta'\to\eta\pi\pi$.
- **Finished when:** each amplitude is independent of the parametrisation, the limits at the poles hold, and $\eta'\to\eta\pi\pi$ is reproduced within 20%.
- **Change of course:** if two amplitudes that both describe $\eta'\to\eta\pi\pi$ still differ by more than a factor of 3 at $m_a=0.15$–0.5 GeV, quote that as the uncertainty and do not refine the soft part (B) in this range. Drop every decay below 10% of the total at all $m_a$ and $p_T$.

### Step 2. Spectra of the parent hadrons and of the ALPs from their decays

- **Question:** what are the $p_T$ and $y$ distributions of ALPs from decays?
- **Why needed:** it converts step 1 into $d^2\sigma/dp_Tdy$, and gives the feed-down to be subtracted in step 3.
- **Inputs:** $\eta$ at 13 TeV [@ALICE:2024vgi; @LHCb:2023iyw] (existing). $\eta'$ only above 5 GeV [@Glimos:2026zko] or 3 GeV [@LHCb:2023iyw]. $K_S$ and $K^*$ spectra and the $b$ cross section are missing from the bibliography.
- **Method:** two-body and three-body decay kinematics applied to the measured spectra. The $\eta'$ below its first data point is taken with two extrapolations: constant $\eta'/\eta$ and constant ratio at equal transverse mass. The change from 13 to 13.6 TeV is a few per cent [assumption] and enters as an uncertainty.
- **Finished when:** the $\eta$ from $\eta'\to\eta\pi\pi$ is below the measured $\eta$ at every $p_T$, and the extrapolation uncertainties are stated.
- **Change of course:** if the feed-down exceeds the measured $\eta$ anywhere, the $\eta'$ extrapolation is wrong and must be lowered first.

### Step 3. Soft emission between the poles

- **Question:** how does (B) depend on $m_a$ between $m_\pi$, $m_\eta$ and $m_{\eta'}$?
- **Why needed:** it dominates at 0.5–0.9 GeV for $p_T\lesssim3$ GeV.
- **Inputs:** residues from Bali:2021qem and the content record, spectra and feed-down of step 2 (existing after step 2).
- **Method:** four variants, all with the correct value at the three poles by construction. (i) Meson contributions added without interference. (ii) The ALP replaces a meson formed from a $u\bar u$, $d\bar d$ or $s\bar s$ pair, with the amplitude given by the corresponding entry of $\mathbb M_a^{-1}(\mathcal C)$, which includes the interference of the mesons for each flavour. Each is evaluated at equal $p_T$ and at equal transverse mass. The physical $m_\eta$ is used in all of them. The envelope is the result for the pole terms.
- **What is missing:** two of the four variants include interference between mesons, but none has a term without a pole. No formula for such a term exists at $|y|<4$. The proton vertex shows how large the effect can be where the poles cancel: the term without a pole changes $|c^A_{pp}|^2$ by factors of 1.9 at 0.65 GeV and 0.4 at 0.75 GeV [hand, from the [record](alp-proton-vertex-poles.md)]. The envelope is therefore not a full uncertainty.
- **Test before use:** fix the mass dependence with the $\pi^0$ and $\eta$ data after subtraction of feed-down, predict the $\eta'$ spectrum, and compare with ALICE and LHCb data at $p_T>3$–5 GeV. This tests the dependence on mass and on the flavour singlet together. It says nothing on terms without a pole.
- **Finished when:** the four variants and the test exist. More variants do not add information.
- **Change of course:** if the test fails by more than the envelope, the envelope at $m_a>m_\eta$ is widened to the size of the failure. At 0.6–0.9 GeV and low $p_T$ only an order of magnitude is stated, whatever the envelope. If the envelope exceeds a factor of 10 elsewhere, the same applies there. The event generators already need an extra suppression of the $\eta'$ by 0.12–0.2 [@Glimos:2026zko], so some failure must be expected.

### Step 4. Hard emission at NLO

- **Question:** by how much do the LO $a+$jet rates change, and what is their real uncertainty?
- **Why needed:** it fixes the whole result above 5 GeV. The present scale variation is accidentally small at 7–13 GeV.
- **Inputs:** LO [amplitudes](alp-parton-two-to-two-amplitudes.md) and [rates](alp-parton-production-rates.md) (existing). The NLO result for a pseudoscalar Higgs in the limit of a heavy top has the same operator $G\widetilde G$. One candidate paper is arXiv:hep-ph/0210369. Only its abstract has been seen, and it is not in the bibliography.
- **Method:** use the published NLO coefficients or an existing public code. Do not repeat the NLO calculation. Check that $m_a\ll p_T$ causes no large logarithms.
- **Finished when:** NLO spectra with scale and PDF errors exist for 3–50 GeV, and their LO part reproduces our record.
- **Change of course:** if NLO/LO exceeds 2 or the scale variation does not shrink at 5 GeV, raise the lower limit of the perturbative region to the $p_T$ where it does. If no code works for $m_a<1$ GeV, keep LO and a factor of 2.
- Independent of steps 1–3. Charm and bottom with $(c_q^{AP})_{qq}\neq0$ are excluded here; see the decisions.

### Step 5. Sum and uncertainty

- **Question:** what is $d^2\sigma/dp_Tdy$ at $|y|<4$, and which part limits it in each region?
- **Method:** add (A), (B) and (C). Include the interference bound where (B) and (C) are within a factor of 10. Integrate for the regions used by experiments.
- **Finished when:** the three pole limits hold, the result is independent of the parametrisation, every row of the first table in section 1 has a number or the statement that there is none, and the comparison with Kyselov:2025uez is explained term by term.
- **Change of course:** if one input dominates the uncertainty everywhere, improve only that input.

### Step 6. Very forward region, $y>4$ and $p_T\lesssim1$ GeV

- **Question:** what is the spectrum of ALPs at $y>4$, and what flux enters FASER?
- **Why needed:** the prediction used by FASER:2024bbl has only meson mixing with EPOS-LHC spectra, which do not describe the measured forward $\eta$ (section 5).
- **Structure:** as for $|y|<4$: decays (A), and soft emission (B) fixed at the poles; the difference (1) is added. Hard emission does not contribute at these $p_T$. For $p_T>5$ GeV step 4 holds also at $y>4$.
- **Range needed for FASER** [hand]: $\theta<0.21$ mrad [@FASER:2018eoc] and an energy above 1.5 TeV [@FASER:2024bbl] mean $x_F>0.22$, with $p_T<0.3$ GeV at the threshold.
  - Pole terms: the $\eta$ is not measured for $0.22<x_F<0.37$ (1.5–2.5 TeV), the $\pi^0$ not below about 0.25.
  - $\eta\to\pi\pi a$: the ALP takes at most 65–75% of the $\eta$ momentum for $m_a<0.23$ GeV. The parent has $x_F>0.30$–0.34, mostly inside the measured range.
  - With the 100 GeV threshold of FASER:2018eoc ($x_F>0.015$) most of the flux is outside the measured range.
- **Inputs:**
  - $\pi^0$: LHCf at 7 TeV, $8.8<y<10.8$, $p_T<1$ GeV [@LHCf:2015rcj]. The step to 13.6 TeV assumes Feynman scaling (same spectrum at equal $x_F$ and $p_T$), so the window becomes $9.5<y<11.5$ [hand]. This was tested between 2.76 and 7 TeV to about 20%, for $p_T<0.4$ GeV and $x_F\gtrsim0.46$ only. Data at 13 TeV are preliminary [@LHCf:2021nbg; @Piparo:2023dgd].
  - $\eta$: LHCf at 13 TeV, $0.37<x_F<0.93$, integrated over $p_T<1.1$ GeV [@Piparo:2023yam]. The $p_T$ dependence and smaller $x_F$ come from a generator. In the bin 0.79–0.86, Table 3 gives $1.15\times10^{-4}$ and HEPData $1.48\times10^{-4}$; this must be resolved before use.
  - $\eta'$, $K_S$: generator only.
  - Generators: none describes both $\pi^0$ and $\eta$ within errors. QGSJET II-04 is the closest, but a factor 2 low for the $\eta$ at $x_F<0.72$. The PYTHIA tune of Fieg:2023kld used the $\eta$ only for validation, and is high by about 5–7 above $x_F=0.7$.
- **Prerequisite:** spectra of $\pi^0$, $\eta$, $\eta'$, $K_S$ in $(x_F,p_T)$ at 13.6 TeV from at least three generators. Published tables are sufficient, because only spectra of single hadrons enter. The first place to look is the FORESEE package used by FASER:2024bbl (content not checked). PYTHIA8 is not installed, and is needed only if the tables are missing or incomplete.
- **Method:**
  1. Correct each generator by the ratio of data to generator, in $(x_F,p_T)$ for the $\pi^0$ and in $x_F$ for the $\eta$. Take the $\eta'$ both with the factor of the $\eta$ and without.
  2. Calculate (A) and (B) as in steps 2 and 3, and add (1) to variant (i).
  3. **Upper limit on $\Lambda$ [assumption, to be tested].** Evaluate the same formula for $p\to p\,\pi^0$ and $p\to p\,\eta$ and require that it does not exceed the LHCf spectra. $F_{pp^*}$ increases with $\Lambda$, so each meson gives an upper limit, and the lower one is used. If even $F_{pp^*}=1$ does not exceed the data, that value is used. The difference (1) is varied from zero to its value at the limit. The result is a range, without a central value.
  4. **Positivity.** The LHCf condition holds at $m_a=m_P$, where (1) does not matter. The sum stays positive if the bremsstrahlung of each $P$ does not exceed the $P$ term of (B) at the same $z$, $p_T$ **and $m_a$**, after subtraction of feed-down [derived]. This second condition is imposed at every $m_a$. For the $\eta'$ it compares only with a generator, so it is not a constraint from data.
- **What the limit on $\Lambda$ assumes:** (a) no destructive interference between bremsstrahlung and other production of the same meson; (b) the same $\Lambda$ for all mesons and the ALP; (c) a given $F_1(k^2)$, since data limit only its product with $F_{pp^*}$; (d) that a limit integrated over $p_T$ (the $\eta$) holds at each $p_T$. Foroughi-Abari:2024xlj compares the $\rho^0$ with data in this way at $\sqrt s=27.5$ GeV and calls it an approximate upper bound. For $H/z>4\,\mathrm{GeV}^2$ (about $y<7.5$ at $m_a=0.5$ GeV) (1) is not used.
- **Finished when:** the limit on $\Lambda$ is known for both mesons and the edges of $\widetilde S_B$, and the FASER flux is given with and without (1), with the fraction from parents at measured $x_F$.
- **Change of course** (the factors are our choice):
  - A generator is accepted only if, *before* the correction, it agrees within a factor 2.5 with the $\pi^0$ yield for $p_T<0.4$ GeV and with the $\eta$ at $0.37<x_F<0.65$. Agreement afterwards proves nothing. If none is accepted, only $x_F$ spectra from measured parents are quoted ($m_a$ near $m_{\pi^0}$ and $m_\eta$, and $\eta\to\pi\pi a$), and no FASER flux.
  - If the accepted, corrected generators differ by more than a factor 2 in the $\eta$ inside the FASER angle, the $\eta$ part is quoted only integrated over $p_T<1.1$ GeV.
  - If (1) at its limit lowers the pole terms by more than a factor 2, the value without (1) is quoted as the upper end, and the lower end as undetermined. We expect this at 0.65–0.85 GeV.
  - If (1) at its limit exceeds the pole terms, for the gluonic ALP possible only near 0.05 GeV, a prediction is given only if (A) dominates.

## 5. What this adds to the literature

Kyselov:2025uez and Ovchynnikov:2025gpx already contain most mechanisms, including $\eta,\eta'\to\pi\pi a$, $K_S$ and $B$ decays. **Their framework with corrections is close to sufficient at low $p_T$. A new generator study is not needed for $|y|<4$.** The corrections are:

1. **Residues at the poles** [derived from their printed equations; not yet checked by a script]. For $\delta=0$ their coefficients for the $\eta$ and the $\eta'$ are proportional to each other: $\Theta_{\eta'a}=\sqrt2\,\Theta_{\eta a}$. Both contain both poles. The squared rate at the $\eta$ pole is then proportional to $N_\eta+2N_{\eta'}$ instead of $N_\eta$, and at the $\eta'$ pole to $N_{\eta'}+\frac12N_\eta$ instead of $N_{\eta'}$. For $N_{\eta'}/N_\eta=0.3$–0.4 this is too large by 1.6–1.8 and 2.3–2.7. The $s\bar s$ part of the ALP does not enter, so their fragmentation rate vanishes near 0.73 GeV, where $s\bar s$ should remain. The reason is that $\pi^0P\to\pi^0a$, used to define $\Theta$, sees only light quarks. Independence of the parametrisation is satisfied but does not guarantee the residue. This must be confirmed before it is stated in the paper.
2. Normalisation to measured $\eta$, $\eta'$ spectra instead of generator yields.
3. $K^*\to Ka$.
4. Hard emission with $p_T$, absent for $m_a<1.5$ GeV in their figures. It is the largest gain for transverse detectors.
5. An uncertainty for the $m_a$ dependence between the poles. The 20% of Kyselov:2025uez is only the variation of the generator tune.
6. The very forward region. The photon search of FASER:2024bbl uses mixing with $\pi^0$, $\eta$, $\eta'$ with EPOS-LHC spectra. It has no $\eta,\eta'\to\pi\pi a$, no bremsstrahlung and no hadronisation at the true mass. Its Fig. 15 also shows $B\to X_sa$, although its text excludes it for this model. EPOS-LHC overshoots the measured $\eta$ by a factor 1.35 at $x_F\approx0.4$, rising to 20 at $x_F\approx0.9$. Step 6 uses LHCf data and adds the missing parts.

## 6. What not to calculate

- **$gg\to a$ for $m_a<1$ GeV.** Its only scale is $m_a$, below the range of the PDFs and of perturbative QCD.
- **A parton shower with $g\to ga$.** There is no collinear logarithm and single-emitter factorisation fails ([record](alp-gluon-splitting.md)).
- **The full rate of proton bremsstrahlung as an additional term.** Its squared pole terms would be counted twice. Only the difference (1) is added, and only in step 6.
- **Low-mass dileptons as a test.** Below about 0.6 GeV they come mostly from Dalitz decays, and above from the $\rho$, $\omega$ [assumption; no source consulted]. They test vector-meson decays and the $\rho$ line shape, not soft emission of a pseudoscalar, its interference or the gluonic coupling.
- **A matching function for 2–5 GeV.** It adds a free choice and no information.
- **NLO chiral corrections to the residues.** The lattice values are available.
- **$K^\pm$ and $K_L$ decays** in the prompt rate. They decay metres away; an experiment that sees them needs its own simulation.
- **Mixing with $\pi(1300)$, $\eta(1295)$ and heavier states.** No production data exist.
- **A new tune or code for hadronisation.**
- **Higher orders of soft emission.** No expansion parameter exists.

## 7. Decisions for the user

1. **Region: decided.** The very forward region is included (step 6).
2. **Scale of the couplings:** at low energy (then $B\to X_sa$ appears only through explicit $b\to s$ entries), or at a high scale such as 1 TeV (then running induces $b\to s$, and $B$ decays can compete with $a+$jet at a few GeV)? The recommendation is low-energy couplings, with $b\to s$ and $s\to d$ entries as independent inputs.
3. **Couplings in the first result:** the gluonic ALP only, or also $c_q^{AP}$ for $u,d,s$? The second adds $\rho$, $\omega$, $\Delta$ decays. The recommendation is the gluonic ALP first, with amplitudes kept general. If $c$ and $b$ couplings are wanted, emission from heavy quarks must be added to step 4.
4. **Mass range:** is it acceptable to give only an order of magnitude for 0.6–0.9 GeV at low $p_T$, and in the very forward region possibly only an upper end? If not, this mass range should be left out from the start.

## 8. Risks

1. **$m_a$ dependence of soft emission.** Equal $p_T$ and equal transverse mass may differ by about 4 at low $p_T$ [hand]. No data on a pseudoscalar between the poles exist.
2. **Terms without a pole at $|y|<4$** are unknown.
3. **$\eta'$ at low $p_T$.** 92% of the pole estimate lies below 2 GeV, and the $\eta'$ is not measured below 5 GeV (3 GeV forward), and no data were found for $y>4$. The absolute normalisation of Glimos:2026zko may also be off by 1.83.
4. **Amplitude of $\eta'\to\pi\pi a$.** LO is too small by a large factor for $\eta'\to\eta\pi\pi$, and the correction may not carry over to $m_a\neq m_\eta$.
5. **Bremsstrahlung.** LHCf data may give no useful limit on $\Lambda$, and $F_1$ at timelike $k^2$ is unknown.
6. **Forward spectra.** The $\eta$ at $x_F<0.37$ and its $p_T$ dependence rest on generators that miss the measured $\eta$ by factors of up to 20.
7. **$b\to s$ contribution**, which depends on physics above the electroweak scale.

## 9. Corrections to earlier statements

- "Pole estimate" is not the full low-$p_T$ rate. It misses $\eta\to\pi\pi a$ below 0.27 GeV. The [comparison with emission from partons](alp-parton-emission-vs-measured-mesons.md) and Appendix B of the draft compare with the pole estimate only. The conclusion for $p_T>5$ GeV probably survives, because the ALP takes only part of the $\eta$ momentum [hand], but it must be checked in step 5 at $m_a=0.05$ GeV.
- Appendix B states that adding the pole estimate and emission from partons double counts unless they are restricted to separate ranges of $p_T$. At leading power for $p_T\gg1$ GeV the sum is allowed. The statement is correct only near the crossing.
- "Bremsstrahlung is double counting and is never added", in an earlier version, holds only for the squared pole terms.
- The factor 3–5 given earlier for 0.6–0.9 GeV covered only the variants of step 3, not the full uncertainty.
- The earlier statement that no $\eta$ is measured above $y\approx4$ is wrong: LHCf measures $\eta$ and $\pi^0$ very forward. The gap is $4<y\lesssim8.8$.
- Decays cannot simply be added to an estimate that uses inclusive measured yields. Near a pole this counts them twice, because the measured $\eta$ already contains $\eta'\to\eta\pi\pi$.
- "Measured yields fix the rate at $m_a=m_P$" holds for the $\eta$ and $\pi^0$, but not for the $\eta'$ at low $p_T$.
- $\rho$, $\omega$ and $\Delta$ decays are important for the $\pi^0$, but not for the gluonic ALP.

## 10. Consultation

The first version was reviewed once by `brainstormer`. Its objections are adopted above. Two of them limit later choices:

- The quark-pair variant is not a central value. Its cancellation at 687 MeV moves to about 733 MeV with the physical $m_\eta$.
- The original coefficients of Kyselov:2025uez must not be used as part of the uncertainty, since they are wrong at the poles.

The difference (1) and step 6 were not part of that review.
