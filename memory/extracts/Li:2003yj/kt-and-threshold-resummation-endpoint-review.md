---
title: Review statements on when kT factorization is needed and how kT and threshold resummation smear endpoint singularities
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Li:2003yj, Li:2001ay, Botts:1989kf, Li:1992nu]
provenance: literature
---

Source: [@Li:2003yj] (arXiv:hep-ph/0303116, review), TeX in `memory/sources/Li:2003yj/tex/qcdb.tex`, Section "kT factorization" (starting at the section heading $k_T$ Factorization), subsection "kT Resummation", and the hard-scattering discussion of the $B\to\pi$ form factor. Only these parts were read.

- Criterion for the choice of factorization: for exclusive processes the range of parton momentum fractions $x$ is not controllable and must be integrated from 0 to 1, so the endpoint region is unavoidable. "If no end-point singularity is developed, collinear factorization works. If such a singularity occurs, indicating the breakdown of collinear factorization, $k_T$ factorization should be employed." Collinear factorization is the $b\to0$ limit of kT factorization [@Li:2003yj].
- Double logarithms $\alpha_s\ln^2(Qb)$ from the overlap of soft and collinear regions are resummed into a Sudakov factor ($k_T$ resummation, following [@Botts:1989kf; @Li:1992nu]). The Sudakov factor controls $k_T^2$ to be roughly $O(\Lambda m_B)$ by suppressing $k_T^2\sim O(\Lambda^2)$; then $\alpha_s(\sqrt{\Lambda m_B})/\pi\sim0.13$ is small enough to justify the PQCD evaluation of heavy-to-light form factors [@Li:2003yj].
- Threshold resummation as an alternative or complementary smearing: when the endpoint region is important, double logarithms $\alpha_s\ln^2x$ are organized into a jet function $J(x)$, diminishing at $x\to0,1$ (see [@Li:2001ay]; [threshold-resummation-jet-function.md](../Li:2001ay/threshold-resummation-jet-function.md)). An approximate form quoted from the literature: $J(x)=\frac{2^{1+2c}\Gamma(3/2+c)}{\sqrt\pi\,\Gamma(1+c)}[x(1-x)]^c$, $c\approx0.3$, normalized to unity [@Li:2003yj, Eq. (`trs`)].
- "Either threshold or $k_T$ resummation smears the end-point singularity. However, to suppress the soft contribution sufficiently, both resummations are required, such that reasonable values of the $B\to\pi$ form factors can be obtained" [@Li:2003yj].
- In the two-body analysis the endpoint singularity of the heavy-to-light form factor is logarithmic at twist 2 and linear at twist 3 in collinear factorization [@Li:2003yj].
