---
title: Real-emission gluon and quark interference diagnostic
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Balkin:2025enj, Chetyrkin:1995pd]
provenance: analytical-derivation
---

# Real-emission gluon and quark interference diagnostic

## Assumptions and inputs

The [partonic-width record](pqcd-partonic-tree-widths.md) defines the gluon and pseudoscalar quark interactions in the conventions of `Alda:2026nrd` [@Alda:2026nrd] and the limitations of the inclusive estimate in `Balkin:2025enj` [@Balkin:2025enj]. This diagnostic examines a single equal-mass quark flavour in $a\to q\bar qg$. It keeps the quark mass in the spin trace. Couplings, colour factors and the overall relative Feynman phase are stripped; this is not a physical interference width.

## Calculation and result

The [script](../../../scripts/derive_alp_inclusive_real_interference_probe.py) constructs Dirac matrices for the two quark-line emission diagrams and the gluonic diagram in the quark-pair rest frame. It contracts the latter with the gluon and quark-pair momenta using the Levi-Civita tensor, includes the virtual-gluon propagator, performs the quark spin trace, and sums gluon polarizations. The stripped trace is nonzero for generic nonzero quark mass and vanishes in its massless limit. The quark-line contribution passes the on-shell Ward identity in a spin trace, and the gluon contribution passes it as a matrix identity. The numerical colour trace of the common quark–gluon generators is nonzero. These facts alone do not establish the physical sign or magnitude: the relative Feynman phase and colour and coupling normalizations have not been assembled, and the corresponding virtual correction and its renormalization prescription remain necessary for the inclusive width.

The same script integrates this stripped trace over the exact three-body phase space, retaining the quark mass. With $s_{q\bar q}=(p_q+p_{\bar q})^2$ and $4m_q^2\leq s_{q\bar q}\leq m_a^2$, integration over the angle in the quark-pair rest frame gives the imaginary coefficient
$$
\frac{m_q}{16\pi^3m_a^2}\int_{4m_q^2}^{m_a^2}ds_{q\bar q}\,\frac{(m_a^2-s_{q\bar q})^2}{s_{q\bar q}}\operatorname{artanh}\!\sqrt{1-\frac{4m_q^2}{s_{q\bar q}}}.
$$
This expression includes neither couplings, colour factors, the relative Feynman phase nor the $1/(2m_a)$ initial-state factor. It has mass dimension three and is not a width. The integrand vanishes quadratically at the soft-gluon endpoint; it is finite at the quark-pair threshold for $m_q>0$. This establishes soft finiteness only for the stripped interference term, not for the separate quark-emission rate or the renormalized inclusive sum. The numerical quadrature assumes masses in GeV and takes no physical mass as an implicit input.

For the common colour structure of these two real-emission diagrams, the script separately constructs the fundamental $SU(3)$ generators with $\operatorname{tr}(T^aT^b)=\delta^{ab}/2$ and finds
$$
\sum_a\operatorname{tr}(T^aT^a)=4.
$$
This factor is still stripped from the integral above; its determination does not fix the relative phase or the normalization of either diagram.

As a separate source check, the script subtracts the two-gluon cut in Eq. (12) of `Chetyrkin:1995pd` [@Chetyrkin:1995pd] from its sum over cuts in Eq. (9), retaining the leading term in the paper's heavy-fermion and light-quark mass expansion. This reproduces the leading coefficient in its Eq. (14), including the squared light-mass logarithm. The [source extract](../../extracts/Chetyrkin:1995pd/pseudoscalar-heavy-light-singlet.md) states its range of validity. The two-gluon cut is already represented in the coherent gluon amplitude, so including the unmodified sum over cuts would double count it.

The script also tests a leading-logarithmic matching of that heavy-fermion benchmark. Under the stated assumption that the heavy pseudoscalar coupling matches to $c_{GA}$ with the sign inferred from the heavy-mass limit of the [gluon-loop source](../../extracts/Bauer:2020jbp/gluon-decay-loop-width.md), the heavy coefficient is minus the heavy-flavour $c_q^{AP}$. The script expands [the QCD part of Eq. (76)](../../extracts/Bauer:2020jbp/quark-coupling-running.md) of `Bauer:2020jbp` [@Bauer:2020jbp] through $\alpha_s^2$, using one-loop QCD running and $c_{qq}=2(c_q^{AP})_{qq}$. The resulting shift is positive for increasing scale with positive $c_{GA}$; the fixed-$N_f$ coefficient cancels at this order. The heavy matching-scale logarithm cancels in the quark cut after rewriting the quark coefficient at the ALP scale. The remaining leading-power term is proportional to $-c_{GA}(c_q^{AP})_{qq}$, with the source's $23/6$ constant and light-mass double logarithm.

For comparison to `Chetyrkin:1995pd`, the benchmark uses five active flavours below the heavy threshold, $\alpha_s^{(5)}$ and the $\overline{\mathrm{MS}}$ light-quark mass at the ALP scale, with the paper's pseudoscalar-current prescription for $\gamma_5$. The source retains only the expansion in a light quark much lighter and a heavy quark much heavier than the ALP. The code leaves $N_f$ symbolic for the running check but does not evolve across thresholds. This is a conditional matching check: finite Wilson-coefficient matching at the heavy threshold, omitted mass corrections and an independent sign audit must be settled before using it as a generic ALP correction.

The [heavy-quark effective-coupling extract](../../extracts/Anastasiou:2002wq/heavy-quark-effective-couplings.md) includes a finite axial-current coefficient at the heavy threshold. The script checks its conversion conditionally: if both sources use the same renormalized axial current, field normalization and scheme, requiring the converted coefficient to run according to `Bauer:2020jbp` fixes the source's unnormalized dual to minus twice the Alda dual. Under those assumptions, the finite threshold shifts each diagonal quark invariant by $-c_{GA}(\alpha_s/\pi)^2/4$. This is a consistency condition, not an independent determination of the dual sign or of the finite scheme conversion. It has not been included in the inclusive rate or in the earlier leading-log coefficient.

## Verification

```sh
.venv/bin/python scripts/derive_alp_inclusive_real_interference_probe.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_inclusive_real_interference_probe.py
```

The tests cover both Ward checks, the massless limit, a nonzero physical point and reversal of the longitudinal momentum. The integrated expression is checked against a separate two-dimensional integration of the trace, its mass dimension and its threshold behavior. This phase-space integral is not a complete inclusive computation.
