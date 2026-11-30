---
title: Research memory index
status: mixed
created: 2026-09-22
updated: 2026-11-28
bibtex_keys: []
provenance: assumption
---

# Research Memory

Each record is one auditable concept, derivation, calculation, or decision. Records are grouped below by topic; the records themselves retain their complete original content and front matter. Use lower-case kebab-case names, for example `renormalization-conventions.md`.

## Topic indexes

- [Plan](plan.md) - Long-term project planning.
- [ALP](alp/INDEX.md) — ALP derivations and decay calculations organized by pseudoscalar, photon, and vector final states, with related shared conventions and audits.
- [Kaon states](kaon/INDEX.md) — neutral-kaon projections and related selection-rule diagnostics.
- [K pi rescattering](kpi/INDEX.md) — production kernels, Omnes functions, and isospin breaking.
- [RChT](rcht/INDEX.md) — foundations, odd-sector conventions and operators, normalized kernels, literature prescription matching and flat inputs, external KT amplitude grid adapter, corrected Madrid pion-scattering phase tables, physical-input KT numerical checks and focused original-operator preliminary fit, conditional calibration/profiles, finite ALP target/null audits and matching/completion plans.
- [NLO ChiPT](nlo/INDEX.md) — Extension of the ChiPT Lagrangian to Next to leading order terms, diagonalisation of the resulting quadratic terms and matching to Resonance ChiPT assuming resonance saturation.
- [Literature extracts](extracts/INDEX.md) — source-backed modular paper digests, including Alda:2026nrd's commutator/source conventions and the Bauer photon-operator normalization and tensor convention, and the pQCD exclusive-process inputs (factorization, counting and helicity rules, meson and baryon distribution amplitudes and decay constants), and the treatment of the small-invariant-mass edges of the Dalitz plot in three-body $B$ decays (QCD factorization, HM$\chi$PT, PQCD with two-meson distribution amplitudes, kT/Sudakov regulators).

The ignored [source archive](sources/INDEX.md) contains downloaded source material rather than research records.

```yaml
---
title: Short descriptive title
status: literature # literature | derived | numerical | conjectured | mixed
created: YYYY-MM-DD
updated: YYYY-MM-DD
bibtex_keys: [Author:Year]
provenance: literature # literature | analytical-derivation | numerical-computation | assumption | conjecture
---
```

For derivations, include sections for assumptions, inputs and provenance, method, result, and verification. Link each input to its memory record.
