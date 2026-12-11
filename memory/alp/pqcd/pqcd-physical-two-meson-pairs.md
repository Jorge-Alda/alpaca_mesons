---
title: Physical pseudoscalar pairs and conserved quantum numbers
status: derived
created: 2026-11-30
updated: 2026-11-30
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# Inputs, scope and conventions

The particle and flavour conventions are those of `Alda:2026nrd`, as recorded in the [flavour projection](pqcd-alp-flavour-projection.md). The nine physical mesons are $\pi^0,\pi^+,\pi^-,K^+,K^-,K^0,\bar K^0,\eta,\eta'$. The strange kaons are flavour states, not the weak-decay states $K_S,K_L$. Electric charge is in units of the proton charge; strangeness is dimensionless, with $S(K^+)=S(K^0)=+1$ and $S(K^-)=S(\bar K^0)=-1$. Electromagnetic charge and QCD strangeness are exact in the strong sector. No isospin-symmetry relation is used, and generic ALP sources are not assumed to conserve strangeness. Weak mixing is omitted from this strong-interaction inventory.

# Method and result

The [script](../../../scripts/derive_two_meson_pair_inventory.py) takes the nine species and enumerates unordered combinations with replacement. It adds their charges and strangeness, applies charge conjugation to each particle, and checks whether another meson in the stated set can compensate the pair charge in a decay of a neutral ALP. There are $45$ pairs. Of these, $39$ have a charge-compatible third pseudoscalar, and $6$ have $|Q|=2$ and cannot occur in such a neutral three-pseudoscalar final state. This is only a charge check: masses, thresholds, strangeness-changing source structure, parity, charge conjugation of a complete final state, and dynamical zeros can impose further restrictions. In particular, a charge-compatible pair is not asserted to have a nonzero amplitude with a single ALP insertion.

The charge-conjugate column records the conjugate particle species, not a relation between complex-conjugate out-state amplitudes. A pair that maps to itself as an unordered set is not automatically a charge-conjugation eigenstate for a specified momentum ordering; constructing the appropriate charge-conjugation projection and fixing phase conventions is a separate step. Identical bosons obey Bose exchange symmetry, while distinct self-conjugate mesons need not have the same partial-wave restrictions as identical mesons.

For a vacuum-to-pair matrix element of a bilocal quark operator $\bar q_i\Gamma q_j$, the last columns list flavours allowed by the exact electric-charge and strangeness selection rules. In this matrix-element orientation, the operator has the charge and strangeness of a quark of flavour $i$ minus those of flavour $j$: the field $\bar q_i$ creates a quark and $q_j$ creates an antiquark. A purely gluonic operator is flavour neutral and hence can contribute only if the pair has zero charge and zero strangeness. These conditions are necessary, not sufficient: $\Gamma$, $C$, parity, angular momentum, Bose exchange and dynamics can give additional zeros. The table applies to any bilocal quark Dirac structure and to flavour-neutral gluonic operators; it does not establish which leading-twist operators occur in the ALP factorization formula or determine any corresponding matrix element.

Pairs with $|S|=2$ or $|Q|=2$ cannot be created by a single three-flavour quark bilinear or a purely gluonic operator from the vacuum in QCD. This is a statement about those operators, not about the existence of the pair, a full ALP amplitude, or a general multiparton matrix element: operators carrying more quark fields can have different flavour quantum numbers. ALP sources need not conserve strangeness, but a given vacuum-to-pair QCD matrix element still obeys the stated operator selection rules.

The table follows; its output can be regenerated with the invocation below.

| Pair | Q/e | S | Charge-conjugate pair | Charge-compatible bachelor | Allowed quark flavours | Gluon operator |
|---|---:|---:|---|---|---|---|
| $\pi^0\pi^0$ | $0$ | $0$ | $\pi^0\pi^0$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $\pi^0\pi^+$ | $1$ | $0$ | $\pi^0\pi^-$ | yes | $\bar ud$ | no |
| $\pi^0\pi^-$ | $-1$ | $0$ | $\pi^0\pi^+$ | yes | $\bar du$ | no |
| $\pi^0K^+$ | $1$ | $1$ | $\pi^0K^-$ | yes | $\bar us$ | no |
| $\pi^0K^-$ | $-1$ | $-1$ | $\pi^0K^+$ | yes | $\bar su$ | no |
| $\pi^0K^0$ | $0$ | $1$ | $\pi^0\bar K^0$ | yes | $\bar ds$ | no |
| $\pi^0\bar K^0$ | $0$ | $-1$ | $\pi^0K^0$ | yes | $\bar sd$ | no |
| $\pi^0\eta$ | $0$ | $0$ | $\pi^0\eta$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $\pi^0\eta'$ | $0$ | $0$ | $\pi^0\eta'$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $\pi^+\pi^+$ | $2$ | $0$ | $\pi^-\pi^-$ | no | none | no |
| $\pi^+\pi^-$ | $0$ | $0$ | $\pi^-\pi^+$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $\pi^+K^+$ | $2$ | $1$ | $\pi^-K^-$ | no | none | no |
| $\pi^+K^-$ | $0$ | $-1$ | $\pi^-K^+$ | yes | $\bar sd$ | no |
| $\pi^+K^0$ | $1$ | $1$ | $\pi^-\bar K^0$ | yes | $\bar us$ | no |
| $\pi^+\bar K^0$ | $1$ | $-1$ | $\pi^-K^0$ | yes | none | no |
| $\pi^+\eta$ | $1$ | $0$ | $\pi^-\eta$ | yes | $\bar ud$ | no |
| $\pi^+\eta'$ | $1$ | $0$ | $\pi^-\eta'$ | yes | $\bar ud$ | no |
| $\pi^-\pi^-$ | $-2$ | $0$ | $\pi^+\pi^+$ | no | none | no |
| $\pi^-K^+$ | $0$ | $1$ | $\pi^+K^-$ | yes | $\bar ds$ | no |
| $\pi^-K^-$ | $-2$ | $-1$ | $\pi^+K^+$ | no | none | no |
| $\pi^-K^0$ | $-1$ | $1$ | $\pi^+\bar K^0$ | yes | none | no |
| $\pi^-\bar K^0$ | $-1$ | $-1$ | $\pi^+K^0$ | yes | $\bar su$ | no |
| $\pi^-\eta$ | $-1$ | $0$ | $\pi^+\eta$ | yes | $\bar du$ | no |
| $\pi^-\eta'$ | $-1$ | $0$ | $\pi^+\eta'$ | yes | $\bar du$ | no |
| $K^+K^+$ | $2$ | $2$ | $K^-K^-$ | no | none | no |
| $K^+K^-$ | $0$ | $0$ | $K^-K^+$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $K^+K^0$ | $1$ | $2$ | $K^-\bar K^0$ | yes | none | no |
| $K^+\bar K^0$ | $1$ | $0$ | $K^-K^0$ | yes | $\bar ud$ | no |
| $K^+\eta$ | $1$ | $1$ | $K^-\eta$ | yes | $\bar us$ | no |
| $K^+\eta'$ | $1$ | $1$ | $K^-\eta'$ | yes | $\bar us$ | no |
| $K^-K^-$ | $-2$ | $-2$ | $K^+K^+$ | no | none | no |
| $K^-K^0$ | $-1$ | $0$ | $K^+\bar K^0$ | yes | $\bar du$ | no |
| $K^-\bar K^0$ | $-1$ | $-2$ | $K^+K^0$ | yes | none | no |
| $K^-\eta$ | $-1$ | $-1$ | $K^+\eta$ | yes | $\bar su$ | no |
| $K^-\eta'$ | $-1$ | $-1$ | $K^+\eta'$ | yes | $\bar su$ | no |
| $K^0K^0$ | $0$ | $2$ | $\bar K^0\bar K^0$ | yes | none | no |
| $K^0\bar K^0$ | $0$ | $0$ | $\bar K^0K^0$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $K^0\eta$ | $0$ | $1$ | $\bar K^0\eta$ | yes | $\bar ds$ | no |
| $K^0\eta'$ | $0$ | $1$ | $\bar K^0\eta'$ | yes | $\bar ds$ | no |
| $\bar K^0\bar K^0$ | $0$ | $-2$ | $K^0K^0$ | yes | none | no |
| $\bar K^0\eta$ | $0$ | $-1$ | $K^0\eta$ | yes | $\bar sd$ | no |
| $\bar K^0\eta'$ | $0$ | $-1$ | $K^0\eta'$ | yes | $\bar sd$ | no |
| $\eta\eta$ | $0$ | $0$ | $\eta\eta$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $\eta\eta'$ | $0$ | $0$ | $\eta\eta'$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |
| $\eta'\eta'$ | $0$ | $0$ | $\eta'\eta'$ | yes | $\bar uu$, $\bar dd$, $\bar ss$ | yes |

# Verification

```sh
.venv/bin/python scripts/derive_two_meson_pair_inventory.py
.venv/bin/python -m unittest discover -s scripts -p test_two_meson_pair_inventory.py
```

The tests check all 45 distinct unordered pairs, all nine identical pairs, charge-conjugation involution and sign reversal, strangeness assignments, the charge-sector counts, and representative neutral, charged and exotic operator selections. No mass value is used.
