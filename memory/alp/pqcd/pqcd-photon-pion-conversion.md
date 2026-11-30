---
title: Hard pion form factor in ALP photon conversion
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Lepage:1979zb]
provenance: analytical-derivation
---

# Scope and inputs

This is the photon-conversion contribution to $a\to\gamma\pi^+\pi^-$, not the complete amplitude. The photon contact invariant $c_{\gamma A}$ and its normalization are defined in [the photon invariant record](../photon/alp-photon-invariant-from-mixing.md). We use a quark-field basis with $c_q^A=0$, in which the explicit photon coefficient is $c_{\gamma A}$. The low-energy WZW/mixing expression $C_{a\gamma\gamma}(m_a)$ in that record is not extrapolated to high energy. The asymptotic spacelike pion form factor is the result of [@Lepage:1979zb] in [this extract](../../extracts/Lepage:1979zb/meson-form-factor-evolution.md), with $f_\pi\simeq93$ MeV. The calculation assumes massless collinear quarks, asymptotic pion distribution amplitudes, and a large timelike pair invariant mass; it retains the leading one-hard-gluon form factor and the local photon contact. Natural units and the photon conventions of the invariant record are used.

# Calculation

With $q=p_++p_-$, $s=q^2$, real-photon momentum $k$ and polarization $\varepsilon$, the electromagnetic current matrix element is $(p_+-p_-)^\mu F_\pi(s)$. Analytically continuing the tree-level spacelike hard contribution using $Q^2=-s-i0$ gives, away from $s=0$,

$$
F_\pi(s)=-\frac{16\pi\alpha_s f_\pi^2}{s+i0}.
$$

The two-photon vertex of the cited photon record, the virtual-photon propagator, and the electromagnetic current give, up to an overall phase,

$$
\mathcal M=\frac{e^3c_{\gamma A}}{4\pi^2 f_a}\frac{F_\pi(s)}{s}\epsilon_{\mu\nu\rho\sigma}k^\mu\varepsilon^{*\nu}q^\rho(p_+-p_-)^\sigma.
$$

At fixed $s/m_a^2$, the script finds $\mathcal M\propto m_a^{-1}$ and hence $\Gamma\propto m_a^{-1}$, consistent with [the counting record](pqcd-alp-counting-rule-derivation.md). The amplitude vanishes with $\varepsilon\to k$ and changes sign when the charged pion momenta are exchanged. Running and timelike corrections are omitted. The small-$s$ region lies outside this approximation and needs the separately sourced timelike form factor.

# Verification and limitation

```text
.venv/bin/python scripts/derive_alp_pqcd_photon_conversion.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_photon_conversion.py
```

The calculation assembles the photon-conversion contribution from the source-backed form factor and vertex; it does not derive the hard form factor from its quark diagrams. The script also checks the axial-rotation invariance of $c_{\gamma A}$ using the coefficient shifts in the photon invariant record. This test concerns the conversion contribution alone. The [photon–gluon hard-scattering record](pqcd-photon-gluon-diagram-probe.md) treats the gluon and quark sources, relative phase and the charged-pion amplitude at the stated leading-twist and coupling orders; its anomaly shifts remain external inputs and its phase-space boundary is not a physical width prediction.
