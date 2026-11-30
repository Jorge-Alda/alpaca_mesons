---
title: Charged-pion edge angular dependence of the three-pion hard amplitude
status: numerical
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Krankl:2015fha, Chen:2002th]
provenance: numerical-computation
---

# Charged-pion edge angular dependence of the three-pion hard amplitude

## Inputs and assumptions

The [hard-convolution record](pqcd-alp-da-convolution.md) and its executable calculation supply the leading-twist $c_{GA}$ amplitude for $a\to\pi^0(p_1)\pi^+(p_2)\pi^-(p_3)$, with the leading-order neutral-meson inputs of `Alda:2026nrd` [@Alda:2026nrd]. This diagnostic uses asymptotic pion distribution amplitudes, massless external kinematics and the same approximations as that record. The charged-pion pair is $(23)$.

The [script](../../../scripts/derive_alp_pqcd_three_pion_edge_residue.py) samples the interior hard expression with the small pair invariant and the other invariant ratios supplied explicitly. Values below are divided by $\alpha_s^3c_{GA}/(m_a^2 f_a)$; the unit values used by the code for those factors are normalization choices, not physical coupling or mass inputs. The displayed result is in GeV$^3$ because it retains the sourced pion decay constants and neutral generators.

## Result

| $s_{23}/m_a^2$ | $s_{12}/(m_a^2-s_{23})$ | $s_{23}\mathcal M f_a/(\alpha_s^3c_{GA})$ in GeV$^3$ |
|---|---|---|
| $10^{-4}$ | $0.2$ | $-0.01004415$ |
| $10^{-4}$ | $0.5$ | $-0.00805378$ |
| $10^{-6}$ | $0.2$ | $-0.01003000$ |
| $10^{-6}$ | $0.5$ | $-0.00804362$ |

At $s_{23}/m_a^2=10^{-6}$ the values agree between 32 and 64 quadrature points per momentum fraction to better than $3\times10^{-7}$ relative. The displayed $64$-point values change by less than $0.02\%$ between $s_{23}/m_a^2=10^{-5}$ and $10^{-6}$. These checks support, but do not prove analytically, a nonconstant limiting residue. The script also samples exchanged charged-pion kinematics; the result is symmetric under their interchange, consistent with [the charge-conjugation record](pqcd-three-pion-edge-charge-conjugation.md).

A scalar-current form factor depending only on $s_{23}$ times a genuine scalar two-body coefficient depending on the ALP and pair momenta alone has no dependence on the internal charged-pion angle. It cannot reproduce the nonconstant limiting residue shown here. The vector-current ansatz is instead odd under charged-pion interchange and is excluded for this $C$-even contribution, as derived in the charge-conjugation record. A $C$-even two-pion distribution amplitude with its angular dependence and a process-dependent hard coefficient can contain additional information; neither is determined by a single scalar form factor. The [source extract](../../extracts/Krankl:2015fha/edge-factorization-two-pion-da.md) states that the isosinglet leading-twist two-pion distribution amplitude has a vanishing zeroth moment, while the isovector zeroth moment gives the pion vector form factor [@Krankl:2015fha]. The scalar model in [the two-meson record](pqcd-two-meson-da-and-timelike-form-factor.md) comes with a twist-3 assignment in the $B$-decay power counting [@Chen:2002th]; this alone does not determine its ALP coefficient or ALP power counting.

This is a diagnostic of the existing central hard expression near its boundary. It does not calculate the nonperturbative edge amplitude, establish an overlap region, or provide a physical width. In particular, replacing the full pole by a single sourced form factor and an angle-independent scalar two-body coefficient would not reproduce the displayed hard-limit angular dependence.

## Verification

```sh
.venv/bin/python scripts/derive_alp_pqcd_three_pion_edge_residue.py --points 32
.venv/bin/python scripts/derive_alp_pqcd_three_pion_edge_residue.py --points 64
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_three_pion_edge_residue.py
```

The tests check the invariant mapping, a nonzero and $C$-even hard contribution, and a nonconstant even dependence at a small but finite pair invariant. The quadrature comparison is a numerical check, not a source for a new two-pion distribution amplitude.
