# Spec Delta

## Purpose

Defines how the amplitude for an ALP decaying into an exclusive hadronic state is constructed in collinear perturbative QCD for $m_a$ of a few GeV and above, and which constraints it must obey.

## ADDED Requirements

### Requirement: Collinear factorized amplitude
The method SHALL express $\mathcal{M}(a\to H_1\cdots H_n)$ at leading power as the convolution of the distribution amplitudes of the final hadrons with a perturbative hard-scattering amplitude $T_H$ computed from the partonic ALP interactions as described in Alda:2026nrd (same Lagrangian, couplings and conventions, with no separate parametrization).

#### Scenario: Meson final state
- **WHEN** the final state contains only pseudoscalar or vector mesons
- **THEN** the amplitude is written with one distribution amplitude per meson, an explicit $T_H$ at lowest order in $\alpha_s$, and the renormalization scale stated

#### Scenario: Baryon or higher-Fock-state hadron
- **WHEN** the final state contains a baryon
- **THEN** the number of valence constituents of that hadron enters the counting rule, and the three-quark distribution amplitude is identified or its absence is declared as a limitation

### Requirement: Field-redefinition invariance
The pQCD amplitude SHALL be invariant under the chiral field redefinitions of the quark and gluon fields, and SHALL depend on the ALP couplings only through $c_{GA}=c_G+\operatorname{tr}c_q^A$, $c_q^{AP}=c_q^A-c_q^P$ and $c_q^{VS}=c_q^V-c_q^S$. It SHALL NOT contain $c_G$, $c_q^A$, $c_q^P$, $c_q^V$ or $c_q^S$ separately.

#### Scenario: Redefinition test
- **WHEN** a constant chiral rotation or an anomaly-shifting redefinition is applied to the input couplings
- **THEN** the amplitude is unchanged, verified symbolically on $T_H$

#### Scenario: Coupling dependence
- **WHEN** the amplitude is written for a channel
- **THEN** it is a sum of terms linear in $c_{GA}$, $c_q^{AP}$ and $c_q^{VS}$, each with its own hard-scattering coefficient

### Requirement: Dimensional counting rule
The method SHALL give the high-energy scaling $\mathcal{M}\propto (c/f_a)\, m_a^{4-N}\prod_i f_{H_i}$ with $N$ the total number of valence constituents, and the corresponding width scaling, verified by an executable dimension check.

#### Scenario: Three-pseudoscalar channel
- **WHEN** the channel is $a\to P_1P_2P_3$ ($N=6$)
- **THEN** the scaling is $\Gamma\propto m_a^{-3}$ at fixed decay constants, and the script confirms mass dimension 1 for $\Gamma$

#### Scenario: Two-hadron channel allowed by parity
- **WHEN** a two-hadron channel is allowed by the selection rules
- **THEN** its scaling follows from the same formula with the appropriate $N$ and $n=2$

### Requirement: Hadron helicity conservation
The method SHALL state the helicity selection rule $\sum_i\lambda_i=0$ for leading-power amplitudes and treat helicity-violating amplitudes as power-suppressed, with the suppression stated for each channel type.

#### Scenario: Transverse vector pair
- **WHEN** the channel contains two transversely polarized vector mesons
- **THEN** the leading-power amplitude is classified as allowed or forbidden by the rule, and any nonzero estimate is labelled as power-suppressed

### Requirement: Inherited selection rules
The pQCD amplitude SHALL vanish for exactly the channels and polarization/flavour structures for which the corresponding ChPT amplitude vanishes by charge, parity, $C$ and strangeness, and SHALL carry the same flavour dependence on $c_{GA}$, $c_q^{AP}$ and $c_q^{VS}$ where these exact symmetries fix it. Isospin and $G$-parity SHALL NOT be assumed to be exact: the corresponding zeros SHALL hold only in the limit $m_d-m_u\to0$ without $\pi^0$–$\eta$–$\eta'$ mixing, and the amplitude SHALL be given with its isospin-breaking terms.

#### Scenario: Channel forbidden by an exact symmetry
- **WHEN** a final state is forbidden by charge, parity, $C$ or strangeness
- **THEN** the pQCD hard-scattering sum over diagrams and the flavour projection of the distribution amplitudes give zero for that state, verified symbolically

#### Scenario: Channel forbidden only in the isospin limit
- **WHEN** a final state is forbidden by isospin or $G$-parity (for example $a\to3\pi$ through $c_{GA}$)
- **THEN** the amplitude is nonzero for $m_u\neq m_d$ and vanishes in the limit $m_d-m_u\to0$ without mixing, verified symbolically, and its size is stated

#### Scenario: Flavour structure
- **WHEN** a channel is allowed
- **THEN** the pQCD amplitude is decomposed onto the same flavour invariants as the ChPT amplitude, and the coefficients that differ between the two descriptions are listed

### Requirement: Isospin breaking by construction
The method SHALL NOT assume isospin symmetry. It SHALL keep $m_u\neq m_d$, flavour-dependent distribution amplitudes for each meson (including odd Gegenbauer moments for $\pi^\pm$ and $\pi^0$) and $\pi^0$–$\eta$–$\eta'$ mixing as inputs, each with a source or an explicit label as a conjecture. A conjectured input SHALL NOT enter a central value.

#### Scenario: Sourced input
- **WHEN** an isospin-breaking parameter is used in a central value
- **THEN** the record cites its BibTeX key and the script states its value, units and renormalization scale

#### Scenario: Input without a source
- **WHEN** no source exists for an isospin-breaking parameter
- **THEN** the parameter is labelled as a conjecture, is varied only in the uncertainty budget, and is listed in the record

### Requirement: Documented assumptions and failure regions
The method SHALL record each approximation (leading twist, lowest order in $\alpha_s$, neglected hadron masses, asymptotic or Gegenbauer-truncated distribution amplitudes) and the kinematic regions where the factorized description fails. Isospin symmetry SHALL NOT appear among the assumptions.

#### Scenario: Soft sub-system
- **WHEN** two final hadrons have small invariant mass relative to $m_a$
- **THEN** the amplitude in that region is flagged as outside the collinear pQCD description and is given by the two-meson description with a sourced timelike form factor, as specified in the widths capability
