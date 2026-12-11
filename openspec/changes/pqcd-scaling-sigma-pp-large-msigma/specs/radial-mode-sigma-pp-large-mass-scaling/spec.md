# Spec Delta

## Purpose

Defines the large-$m_\sigma$ power laws of the decay width $\Gamma(\sigma\to P_iP_j)$ in the only-up Murayama model, from the leading-order chiral vertex and from pQCD counting rules, and the indicative mass at which they coincide.

## ADDED Requirements

### Requirement: Asymptotics of the leading-order chiral width
The records SHALL give the large-$m_\sigma$ expansion of $\Gamma(\sigma\to P_iP_j)$ from the existing vertex $g_{ij}$ separately for the charged channels ($\pi^+\pi^-$, $K^+K^-$) and for the neutral channels with an ALP admixture, with the leading power of $m_\sigma$, its coefficient in terms of $f_a$ (or $\kappa_u$) and the first correction. The coefficients SHALL be derived symbolically and checked against the exact width at large $m_\sigma$.

#### Scenario: Charged channels
- **WHEN** $m_\sigma\gg m_i,m_j$ and $g_{ij}=B_0m_u/f_a$
- **THEN** the record states $\Gamma\to B_0^2m_u^2/(16\pi f_a^2m_\sigma)$ for particle-antiparticle pairs, falling like $1/m_\sigma$

#### Scenario: Neutral channels
- **WHEN** $m_\sigma\gg m_i,m_j$ and the pole vertex is the closed form of the width record
- **THEN** the record states the leading power of $m_\sigma$ (expected $m_\sigma^3$) and its coefficient, including the pole-normalization factors $N(m_i^2)$

#### Scenario: Numerical check
- **WHEN** the exact width is evaluated at $m_\sigma\ge10^3\,m_{K}$
- **THEN** it agrees with the asymptotic form up to the stated first correction

### Requirement: pQCD-like scaling from sourced counting rules
The records SHALL derive the power of $m_\sigma$ of the amplitude $\sigma\to P_iP_j$ in the regime where the pair is produced by hard-gluon exchange from the source $\widehat S_{10}$, citing literature for every counting rule used. The derivation SHALL state the helicity selection rule for a scalar current, whether the leading-twist term vanishes, and which higher-twist term (proportional to $B_0$) then dominates. The result SHALL contain a free dimensionless constant, a fixed $\alpha_s$ and no hard-kernel calculation.

#### Scenario: Provenance of the exponent
- **WHEN** the exponent of $m_\sigma$ is inspected
- **THEN** each factor in it is linked to a cited counting rule or to an explicitly labelled assumption

#### Scenario: Unsupported counting rule
- **WHEN** no source fixes the leading twist for the scalar current
- **THEN** the record reports the alternatives with their exponents, labels the choice as an assumption, and does not select one silently

### Requirement: Indicative crossing scale
The records SHALL give, for each channel class, the mass $m_\sigma^\times(\kappa_u)$ at which the pQCD-like width equals the leading-order chiral width, as a function of the free constant. They SHALL state that this is an indicative scale, not a validity boundary and not a switching point, and SHALL relate it to the partial-wave unitarity limit of `murayama-alp-unitarity.md` and to the scale $\Lambda_{\rm QCD}$ used as context.

#### Scenario: Sensitivity to the constant
- **WHEN** the free constant is varied by a stated factor
- **THEN** the shift of $m_\sigma^\times$ follows from the power laws and is reported

#### Scenario: Intermediate region
- **WHEN** the crossing is quoted
- **THEN** the record states that the region around it is described by neither power law and is not modelled in this change

### Requirement: Labelling of results
Every result SHALL carry a status in its front matter (`derived`, `conjectured` or `mixed`) that matches its content. The pQCD-like width SHALL be labelled a scaling estimate with unknown normalization wherever it is plotted or tabulated.

#### Scenario: Plot
- **WHEN** the pQCD-like line is drawn in the $\Gamma(\sigma\to2P)$ plot
- **THEN** its legend or caption states that the normalization is not computed, and the line is not connected to the chiral curve

### Requirement: Reproducibility
Analytical steps SHALL be executable symbolic scripts with unit tests. Numerical inputs SHALL be taken from the existing input module with sourced values, and no physical quantity SHALL be invented.

#### Scenario: Test run
- **WHEN** the new unit tests are run with `.venv/bin/python -m unittest`
- **THEN** they pass
