# Spec Delta

## Purpose

Defines how partial widths for exclusive hadronic ALP decays at high $m_a$ are obtained from the pQCD amplitude, matched to the ChPT amplitude, given an uncertainty, and validated.

## ADDED Requirements

### Requirement: Partial width evaluation
The method SHALL compute $\Gamma(a\to H_1\cdots H_n)$ from the pQCD amplitude by integration over the $n$-body phase space, with the same conventions for identical-particle factors and Dalitz variables as the existing ChPT width scripts.

#### Scenario: Reproduce a ChPT-normalized reference
- **WHEN** the pQCD width is evaluated for a channel already computed in ChPT
- **THEN** the output uses the same normalization conventions, and a deterministic script prints the width with its inputs

### Requirement: Low-invariant-mass edge of the Dalitz plane
The method SHALL give a finite width over the full phase space by describing a pair of final mesons with small invariant mass $s_{ij}$ through the two-meson description, in which the $1/s_{ij}$ pole of the hard-scattering amplitude is replaced by the amplitude for the pair as one state times a sourced timelike form factor, with no fitted cut or damping parameter. The hard and edge descriptions SHALL be separated at the scale and by the criteria stated in the records for three-body $B$ decays, and the correspondence with $a\to3P$ SHALL be labelled as an interpretation.

#### Scenario: Pair with a sourced form factor
- **WHEN** a pair of final mesons has a sourced timelike form factor
- **THEN** the width is finite over the Dalitz plane, the form-factor source is cited, and the fraction of the integral on each side of the separation is reported

#### Scenario: Pair without a sourced form factor
- **WHEN** no sourced form factor exists for a pair
- **THEN** the channel is reported with the label "cut estimate", using a scan of the cut on $s_{ij}/m_a^2$ as the only treatment of the edge, and the pair is listed as unavailable

#### Scenario: No overlap region
- **WHEN** no $m_a$ exists at which both descriptions are valid within the stated criteria
- **THEN** the method reports the largest and smallest $m_a$ examined and marks it unusable below the lowest value at which an overlap exists

### Requirement: Matching to the low-energy amplitude
The method SHALL give a prescription to join the ChPT/resonance width at low $m_a$ to the pQCD width at high $m_a$, stating the matching mass range, the quantity matched (amplitude or width), and what happens in the transition region.

#### Scenario: Channel with a low-energy amplitude
- **WHEN** a ChPT amplitude is available for the channel
- **THEN** the resulting width is continuous across the matching region, or the discontinuity is reported as part of the uncertainty

#### Scenario: Normalization fixed by scaling only
- **WHEN** the hard-scattering amplitude cannot be computed for a channel
- **THEN** the width is given by the counting-rule scaling normalized at the matching mass, and labelled as a scaling estimate

### Requirement: Uncertainty budget
Every reported width SHALL carry separate uncertainties for distribution-amplitude parameters, isospin-breaking inputs, $\alpha_s$ scale choice, helicity-violating and power corrections, endpoint/soft-overlap contributions, and the matching region. The matching-region line SHALL include the variation of a cut on $s_{ij}/m_a^2$ as a cross-check of the two-meson treatment of the edge.

#### Scenario: Scale variation
- **WHEN** the renormalization scale is varied by a stated factor around its central value
- **THEN** the induced change in the width is listed as its own line in the budget

### Requirement: Inclusive duality check
The method SHALL compare the sum of the exclusive widths it can evaluate with the partonic inclusive width at the same $m_a$ and report whether the exclusive sum stays below the inclusive value.

#### Scenario: Exclusive sum exceeds inclusive width
- **WHEN** the sum of exclusive pQCD widths exceeds the inclusive partonic width
- **THEN** the method flags the estimate as invalid at that $m_a$ and does not report it as a prediction

### Requirement: Reproducible records and sources
Each derivation SHALL have an executable script and a memory record linking every input to its source (BibTeX key from INSPIRE-HEP or an explicit assumption), with front matter as required by the repository protocol.

#### Scenario: Input traceability
- **WHEN** a record uses a distribution-amplitude parameter or a decay constant
- **THEN** the record cites its BibTeX key and the script states the value, units and a minimal invocation
