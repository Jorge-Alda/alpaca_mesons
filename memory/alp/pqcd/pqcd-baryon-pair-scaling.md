---
title: Baryon-pair hard-scattering coupling and mass counting
status: derived
created: 2026-11-29
updated: 2026-11-30
bibtex_keys: [Alda:2026nrd, Brodsky:1981kj, Lepage:1979za, Lepage:1980fj]
provenance: analytical-derivation
---

# Scope, inputs and assumptions

Natural units are used; masses are in GeV, $f_B$ is in $\mathrm{GeV}^2$, and the invariant amplitude is in GeV. The ALP interaction and invariant couplings follow [Alda:2026nrd](../shared/alp-general-chiral-redefinition-invariants.md):

$$
\mathcal L\supset\frac{\alpha_s(\mu)}{4\pi}\frac{a}{f_a}c_{GA}(\mu)G^A_{\mu\nu}\widetilde G^{A\mu\nu},\qquad
c_{GA}=c_G+\operatorname{tr}c_q^A,\qquad
c_q^{AP}=c_q^A-c_q^P.
$$

The form involving invariant couplings follows the axial Ward identity and its anomalous term, as described in the [helicity analysis](pqcd-alp-helicity-counting.md). In particular the quark insertion proportional to $c_q^{AP}$ contains $\{m_q,c_q^{AP}\}/f_a$; the anomalous shift into $c_{GA}$ is an input, not a calculation of the anomaly here. This separation is understood in a consistent field basis and renormalization scheme. The running and mixing of couplings are not calculated below.

The [counting derivation](pqcd-alp-counting-rule-derivation.md) gives the maximum mass power for two three-quark states. The [nucleon distribution-amplitude record](pqcd-nucleon-three-quark-da.md) specifies the three-quark matrix element and normalization, and the [baryon limitations record](pqcd-baryon-limitations.md) describes the input and endpoint limitations. In particular, the two hard-gluon exchanges in the baryon current form factor are a literature input from Lepage:1979za. The application to these ALP operators and the graph counting below are a derivation, not a result quoted from that paper.

**Approximations.** Consider one ALP insertion, three valence quarks in each baryon, connected hard-scattering trees, and generic non-collinear hard kinematics. Each valence line must receive a hard momentum transfer; configurations with a soft spectator or endpoint-dominated terms are not covered. Electromagnetism, higher Fock states and loops beyond the anomaly already absorbed in $c_{GA}$ are excluded from the graph count. The strong-coupling orders established below are the first *allowed graph orders*: spin, color, flavour, graph sums or convolutions can still make a coefficient vanish. In particular no full hard amplitude is calculated here.

# Derivation of the strong-coupling powers

There are three open quark lines joining the two baryon wave functions. Contract each line to a vertex for counting the connected tree. An ALP–quark insertion lies on one of those lines. Connecting three vertices requires two gluon propagators; with quark–gluon vertices at their ends this gives four powers of $g_s$. Graphs involving the ordinary three- or four-gluon vertices have the same total power. The [executable derivation](../../../scripts/derive_alp_pqcd_baryon_coupling_order.py) solves the tree and gluon-leg incidence equations and gives

$$
 g_s^4(\mu)=(4\pi)^2\alpha_s^2(\mu).
$$

For the ALP–gluon insertion, the two-gluon vertex is an additional vertex to be joined to all three quark lines. The four vertices require three gluon propagators at tree level. One explicit topology attaches the two ALP gluons to two quark lines and uses one further hard gluon to join the third line, giving four quark–gluon vertices. The nonlinear terms of the ALP–gluon operator and the ordinary three- and four-gluon vertices carry their corresponding powers of $g_s$; the same incidence equations give $g_s^4$ for the connected tree. Including the explicit coefficient of $G\widetilde G$ in Alda:2026nrd yields

$$
\frac{\alpha_s(\mu)}{4\pi}g_s^4(\mu)=4\pi\alpha_s^3(\mu).
$$

Hence the first candidate hard-scattering amplitude orders are $\alpha_s^2$ for $c_q^{AP}$ and $\alpha_s^3$ for $c_{GA}$. The differing factors of $4\pi$ above are operator and vertex normalization factors; they do not determine a physical ratio of the two amplitudes.

**Color check.** With $T^A$ in the fundamental representation, $\operatorname{tr}(T^AT^B)=\delta^{AB}/2$, and each baryon color wave function normalized as $\epsilon_{ijk}/\sqrt6$, the script contracts one quark-source exchange and one gluon-source topology:

$$
\left\langle\frac{\epsilon}{\sqrt6}\middle|T^A\otimes T^A\otimes1\middle|\frac{\epsilon}{\sqrt6}\right\rangle=-\frac23,\qquad
\left\langle\frac{\epsilon}{\sqrt6}\middle|T^A\otimes T^AT^B\otimes T^B\middle|\frac{\epsilon}{\sqrt6}\right\rangle=\frac49.
$$

Repeated color indices are summed. These are nonzero representative color contractions, not a sum over all diagrams or evidence that the spin-and-flavour-projected amplitude is nonzero. Fermion ordering and the full spin and flavour wave functions remain to be included in an amplitude calculation.

# Amplitude mass and coupling powers

For $N=6$ valence constituents and two final particles, the [dimensional rule](pqcd-alp-counting-rule-derivation.md) supplies the mass power before helicity suppression. Angular momentum and the helicity analysis require equal baryon and antibaryon helicities. Choose the common renormalization and factorization scale $\mu=m_a$ as a hard-scale estimate; actual gluon virtualities depend on the momentum fractions and scale variation is needed. In the approximation that exactly one allowed helicity flip supplies the first nonzero term, the coherent amplitude contains both contributions,

$$
\mathcal M=\mathcal M_{c_{GA}}+\mathcal M_{c_q^{AP}}.
$$

The minimum-suppression estimates of their individual orders are schematically

$$
\mathcal M_{c_{GA}}\sim\alpha_s^3(m_a)\frac{c_{GA}(m_a) f_B^2(m_a)}{f_a m_a^2}\frac{\Lambda_{\rm QCD}}{m_a},\qquad
\mathcal M_{c_q^{AP}}\sim\alpha_s^2(m_a)\frac{f_B^2(m_a)}{f_a m_a^2}\frac{\{m_q(m_a),c_q^{AP}(m_a)\}}{m_a}.
$$

The second expression stands for the appropriate flavour-matrix elements and convolution, not a scalar matrix equality. Here $\Lambda_{\rm QCD}$ denotes the hadronic scale supplying the helicity flip, as in the [helicity analysis](pqcd-alp-helicity-counting.md). For $c_q^{AP}$, the chirality flip is already present in its quark-mass vertex; for $c_{GA}$, it must arise elsewhere. The baryon distributions associated with the two terms can differ; their shapes and normalizations evolve as described in the [nucleon distribution-amplitude record](pqcd-nucleon-three-quark-da.md). The schematic factors do not calculate that evolution or the evolution and mixing of the quark masses and ALP coefficients. The actual coefficient, size of the helicity-violating contribution and relative phase have not been computed.

Because the coupling and mass suppressions differ, these powers do not by themselves say which contribution dominates. Any symmetry or graph-sum zero can introduce further suppression. The common mass power is not a proof that either coefficient is nonzero. Both contributions must be combined coherently; their relative phase and normalization are unknown, so this counting does not yield a decay-width estimate.

# Verification and remaining work

The strong-coupling script performs the incidence-equation calculation using SymPy, constructs normalized SU(3) generators and evaluates the two representative color contractions. The separate [mass-scaling script](../../../scripts/derive_alp_pqcd_baryon_scaling.py) derives the amplitude mass power from dimensional counting and the additional helicity flip. Tests check generator normalization, the contractions, the two topology powers, operator normalization, and the amplitude mass powers:

```sh
.venv/bin/python scripts/derive_alp_pqcd_baryon_coupling_order.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_baryon_coupling_order.py
.venv/bin/python scripts/derive_alp_pqcd_baryon_scaling.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_baryon_scaling.py
```

A complete calculation still needs the gauge-invariant spin and color sums, the relevant baryon distribution amplitudes including the helicity-flip contribution, the flavor projections and a convergent convolution. It is therefore not a normalized prediction or a matching prescription.
