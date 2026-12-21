---
title: Astrophysical scoping of magnetized a -> e+e- in supernovae and GRB engines
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [GomezDumm:2026rkn, GomezDumm:2026jwe, Alda:2026nrd, Bauer:2020jbp, Messerli:2025rnv, Caputo:2022mah, Fiorillo:2021gsw, Ghosh:2025brn, Dev:2023hax, Reynoso:2017mal]
provenance: numerical-computation
---

# Scope and evidence status

The [magnetic-field calculation](alp-magnetic-field-lepton-decay.md) gives a vacuum rate. For a moving ALP in a locally homogeneous field the following expression illustrates the dependence on the photon propagator. It assumes a single photon mode and represents the plasma contribution by a scalar mass. The polarization in the denominator excludes that mass contribution to avoid double counting.
$$
\Gamma_{\mathrm{lab}}(a(p) \to e^+e^-; B)
= \frac{1}{E_a}\,
\frac{\left|e^2 B\, F_{a\gamma^*\gamma}(m_a^2, 0)\right|^2 (m_a^2 + p_\perp^2)}
     {\left|m_a^2 - \omega_p^2(r) - \Pi_{\gamma_2\gamma_2}(p; B)\right|^2}
\left(-\operatorname{Im}\Pi_{\gamma_2\gamma_2}^{(e)}(p; B)\right),
$$
where $e^2 F_{a\gamma\gamma}(0,0) = g_{a\gamma\gamma} = \frac{\alpha_{\mathrm{em}}}{\pi f_a}\widehat c_\gamma$ in `Bauer:2020jbp`/`Alda:2026nrd` conventions.

# Kinematics and medium effects

The transverse momentum satisfies $p_\perp\leq\sqrt{E_a^2-m_a^2}$. An ALP with $E_a=m_a=100\,\mathrm{MeV}$ is at rest. It cannot traverse a field region with $p_\perp=70\,\mathrm{MeV}$. A decay length requires the actual boost $\beta\gamma=|\vec p|/m_a$.

The prospective pair threshold depends on $p_\parallel^2=m_a^2+p_\perp^2$. The rest-frame polarization in `GomezDumm:2026rkn` does not give a conversion probability at finite $p_\perp$. When $p_\parallel^2\gg8|eB|$, many Landau levels are accessible. The lowest-level Schwinger mass cannot set the screening scale in that regime.

# Transport assumptions

For illustration, a degenerate core with $\mu_e\sim100$–$200\,\mathrm{MeV}$ and $\omega_p\sim6$–$11\,\mathrm{MeV}$ would require electron Pauli blocking and plasma dispersion. Outside the core, a dipolar field falls as $r^{-3}$. A uniform field over the inner $10\,\mathrm{km}$ with negligible screening cannot represent both regions. Conversion there does not determine the energy deposited at a shock at $20$–$100\,\mathrm{km}$.

For the [gluophilic benchmark](alp-tff-li-2026xhe-comparison.md) at small $m_a$, $\widehat c_\gamma\simeq-1.858\,c_G$. Varying $g_{a\gamma\gamma}$ therefore also varies the strength of hadronic production and absorption. An escaping luminosity or a bound requires a calculation of the optical depth for the same couplings.

# A dilute exterior with a dipole field

Consider ALPs **already at** $r_0=30\,\mathrm{km}$ travelling radially across a transverse field $B(r)=B(r_0)(r_0/r)^3$. This is an assumed geometry, for example along an equatorial ray of an ideal dipole. In the local rest frame of the medium take $E_a=100\,\mathrm{MeV}$, $p_\perp=|\vec p|=\sqrt{E_a^2-m_a^2}$ and constant energy. Assume negligible blocking, plasma screening and reabsorption outside $r_0$, and set $|F(m_a^2,0)/F(0,0)|=1$. The [script](../../../scripts/estimate_alp_probe_scales.py) uses $\hbar c=1.973269804\times10^{-16}\,\mathrm{GeV\,m}$ and $|eB|=m_e^2 B/(4.414\times10^{13}\,\mathrm G)$.

1. Approximate the absorptive polarization by its vacuum continuum value for $m_a\gg2m_e$. In the [moving-frame rate](alp-magnetic-field-lepton-decay.md) the transverse ray has $m_a^2+p_\perp^2=E_a^2$. The ratio of the magnetic pair rate to the diphoton rate in this frame is then approximately
   $$
   \frac{\Gamma_{\rm lab}(a\to e^+e^-;B)}{\Gamma_{\rm lab}(a\to\gamma\gamma)}
   \simeq \frac{16}{3}\left(\frac{|eB| E_a}{m_a^3}\right)^2 .
   $$
   At $10^{15}\,\mathrm G$, $(E_a^2-4m_e^2)/(8|eB|)\simeq211$ indicates ample phase space for excited Landau levels. This alone does not establish that the vacuum polarization is accurate at finite $p_\perp$.

2. Use the actual boost to obtain $\ell_{\gamma\gamma}=(|\vec p|/m_a)\hbar c\,64\pi/(|g_{a\gamma\gamma}|^2m_a^3)$. Divide the local rate ratio by $\ell_{\gamma\gamma}$ to obtain the probability per unit path for a surviving ALP. SymPy integrates the radial dependence,
   $$
   \int_{r_0}^{R}dr\,\left(\frac{r_0}{r}\right)^6
   =\frac{r_0}{5}\left[1-\left(\frac{r_0}{R}\right)^5\right].
   $$
   The effective path in the field at $r_0$ is only $6\,\mathrm{km}$ and $99.76\%$ of the integrated $B^2$ lies inside $100\,\mathrm{km}$.

3. The script integrates the magnetic probability per unit path times the survival probability from $r_0$ to $r$. The exponent is minus the accumulated magnetic optical depth minus $(r-r_0)/\ell_{\gamma\gamma}$. These two channels alone give the following conditional probabilities at $|g_{a\gamma\gamma}|=10^{-7}\,\mathrm{GeV}^{-1}$.

| $m_a$ [MeV] | $\ell_{\gamma\gamma}$ [km] | Local magnetic to diphoton ratio at $10^{15}\,\mathrm G$ | Pair probability at $B(r_0)=10^{14}\,\mathrm G$ | Pair probability at $B(r_0)=10^{15}\,\mathrm G$ |
|---:|---:|---:|---:|---:|
| 10 | $3.95\times10^4$ | 1.87 | $2.84\times10^{-6}$ | $2.84\times10^{-4}$ |
| 20 | $2.43\times10^3$ | 0.0292 | $7.18\times10^{-7}$ | $7.18\times10^{-5}$ |

Even when the magnetic rate initially exceeds the diphoton rate, most ALPs cross the high-field region before decaying. In the optically thin limit the magnetic probability scales as $B(r_0)^2 |g_{a\gamma\gamma}|^2$. At $10^{-9}\,\mathrm{GeV}^{-1}$ and $10^{15}\,\mathrm G$ the two probabilities fall to $2.84\times10^{-8}$ and $7.20\times10^{-9}$. Extrapolating these estimates through a plasma resonance or below the pair threshold would require the finite-momentum polarization tensor.

Run `.venv/bin/python scripts/estimate_alp_probe_scales.py` and repeat with `--test` for the integrated field, probability and scaling checks.

# Which observable depends on the environment?

- **Core-collapse supernovae.** In an optically thick envelope, pairs can initiate electromagnetic cascades and transfer energy to stellar material. For a scale comparison, normalize the incident energy in $10\,\mathrm{MeV}$ ALPs of energy $100\,\mathrm{MeV}$ at $30\,\mathrm{km}$ to $10^{51}\,\mathrm{erg}$. With the transverse $10^{15}\,\mathrm G$ example and $|g_{a\gamma\gamma}|=10^{-7}\,\mathrm{GeV}^{-1}$, corresponding to $f_a/|c_G|\simeq43\,\mathrm{TeV}$ at small mass, multiplying this energy by the survival-weighted probability gives $2.84\times10^{47}\,\mathrm{erg}$ in magnetic pairs. Even complete stopping would deposit only $0.28\%$ of the $10^{50}\,\mathrm{erg}$ scale used in `Caputo:2022mah`. This is a normalization per incident energy. Neither the energy reaching that radius nor the fraction of it carried on transverse rays has been predicted. The [calorimetric argument](../../extracts/Caputo:2022mah/low-energy-supernova-calorimetry.md) of `Caputo:2022mah` for radiative decays motivates comparing deposited energy with the explosion energy. Here the relevant input is the ALP energy that reaches each shell, weighted by the local pair probability and the fraction stopped there. Counting all conversions near the star as heating behind a shock would ignore the shock position and the subsequent transport.
- **Proto-magnetars.** A decaying magnetic field concentrates pair injection close to the star. As the wind clears, the fraction of that energy escaping as radiation can change even at fixed ALP production. The relative timing of a high-energy transient and the cooling signal would probe this evolution. Screening, field orientation and the wind opacity are separate inputs.
- **Collapsars.** The [GRB accretion-disk calculation](../../extracts/Reynoso:2017mal/heavy-alps-in-grb-accretion-disks.md) in `Reynoso:2017mal` relates ALP production and trapping to the radius at which decays can power a fireball. For the magnetic process, compare a dense accretion flow with a polar funnel. In the former, thermalized pairs can return energy to the flow. Along the latter, pair injection could affect the optical depth of a relativistic outflow. A field aligned with the ray suppresses the transverse enhancement. Computing the fraction returned by magnetic pair production requires the field and the ALP spectrum in the local fluid frame.
- **Binary neutron-star mergers.** A neutron-star remnant can sustain hot matter and a magnetized outflow before collapse. The lifetime of the remnant limits the source duration. The viewing direction sets how much ejecta a ray crosses. Deposited energy could be reprocessed in the ejecta, while a more transparent polar path could allow an electromagnetic counterpart timed relative to the gravitational-wave signal. For [GW170817](../../extracts/Dev:2023hax/gw170817-mev-alp-scope.md), `Dev:2023hax` studies Primakoff production and photon coalescence followed by decay to two photons. Magnetic pair production would compete with these decays for ALPs reaching the exterior. A gluophilic source also requires the hadronic emissivity and absorption, so the photon-coupling bound cannot be transferred directly. The local pair process differs from [conversion in intervening magnetic fields](../../extracts/Fiorillo:2021gsw/bns-production-and-conversion-scope.md) in `Fiorillo:2021gsw`. The [short-burst fireball study](../../extracts/Ghosh:2025brn/short-grb-fireball-scope.md) in `Ghosh:2025brn` considers ALP production and trapping in a photon-lepton outflow. Energy returned to this outflow depends on how far the ALPs travel before converting.

# Inputs for a quantitative study

1. Full magnetized QED polarization $\Pi_{\gamma_2\gamma_2}(p; B)$ (both real and imaginary parts) at finite $p_\perp \neq 0$, rather than the rest-frame $p_\perp = 0$ formula of `GomezDumm:2026rkn` Eq. (A.17);
2. Radial proto-magnetar / CCSN / BNS-remnant profiles $B(r)$, $\omega_p(r)$, and $T(r)$, including coherent and resonant ($\omega_p(r) = m_a$) conversion outside the neutrinosphere;
3. Hadronic ALP production spectra from $NN \to NNa$ and $\pi N \to N a$ in our `Alda:2026nrd` convention;
4. Synchrotron cascade / shock-deposition transport to compare calorimetric and $\mathrm{keV}\text{--}\mathrm{MeV}$ observables directly against existing SN and GRB datasets.
