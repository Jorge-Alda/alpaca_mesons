import matplotlib
from pathlib import Path
import sys

# Direct execution puts only this script's directory on the import path.
# The width calculators also use the package at the repository root.
if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

matplotlib.rc_file(Path(__file__).parent / "matplotlibrc")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, LogFormatterMathtext
import numpy as np
if __package__:
    from .only_up_decays import spectrum, two_photon_width, three_pseudoscalar_width, photon_two_pseudoscalar_width, sigma_two_pseudoscalar_width, baryon_pair_width, unitarity_bounds

    from .only_up_inputs import only_up_inputs
    from .sigma_pqcd_scaling import charged_pqcd_asymptotic_width, radial_mass, STRONG_COUPLING_AT_Z_MASS
else:
    from only_up_decays import spectrum, two_photon_width, three_pseudoscalar_width, photon_two_pseudoscalar_width, sigma_two_pseudoscalar_width, baryon_pair_width, unitarity_bounds
    from only_up_inputs import only_up_inputs
    from sigma_pqcd_scaling import charged_pqcd_asymptotic_width, radial_mass, STRONG_COUPLING_AT_Z_MASS


mesons_tex = {
 'pi0': r'\pi^0',
 'pi+': r'\pi^+',
 'pi-': r'\pi^-',
 'eta': r'\eta',
 'eta_prime': r'\eta^\prime',
 'K+': r'K^+',
 'K-': r'K^-',
 #'K0': r'K^0',
 #'K0bar': r'\bar{K}^0'
 'K_L': r'K_L',
 'K_S': r'K_S',
}

pions = ['pi0', 'pi+', 'pi-']
kaons = ['K+', "K-", 'K0', 'K0bar', 'K_L', 'K_S']
eta = ['eta']
etap = ['eta_prime']

mesons = mesons_tex.keys()
kappa_u = np.logspace(-3, 0.4, 500)

def masses(quartic_coupling=1e-3):
    m_pi0 = []
    m_eta = []
    m_etap = []
    m_alp = []
    m_sigma = []
    for k in kappa_u:
        inputs = only_up_inputs(k)
        masses = spectrum(inputs)
        m_pi0.append(masses['pi0'])
        m_eta.append(masses['eta'])
        m_etap.append(masses['eta_prime'])
        m_alp.append(masses['a'])
        f_a, B_0, f_pi = inputs['f_a'], inputs['B_0'], inputs['f_pi']
        up_mass = inputs['hat_S'][0][0, 0]
        sigma_squared = B_0*up_mass*f_pi**2/f_a**2 + 2*quartic_coupling*f_a**2
        m_sigma.append(np.sqrt(sigma_squared))
    plt.figure()
    plt.loglog(kappa_u, m_alp, label='$a$')
    plt.loglog(kappa_u, m_pi0, label=r'$\pi^0$')
    plt.loglog(kappa_u, m_eta, label=r'$\eta$')
    plt.loglog(kappa_u, m_etap, label=r'$\eta^\prime$')
    plt.loglog(kappa_u, m_sigma, label=fr'$\sigma, \lambda = {quartic_coupling:.2e}$')
    plt.legend()
    uni_bound = unitarity_bounds()
    plt.axvline(uni_bound, color='k', lw=0.8)
    plt.axvspan(uni_bound, np.max(kappa_u), color='none', hatch=r'///', edgecolor='k', linewidth=0.0)
    print(f'Unitarity bound: {uni_bound}')
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    plt.ylim(1e-3, 10)
    plt.xlabel(r'$\kappa_u$')
    plt.ylabel(r'$m$ [GeV]')
    plt.tight_layout(pad=0.5)
    plt.savefig('plots/murayama_spectrum.pdf')
    return m_alp, m_sigma

def alp_mass_axis(axis, kappa_u, alp_masses):
    """Add an ALP mass axis, restricting tick locations to the sampled range (GeV)."""
    alp_masses = np.asarray(alp_masses)
    def forward(values):
        return np.interp(values, kappa_u, alp_masses)
    def inverse(values):
        return np.interp(values, alp_masses, kappa_u)
    mass_axis = axis.secondary_xaxis('top', functions=(forward, inverse))
    minimum_mass, maximum_mass = alp_masses[0], alp_masses[-1]
    decades = np.arange(np.floor(np.log10(minimum_mass)), np.ceil(np.log10(maximum_mass)) + 1)
    major_ticks = np.array([10.**power for power in decades if minimum_mass <= 10.**power <= maximum_mass])
    minor_ticks = np.array([multiplier * 10.**power for power in decades for multiplier in range(2, 10)
                            if minimum_mass <= multiplier * 10.**power <= maximum_mass])
    mass_axis.xaxis.set_major_locator(FixedLocator(major_ticks))
    mass_axis.xaxis.set_minor_locator(FixedLocator(minor_ticks))
    mass_axis.xaxis.set_major_formatter(LogFormatterMathtext())
    mass_axis.set_xlabel(r'$m_a$ [GeV]')
    return mass_axis

def gammagamma(m_alp):
    Gamma = []
    for k in kappa_u:
        inputs = only_up_inputs(k)
        fa = inputs['f_a']
        G = two_photon_width(inputs)
        Gamma.append(G)
    plt.figure()
    plt.loglog(kappa_u, Gamma, label=r'$a\to \gamma \gamma$ [WZW only]')
    plt.xlabel(r'$\kappa_u$')
    plt.ylabel(r'$\Gamma$ [GeV]')
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    alp_mass_axis(plt.gca(), kappa_u, m_alp)
    uni_bound = unitarity_bounds()
    plt.axvline(uni_bound, color='k', lw=0.8)
    plt.axvspan(uni_bound, np.max(kappa_u), color='none', hatch=r'///', edgecolor='k', linewidth=0.0)
    plt.legend()
    plt.tight_layout(pad=0.1)
    plt.savefig('plots/murayama_photons.pdf', bbox_inches='tight')

def three_mesons(m_alp, quartic_coupling=1e-3):

    groups = {
        r'3\pi': (3, 0, 0, 0),
        r'\eta \pi \pi': (2, 0, 1, 0),
        r'\eta^\prime \pi \pi': (2, 0, 0, 1),
        r'\eta \eta \pi': (1, 0, 2, 0),
        r'\eta \eta^\prime \pi': (1, 0, 1, 1),
        r'\eta^\prime \eta^\prime \pi': (1, 0, 0, 2),
        r'3\eta': (0, 0, 3, 0),
        r'\eta \eta \eta^\prime': (0, 0, 2, 1),
        r'\eta \eta^\prime \eta^\prime': (0, 0, 1, 2),
        r'3\eta^\prime': (0, 0, 0, 3),
        r'K K \pi': (1, 2, 0, 0),
        r'K K \eta': (0, 2, 1, 0),
        r'K K \eta^\prime': (0, 2, 0, 1)
    }

    groups_lookup = {v: k for k, v in groups.items()}

    channels_grouped = {k: np.zeros_like(kappa_u) for k in groups.keys()}

    for i, meson1 in enumerate(mesons):
        for j, meson2 in enumerate(mesons):
            for k, meson3 in enumerate(mesons):
                if i <= j <= k:
                    channel = f"{mesons_tex[meson1]} {mesons_tex[meson2]} {mesons_tex[meson3]}"
                    print("Computing channel", channel)

                    dw = []
                    for k in kappa_u:
                        inputs = only_up_inputs(k)
                        fa = inputs['f_a']
                        f_a, B_0, f_pi = inputs['f_a'], inputs['B_0'], inputs['f_pi']
                        up_mass = inputs['hat_S'][0][0, 0]
                        sigma_squared = B_0*up_mass*f_pi**2/f_a**2 + 2*quartic_coupling*f_a**2
                        #dw.append(three_pseudoscalar_width(inputs, [meson1, meson2, meson3], sigma_squared) )
                        dw.append(three_pseudoscalar_width(inputs, [meson1, meson2, meson3], None) )
                    if any(dw) and np.max(dw) > 1e-12:
                        n_pions = sum(1 for m in [meson1, meson2, meson3] if m in pions)
                        n_kaons = sum(1 for m in [meson1, meson2, meson3] if m in kaons)
                        n_eta = sum(1 for m in [meson1, meson2, meson3] if m == 'eta')
                        n_etap = sum(1 for m in [meson1, meson2, meson3] if m == 'eta_prime')
                        particles = groups_lookup[(n_pions, n_kaons, n_eta, n_etap)]
                        channels_grouped[particles] += np.array(dw)

    colors = plt.cm.jet(np.linspace(0, 1, len(channels_grouped)))

    plt.figure()
    for (channel, color) in zip(channels_grouped.keys(), colors):
        plt.loglog(kappa_u, channels_grouped[channel], label=f'${channel}$', color=color)
    plt.title(rf'LO-$\chi$PT only, $\lambda={quartic_coupling:.2e}$')

    plt.xlabel(r'$\kappa_u$')
    plt.ylabel(r'$\Gamma(a\to 3P)$ [GeV]')
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    uni_bound = unitarity_bounds()
    plt.axvline(uni_bound, color='k', lw=0.8)
    plt.axvspan(uni_bound, np.max(kappa_u), color='none', hatch=r'///', edgecolor='k', linewidth=0.0)
    plt.legend(ncols=3, fontsize=6, borderpad=0.2, labelspacing=0.1, handlelength=1.4)
    alp_mass_axis(plt.gca(), kappa_u, m_alp)
    plt.tight_layout(pad=0.1)
    plt.savefig('plots/murayama_3P_no_sigma.pdf', bbox_inches='tight')

def gammaPP(m_alp):
    Gammagammapipi = []
    GammagammaKK = []
    for k in kappa_u:
        inputs = only_up_inputs(k)
        fa = inputs['f_a']
        Gammagammapipi.append(photon_two_pseudoscalar_width(inputs, ['pi+', 'pi-']))
        GammagammaKK.append(photon_two_pseudoscalar_width(inputs, ['K+', 'K-']))

    plt.figure()
    plt.loglog(kappa_u, Gammagammapipi, label=r'$\gamma\pi^+\pi^-$')
    plt.loglog(kappa_u, GammagammaKK, label=r'$\gamma K^+ K^-$')
    uni_bound = unitarity_bounds()
    plt.axvline(uni_bound, color='k', lw=0.8)
    plt.axvspan(uni_bound, np.max(kappa_u), color='none', hatch=r'///', edgecolor='k', linewidth=0.0)
    plt.title(r'WZW only')
    plt.xlabel(r'$\kappa_u$')
    plt.ylabel(r'$\Gamma(a\to\gamma PP)$ [GeV]')
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    plt.legend(fontsize=8)
    alp_mass_axis(plt.gca(), kappa_u, m_alp)
    plt.tight_layout(pad=0.1)
    plt.savefig('plots/murayama_gammaPP.pdf', bbox_inches='tight')

def sigma_PP(m_sigma, quartic_coupling=1e-3, pqcd_normalization=None,
             pqcd_strong_coupling=STRONG_COUPLING_AT_Z_MASS):
    """Plot Gamma(sigma -> 2P) at LO chiral order and return the curves {channel: widths}.

    With pqcd_normalization = C (dimensionless), also draw the pQCD-like
    power law C^2 alpha_s^2 B_0^2 m_u^2 f_pi^4/(16 pi f_a^2 m_sigma^5) of
    pi+ pi- and K+ K- (same f_pi for both; scaling estimate, normalization not
    computed), only where m_sigma >= 2 GeV (display choice), as a separate
    dashed line returned under the key 'pqcd_charged' (NaN below 2 GeV).
    """
    dw_channels = {}
    for i, meson1 in enumerate(mesons):
        for j, meson2 in enumerate(mesons):
            if j > i:
                continue
            dw = np.array([sigma_two_pseudoscalar_width(k, quartic_coupling, [meson1, meson2]) for k in kappa_u])
            if any(dw): #and np.max(dw) > 1e-12:
                dw_channels[mesons_tex[meson1] + ' ' + mesons_tex[meson2]] = dw

    colors = plt.cm.jet(np.linspace(0, 1, len(dw_channels)))
    plt.figure()
    for (channel, color) in zip(dw_channels.keys(), colors):
        plt.loglog(kappa_u, dw_channels[channel], label=f'${channel}$', color=color)
    curves = dict(dw_channels)
    if pqcd_normalization is not None:
        pqcd_width = np.array([charged_pqcd_asymptotic_width(k, quartic_coupling, pqcd_normalization, pqcd_strong_coupling)
                               if radial_mass(k, quartic_coupling) >= 2. else np.nan for k in kappa_u])
        plt.loglog(kappa_u, pqcd_width, ls='--', color='k',
                   label=rf'$\pi^+\pi^-, K^+K^-$: pQCD-like scaling, normalization not computed ($C={pqcd_normalization:.3g}$, $\alpha_s={pqcd_strong_coupling:.3g}$)')
        curves['pqcd_charged'] = pqcd_width
    plt.title(rf'LO-$\chi$PT only, $\lambda={quartic_coupling:.2e}$')
    plt.xlabel(r'$\kappa_u$')
    plt.ylabel(r'$\Gamma(\sigma\to 2P)$ [GeV]')
    uni_bound = unitarity_bounds()
    plt.axvline(uni_bound, color='k', lw=0.8)
    plt.axvspan(uni_bound, np.max(kappa_u), color='none', hatch=r'///', edgecolor='k', linewidth=0.0)
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    plt.legend(ncols=3, fontsize=6, borderpad=0.2, labelspacing=0.1, handlelength=1.4)
    # Find each crossing of round mass values without inverting the full curve.
    mass_axis = plt.gca().twiny()
    mass_axis.set_xscale('log')
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    masses = np.asarray(m_sigma)
    exponents = range(int(np.floor(np.log10(np.min(masses)))),
                      int(np.ceil(np.log10(np.max(masses)))) + 1)
    round_masses = [coefficient * 10.**exponent for exponent in exponents
                    for coefficient in (1, 2, 5)]
    crossings = []
    for mass in round_masses:
        for index in range(len(masses) - 1):
            if (masses[index] - mass) * (masses[index + 1] - mass) <= 0 and masses[index] != masses[index + 1]:
                fraction = (mass - masses[index]) / (masses[index + 1] - masses[index])
                log_position = np.log10(kappa_u[index]) + fraction * (np.log10(kappa_u[index + 1]) - np.log10(kappa_u[index]))
                crossings.append((log_position, mass))
    crossings.sort()
    selected = []
    for position, mass in crossings:
        if not selected or position - selected[-1][0] >= 0.16:
            selected.append((position, mass))
    mass_axis.set_xticks([10.**position for position, mass in selected])
    mass_axis.set_xticklabels([f'{mass:g}' for position, mass in selected])
    mass_axis.set_xlabel(r'$m_\sigma$ [GeV]')
    plt.tight_layout(pad=0.1)
    plt.savefig('plots/murayama_sigma2P.pdf', bbox_inches='tight')
    return curves

def baryons(m_alp):
    baryons_latex = {
        'p': 'p', 'n': 'n', 'Lambda': r'\Lambda',
        'Sigma+': r'\Sigma^+', 'Sigma0': r'\Sigma^0', 'Sigma-': r'\Sigma^-',
        'Xi0': r'\Xi^0', 'Xi-': r'\Xi^-',
    }
    channels = {'p': r'N \overline N', 'n': r'N \overline N', 'Lambda': r'\Lambda \overline \Lambda', 'Sigma+': r'\Sigma \overline\Sigma', 'Sigma-': r'\Sigma \overline\Sigma',  'Sigma0': r'\Sigma \overline\Sigma', 'Xi-': r'\Xi\overline\Xi', 'Xi0': r'\Xi\overline\Xi'}
    channels_dws = {c: np.zeros_like(kappa_u) for c in set(channels.values())}
    for b in baryons_latex.keys():
        dw = []
        for k in kappa_u:
            inputs = only_up_inputs(k)
            dw.append(baryon_pair_width(inputs, [b, b]))
        channels_dws[channels[b]] += np.array(dw)
    plt.figure()
    for channel_tex, channel_dw in channels_dws.items():
        plt.loglog(kappa_u, channel_dw, label='$'+channel_tex+'$')
    plt.legend()
    plt.title(r'LO-B$\chi$PT only')
    uni_bound = unitarity_bounds()
    plt.axvline(uni_bound, color='k', lw=0.8)
    plt.axvspan(uni_bound, np.max(kappa_u), color='none', hatch=r'///', edgecolor='k', linewidth=0.0)
    plt.xlabel(r'$\kappa_u$')
    plt.ylabel(r'$\Gamma(a\to B\overline{B}$ [GeV]')
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    alp_mass_axis(plt.gca(), kappa_u, m_alp)
    plt.tight_layout(pad=0.15)
    plt.savefig('plots/murayama_2B.pdf', bbox_inches='tight')


if __name__ == '__main__':
    m_alp, m_sigma = masses()
    with open('m_alp_murayama.txt', 'wt') as f:
        for k, m in zip(kappa_u,m_alp):
            f.write(f'{k}\t{m}\n')
    #gammagamma(m_alp)
    #three_mesons(m_alp)
    #gammaPP(m_alp)
    #sigma_PP(m_sigma)
    #baryons(m_alp)
