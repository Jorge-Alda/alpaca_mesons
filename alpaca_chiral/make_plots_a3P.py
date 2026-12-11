import numpy as np
import matplotlib.pyplot as plt
import matplotlib
import pathlib
import sys
from time import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
matplotlib.rc_file(pathlib.Path(__file__).parent / "matplotlibrc")
from matplotlib.ticker import FixedLocator, LogFormatterMathtext
from alpaca_chiral.pseudoscalar_diag import ALPcouplings
from alpaca_chiral.three_pseudoscalar import three_pseudoscalar_width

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
 'KL': r'K_L',
 'KS': r'K_S',
}

pions = ['pi0', 'pi+', 'pi-']
kaons = ['K+', "K-", 'K0', 'K0bar', 'KL', 'KS']
eta = ['eta']
etap = ['eta_prime']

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

mesons = mesons_tex.keys()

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

def make_plot_cG():
    cG = ALPcouplings(cG=1.0, cuA=np.zeros((3,3)), cdA=np.zeros((3,3)), cuV=np.zeros((3,3)), cdV=np.zeros((3,3)))

    fa = 1000/(16*np.pi**2)

    channels = {}

    ma = np.linspace(0.4, 3.0, 100)

    channels_grouped = {k: np.zeros_like(ma) for k in groups.keys()}

    for i, meson1 in enumerate(mesons):
        for j, meson2 in enumerate(mesons):
            for k, meson3 in enumerate(mesons):
                if i <= j <= k:
                    channel = f"{mesons_tex[meson1]} {mesons_tex[meson2]} {mesons_tex[meson3]}"
                    print("Computing channel", channel)
                    t0 = time()
                    dw = [three_pseudoscalar_width(m, fa, cG, meson1, meson2, meson3) for m in ma]
                    tf = time()
                    if any(dw) and np.max(dw) > 1e-12:
                        n_pions = sum(1 for m in [meson1, meson2, meson3] if m in pions)
                        n_kaons = sum(1 for m in [meson1, meson2, meson3] if m in kaons)
                        n_eta = sum(1 for m in [meson1, meson2, meson3] if m == 'eta')
                        n_etap = sum(1 for m in [meson1, meson2, meson3] if m == 'eta_prime')
                        particles = groups_lookup[(n_pions, n_kaons, n_eta, n_etap)]
                        channels_grouped[particles] += np.array(dw)
                        print('\t' , channel, "computed in", round(tf-t0, 2), "seconds")

    colors = plt.cm.jet(np.linspace(0, 1, len(channels_grouped)))

    fig = plt.figure()
    for (channel, color) in zip(channels_grouped.keys(), colors):
        plt.semilogy(ma, channels_grouped[channel], label=f'${channel}$', color=color)
    total = np.sum([c for c in channels_grouped.values()], axis=0)
    plt.semilogy(ma, total, c='k', lw=1.5)
    plt.xlabel(r'$m_a$ [GeV]')
    plt.ylabel(r'$\Gamma(a \to 3\text{mesons})$ [GeV]')
    plt.legend(ncols=3, fontsize=6, borderpad=0.2, labelspacing=0.1, handlelength=1.4)
    plt.ylim(1e-12, 1e-3)
    fig.savefig(pathlib.Path(__file__).parent / 'plots/dw_a3P_cG_nomix.pdf', bbox_inches='tight')

def make_plot_murayamafa():
    with open(pathlib.Path(__file__).parent.parent / 'm_alp_murayama.txt', 'rt') as f:
        kappa_u = []
        m_alp = []
        for l in f.readlines():
            k, m = l.split()
            kappa_u.append(float(k))
            m_alp.append(float(m))
    mu = 2.16e-3
    fa = np.sqrt(2) * mu /np.array(kappa_u)
    couplings = ALPcouplings(cG=-1.0, cuA=np.diag([2.0,0.0,0.0]), cdA=np.zeros((3,3)), cuV=np.zeros((3,3)), cdV=np.zeros((3,3)))

    channels = {}

    channels_grouped = {k: np.zeros_like(fa) for k in groups.keys()}

    for i, meson1 in enumerate(mesons):
        for j, meson2 in enumerate(mesons):
            for k, meson3 in enumerate(mesons):
                if i <= j <= k:
                    channel = f"{mesons_tex[meson1]} {mesons_tex[meson2]} {mesons_tex[meson3]}"
                    print("Computing channel", channel)
                    t0 = time()
                    dw = [three_pseudoscalar_width(m_alp[n], fa[n], couplings, meson1, meson2, meson3) for n in range(len(fa))]
                    tf = time()
                    if any(dw) and np.max(dw) > 1e-12:
                        n_pions = sum(1 for m in [meson1, meson2, meson3] if m in pions)
                        n_kaons = sum(1 for m in [meson1, meson2, meson3] if m in kaons)
                        n_eta = sum(1 for m in [meson1, meson2, meson3] if m == 'eta')
                        n_etap = sum(1 for m in [meson1, meson2, meson3] if m == 'eta_prime')
                        particles = groups_lookup[(n_pions, n_kaons, n_eta, n_etap)]
                        channels_grouped[particles] += np.array(dw)
                        print('\t' , channel, "computed in", round(tf-t0, 2), "seconds")

    colors = plt.cm.jet(np.linspace(0, 1, len(channels_grouped)))

    fig = plt.figure()
    for (channel, color) in zip(channels_grouped.keys(), colors):
        plt.loglog(kappa_u, channels_grouped[channel], label=f'${channel}$', color=color)
    total = np.sum([c for c in channels_grouped.values()], axis=0)
    #plt.semilogy(ma, total, c='k', lw=1.5)
    plt.xlabel(r'$\kappa_u$')
    plt.xlim(np.min(kappa_u), np.max(kappa_u))
    alp_mass_axis(plt.gca(), kappa_u, m_alp)
    plt.ylabel(r'$\Gamma(a \to 3\text{mesons})$ [GeV]')
    plt.title(r'No resummation in $f_a$')
    plt.legend(ncols=3, fontsize=6, borderpad=0.2, labelspacing=0.1, handlelength=1.4)
    #plt.ylim(1e-12, 1e-3)
    fig.savefig(pathlib.Path(__file__).parent / 'plots/dw_murayama_noresummation.pdf', bbox_inches='tight')

if __name__ == '__main__':
    #make_plot_cG()
    make_plot_murayamafa()
