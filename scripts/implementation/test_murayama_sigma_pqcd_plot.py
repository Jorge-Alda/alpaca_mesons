"""Tests of the optional pQCD-like line of murayama.sigma_PP (plots/ is not written).

Run: .venv/bin/python -m unittest scripts.implementation.test_murayama_sigma_pqcd_plot
"""
import math
import unittest
from unittest.mock import patch

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from scripts.implementation import murayama
from scripts.implementation.only_up_decays import sigma_two_pseudoscalar_width
from scripts.implementation.sigma_pqcd_scaling import charged_pqcd_asymptotic_width, radial_mass

# Subsample of the module-level kappa_u grid; the last two points have m_sigma >= 2 GeV
# at lambda = 1e-3.
KAPPA_U = np.logspace(-3, 0.4, 9)
QUARTIC_COUPLING = 1e-3


def run_sigma_pp(**keywords):
    masses = np.array([radial_mass(k, QUARTIC_COUPLING) for k in KAPPA_U])
    with patch.object(murayama, 'kappa_u', KAPPA_U), \
         patch.object(plt, 'tight_layout'), patch.object(plt, 'savefig') as savefig:
        curves = murayama.sigma_PP(masses, QUARTIC_COUPLING, **keywords)
    savefig.assert_called_once_with('plots/murayama_sigma2P.pdf', bbox_inches='tight')
    return curves, plt.gcf().axes[0]


class SigmaPqcdPlotTest(unittest.TestCase):
    def tearDown(self):
        plt.close('all')

    def test_default_curves_unchanged(self):
        curves, axis = run_sigma_pp()
        expected = {}
        names = list(murayama.mesons)
        for i, first in enumerate(names):
            for second in names[:i + 1]:
                widths = np.array([sigma_two_pseudoscalar_width(k, QUARTIC_COUPLING, [first, second])
                                   for k in KAPPA_U])
                if any(widths):
                    expected[murayama.mesons_tex[first] + ' ' + murayama.mesons_tex[second]] = widths
        self.assertEqual(list(curves), list(expected))
        for channel, widths in expected.items():
            np.testing.assert_array_equal(curves[channel], widths)
        self.assertEqual(len(axis.get_lines()), len(expected) + 1)  # + unitarity line
        self.assertFalse(any('pQCD' in line.get_label() for line in axis.get_lines()))

    def test_optional_line(self):
        normalization = 16*math.pi
        default_curves, _ = run_sigma_pp()
        plt.close('all')
        curves, axis = run_sigma_pp(pqcd_normalization=normalization)
        line = curves.pop('pqcd_charged')
        self.assertEqual(list(curves), list(default_curves))
        for channel in curves:
            np.testing.assert_array_equal(curves[channel], default_curves[channel])
        masses = np.array([radial_mass(k, QUARTIC_COUPLING) for k in KAPPA_U])
        shown = masses >= 2.
        self.assertEqual(shown.sum(), 2)
        self.assertTrue(np.all(np.isnan(line[~shown])))
        np.testing.assert_allclose(line[shown], [charged_pqcd_asymptotic_width(k, QUARTIC_COUPLING, normalization)
                                                 for k in KAPPA_U[shown]], rtol=1e-14)
        labelled = [drawn for drawn in axis.get_lines() if 'pQCD-like' in drawn.get_label()]
        self.assertEqual(len(labelled), 1)
        self.assertIn('normalization not computed', labelled[0].get_label())
        self.assertIn('C=50.3', labelled[0].get_label())
        self.assertEqual(labelled[0].get_linestyle(), '--')
        legend_texts = [text.get_text() for text in axis.get_legend().get_texts()]
        self.assertIn(labelled[0].get_label(), legend_texts)


if __name__ == '__main__':
    unittest.main()
