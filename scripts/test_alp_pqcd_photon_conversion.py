import unittest
import sympy as sp
from derive_alp_pqcd_photon_conversion import derive


class PhotonConversionTests(unittest.TestCase):
    def test_ward_identity(self):
        self.assertEqual(derive()['gauge_test'], 0)

    def test_hard_scaling(self):
        r = derive()
        self.assertEqual(sp.simplify(r['scaled'] / r['amplitude']), 1/r['scale'])

    def test_photon_invariant(self):
        self.assertEqual(derive()['redefinition_test'], 0)

    def test_charged_pion_exchange(self):
        r = derive()
        swapped = r['amplitude'].subs({v: -v for v in r['difference']}, simultaneous=True)
        self.assertEqual(sp.simplify(swapped + r['amplitude']), 0)


if __name__ == '__main__':
    unittest.main()
