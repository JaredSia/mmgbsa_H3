import unittest
from pabpc1_md.parity import compare_components


class ParityTests(unittest.TestCase):
    def test_energy_components_reject_scaling_mismatch(self):
        amber = {'BOND':10., 'ANGLE':20., 'DIHED':30., 'VDWAALS':-40.,
                 'EEL':-1000., '1-4 VDW':5., '1-4 EEL':50.}
        verify = {k:v*4.184 for k,v in amber.items()}
        compare_components(amber,verify)
        verify['1-4 EEL'] *= 2
        with self.assertRaises(ValueError):
            compare_components(amber,verify)

    def test_missing_energy_component_is_rejected(self):
        with self.assertRaises(ValueError):
            compare_components({'BOND':2},{'BOND':8.368})
