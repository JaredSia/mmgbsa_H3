import unittest
from pabpc1_md.preparation import solvent_counts, verify_charge, verify_stereo


class PreparationTests(unittest.TestCase):
    def test_salt_neutrality_accounts_for_magnesium_acetate(self):
        values = solvent_counts(2000)
        self.assertEqual(values['acetate'], values['potassium'] + 2 * values['magnesium'])
        self.assertEqual(values['sodium'], values['chloride'])
        self.assertEqual(values['magnesium'], 1)
        self.assertGreater(values['glycerol'], 1000)

    def test_charge_check_rejects_non_neutral_solvent(self):
        verify_charge(0.0001)
        with self.assertRaises(ValueError):
            verify_charge(0.1)

    def test_inverted_modified_base_attachment_is_rejected(self):
        parent = {"C1'":(0,0,0), "O4'":(1,0,0), "C2'":(0,1,0),
                  'N1':(0,0,1), "C3'":(0,1,1), "O2'":(1,1,0)}
        same = dict(parent); same['C5'] = same['N1']
        verify_stereo(parent, same, 'Psi')
        same['C5'] = (0,0,-1)
        with self.assertRaises(ValueError):
            verify_stereo(parent, same, 'Psi')
