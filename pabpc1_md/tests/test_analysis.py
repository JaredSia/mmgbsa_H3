import tempfile
import unittest
from pathlib import Path
from pabpc1_md.analysis import parse_delta_frames, gb_input, combine_replicas


class AnalysisTests(unittest.TestCase):
    def test_explicit_requested_gb_parameters(self):
        text = gb_input()
        for item in ('igb=7', 'PBRadii=1', 'intdiel=2.0', 'saltcon=0.09', 'surften=0.0072'):
            self.assertIn(item, text)

    def test_read_only_delta_total_from_frame_csv(self):
        csv = ('GENERALIZED BORN:\nComplex Energy Terms\nFrame #,TOTAL\n1,100\n\n'
               'Delta Energy Terms\nFrame #,EEL,TOTAL\n1,5,-3\n2,3,-5\n\n')
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'frames.csv'; p.write_text(csv)
            self.assertEqual(parse_delta_frames(p), [-3.0, -5.0])
            p.write_text(csv.replace('2,3,-5', '2,3,nan'))
            with self.assertRaises(ValueError):
                parse_delta_frames(p)

    def test_combine_replicas_uses_replicate_differences(self):
        rows = [
            [{'id':'x','parent_id':'p','kind':'Psi','status':'scored','parent_difference_kcal_mol':'-2'}],
            [{'id':'x','parent_id':'p','kind':'Psi','status':'scored','parent_difference_kcal_mol':'-4'}],
            [{'id':'x','parent_id':'p','kind':'Psi','status':'failed','parent_difference_kcal_mol':''}],
        ]
        result = combine_replicas(rows)[0]
        self.assertEqual(result['n_replicates'], 2)
        self.assertEqual(result['mean_difference_kcal_mol'], -3)
        self.assertAlmostEqual(result['sd_difference_kcal_mol'], 2**.5)
