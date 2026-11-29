import csv
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from pabpc1_md.batch import analyze_batch, aggregate_replicas


class BatchTests(unittest.TestCase):
    def test_failed_quality_control_case_is_not_scored(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = {'id':'case1','parent_id':'case1','kind':'unmodified','gene':'test'}
            (root/'run.json').write_text(json.dumps({'cases':[case],'code_sha256':'abc','production_ns':1}))
            (root/'run_status.json').write_text(json.dumps([{'id':'case1','status':'failed'}]))
            with patch('pabpc1_md.batch._code_sha',return_value='abc'), \
                 patch('pabpc1_md.batch._versions',return_value={'gmx':'test'}), \
                 patch('pabpc1_md.batch.subprocess.run',return_value=SimpleNamespace(stdout='test version')), \
                 patch('builtins.print'), \
                 patch('pabpc1_md.batch.analyze_case') as score:
                results = analyze_batch(root)
            self.assertEqual(results[0]['status'],'failed')
            score.assert_not_called()

    def test_replicas_with_different_scoring_protocols_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for i in (1,2):
                p = root/f'replica_{i}'; p.mkdir()
                metadata={'replica':i, 'production_ns':100, 'workbook_sha256':'a', 'pdb_zip_sha256':'b',
                          'code_sha256':'c','software_versions':{'gmx':'x'},'gpu_required':True}
                (p/'run.json').write_text(json.dumps(metadata))
                (p/'mmpbsa_protocol.json').write_text(json.dumps({'startframe':i}))
                (p/'mmpbsa_summary.csv').write_text('id,parent_id,kind,status,parent_difference_kcal_mol\n')
            with self.assertRaisesRegex(ValueError,'MM/GBSA frame settings'):
                aggregate_replicas(root)
