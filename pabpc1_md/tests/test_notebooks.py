import ast
import json
import tempfile
import unittest
from pathlib import Path
from pabpc1_md.build_notebooks import build_all


class NotebookTests(unittest.TestCase):
    def test_six_valid_notebooks_have_distinct_replicas_and_fixed_code(self):
        with tempfile.TemporaryDirectory() as tmp:
            build_all(Path(tmp), 'a'*40)
            notebooks = sorted(Path(tmp).glob('*.ipynb'))
            self.assertEqual(len(notebooks), 6)
            for notebook in notebooks:
                doc = json.loads(notebook.read_text())
                self.assertEqual(doc['nbformat'], 4)
                code = '\n'.join(''.join(c['source']) for c in doc['cells'] if c['cell_type']=='code')
                ast.parse(code)
                self.assertIn('a'*40, code)
                expected = int(notebook.stem[-1])
                self.assertIn('REPLICA = '+str(expected), code)
                if 'MD_' in notebook.name:
                    self.assertIn('run_batch', code)
                    self.assertIn('PRODUCTION_NS = 100', code)
                else:
                    self.assertIn('analyze_batch', code)
