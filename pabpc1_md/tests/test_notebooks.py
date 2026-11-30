import ast
import json
import tempfile
import unittest
import hashlib
import os
import sys
import types
import zipfile
from unittest.mock import patch
from pathlib import Path
from openpyxl import load_workbook
from pabpc1_md.build_notebooks import build_all
from test_manifest import make_workbook, synthetic_pdb


class NotebookTests(unittest.TestCase):
    def test_each_notebook_prompts_again_and_uses_new_selected_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); book=root/'input.xlsx'; archive=root/'input.zip'; make_workbook(book)
            w=load_workbook(book); s=w['Scores']; hashes={}
            with zipfile.ZipFile(archive,'w') as z:
                for row in list(s.values)[1:]:
                    if row[3]=='parent':
                        raw=synthetic_pdb(row[7]); hashes[row[0]]=hashlib.sha256(raw).hexdigest()
                        z.writestr(row[0]+'.pdb',raw)
            for row in range(2,s.max_row+1):s.cell(row,10).value=hashes[s.cell(row,2).value]
            w.save(book)
            upload={book.name:book.read_bytes(),archive.name:archive.read_bytes()}
            build_all(root/'notebooks','a'*40)
            for nb in sorted((root/'notebooks').glob('*.ipynb')):
                with self.subTest(notebook=nb.name):
                    doc=json.loads(nb.read_text())
                    cells=[''.join(c['source']) for c in doc['cells'] if c['cell_type']=='code' and 'files.upload()' in ''.join(c['source'])]
                    self.assertEqual(len(cells),1,'Each notebook must request fresh input')
                    inputs=root/(nb.stem+'_inputs'); inputs.mkdir()
                    (inputs/'utr_only_scores.xlsx').write_bytes(b'old workbook')
                    (inputs/'parent_complexes.zip').write_bytes(b'old zip')
                    replica=root/(nb.stem+'_replica');replica.mkdir()
                    if 'MMGBSA' in nb.name:
                        (replica/'run.json').write_text(json.dumps({'workbook_sha256':hashlib.sha256(upload[book.name]).hexdigest(),'pdb_zip_sha256':hashlib.sha256(upload[archive.name]).hexdigest()}))
                    calls=[]
                    def upload_files():calls.append(True);return upload
                    fake_colab=types.ModuleType('google.colab');fake_colab.files=types.SimpleNamespace(upload=upload_files)
                    fake_google=types.ModuleType('google');fake_google.colab=fake_colab
                    env={**os.environ,'PYTHONPATH':str(Path(__file__).resolve().parents[2])}
                    ctx={'INPUTS':inputs,'REPLICA_ROOT':replica,'worker_env':env,'amber':Path(sys.executable).resolve().parent.parent,'NEED_GPU':'MMGBSA' not in nb.name}
                    with patch.dict(sys.modules,{'google':fake_google,'google.colab':fake_colab}):
                        exec(cells[0],ctx);exec(cells[0],ctx)
                    self.assertEqual(len(calls),2)
                    self.assertEqual(Path(ctx['worker_env']['PABPC1_WORKBOOK']).read_bytes(),upload[book.name])
                    self.assertEqual(Path(ctx['worker_env']['PABPC1_PDBZIP']).read_bytes(),upload[archive.name])
                    self.assertEqual((inputs/'utr_only_scores.xlsx').read_bytes(),b'old workbook')
                    self.assertEqual((inputs/'parent_complexes.zip').read_bytes(),b'old zip')
                    selected=ctx['worker_env']['PABPC1_PDBZIP']
                    (replica/'run.json').write_text(json.dumps({'workbook_sha256':'0'*64,'pdb_zip_sha256':'0'*64}))
                    with patch.dict(sys.modules,{'google':fake_google,'google.colab':fake_colab}):
                        with self.assertRaisesRegex(ValueError,'differ from this existing MD run'):
                            exec(cells[0],ctx)
                    self.assertEqual(ctx['worker_env']['PABPC1_PDBZIP'],selected)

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
                self.assertIn('openmm=8.2.0', code)
                self.assertIn("RUN_NAME = 'muller_softrepair_v2'",code)
                self.assertIn('install_complete_v2',code)
                expected = int(notebook.stem[-1])
                self.assertIn('REPLICA = '+str(expected), code)
                if 'MD_' in notebook.name:
                    self.assertIn('run_batch', code)
                    self.assertIn('PRODUCTION_NS = 100', code)
                else:
                    self.assertIn('analyze_batch', code)
