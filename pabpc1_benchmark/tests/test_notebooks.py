import json, os, sys, tempfile, types, unittest, zipfile, hashlib
from pathlib import Path
from unittest.mock import patch
from openpyxl import Workbook
from pabpc1_md.tests.test_manifest import synthetic_pdb
from pabpc1_benchmark.build_notebooks import build_all

class NotebookTests(unittest.TestCase):
 def test_six_notebooks_ask_for_fresh_inputs_and_match_benchmark_sequences(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);book=root/'panel.xlsx';pdbzip=root/'pdbs.zip';w=Workbook();s=w.active;s.title='Scores';s.append(['id','gene','pas','group','sequence'])
   pairs=[('au','AU','A/AU','U'*14+'G'+'A'*15),('cg','CG','C/G','C'*14+'G'+'A'*15),('all','all','all-A control','A'*30)]
   with zipfile.ZipFile(pdbzip,'w') as z:
    for cid,gene,group,seq in pairs:s.append([cid,gene,None,group,seq]);z.writestr(cid+'.pdb',synthetic_pdb(seq))
   w.save(book);upload={'panel.xlsx':book.read_bytes(),'pdbs.zip':pdbzip.read_bytes()}
   build_all(root/'notebooks','a'*40);notebooks=sorted((root/'notebooks').glob('*.ipynb'));self.assertEqual(len(notebooks),6)
   for nb in notebooks:
    with self.subTest(nb=nb.name):
     doc=json.loads(nb.read_text());codes=[''.join(c['source']) for c in doc['cells'] if c['cell_type']=='code']
     for i,code in enumerate(codes):compile(code,f'{nb.name}:{i}','exec')
     upload_cells=[c for c in codes if 'files.upload()' in c];self.assertEqual(len(upload_cells),1)
     root_inputs=root/(nb.stem+'_inputs');root_inputs.mkdir();replica=root/(nb.stem+'_replica');replica.mkdir()
     if 'MMGBSA' in nb.name:(replica/'run.json').write_text(json.dumps({'workbook_sha256':hashlib.sha256(upload['panel.xlsx']).hexdigest(),'pdb_zip_sha256':hashlib.sha256(upload['pdbs.zip']).hexdigest()}))
     calls=[]
     def get_upload():calls.append(1);return upload
     colab=types.ModuleType('google.colab');colab.files=types.SimpleNamespace(upload=get_upload);google=types.ModuleType('google');google.colab=colab
     env={**os.environ,'PYTHONPATH':str(Path(__file__).resolve().parents[2])};ctx={'INPUTS':root_inputs,'REPLICA_ROOT':replica,'worker_env':env,'amber':Path(sys.executable).resolve().parent.parent,'NEED_GPU':'MMGBSA' not in nb.name}
     with patch.dict(sys.modules,{'google':google,'google.colab':colab}):exec(upload_cells[0],ctx);exec(upload_cells[0],ctx)
     self.assertEqual(len(calls),2);self.assertEqual(Path(env['PABPC1_WORKBOOK']).read_bytes(),book.read_bytes());self.assertEqual(Path(env['PABPC1_PDBZIP']).read_bytes(),pdbzip.read_bytes())
     joined='\n'.join(codes);self.assertIn('pabpc1_benchmark.workflow',joined);self.assertIn('PABPC1_RNA_Benchmark',joined)
     self.assertIn("RUN_NAME = 'benchmark_softrepair_v2'",joined);self.assertIn('openmm=8.2.0',joined);self.assertIn('install_complete_v2',joined)
     if 'MMGBSA' in nb.name:self.assertIn('analyze_benchmark',joined)
     else:self.assertIn('run_benchmark',joined)

if __name__=='__main__':unittest.main()
