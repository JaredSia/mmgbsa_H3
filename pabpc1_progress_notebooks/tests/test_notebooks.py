import ast,json,tempfile,unittest,os,sys,types
from pathlib import Path
from unittest.mock import patch
from pabpc1_progress_notebooks.build_notebooks import build_all

class ProgressNotebookTests(unittest.TestCase):
 def test_six_new_notebooks_have_fresh_run_name_matching_core_and_uploads(self):
  with tempfile.TemporaryDirectory() as d:
   build_all(Path(d),'b'*40);paths=sorted(Path(d).glob('*.ipynb'));self.assertEqual(len(paths),6)
   for p in paths:
    cells=[c for c in json.loads(p.read_text())['cells'] if c['cell_type']=='code'];src=[''.join(c['source']) for c in cells]
    for s in src:compile(s,p.name,'exec')
    joined='\n'.join(src)
    self.assertIn("RUN_NAME = 'muller_progress_v6'",joined)
    self.assertIn('b'*40,joined);self.assertIn('files.upload()',joined)
    if '_MD_' in p.name:self.assertIn('run_until_pause',joined)
    else:self.assertIn('analyze_batch',joined)
 def test_generated_worker_resumes_scheduled_pauses(self):
  with tempfile.TemporaryDirectory() as d:
   build_all(Path(d),'b'*40);p=Path(d)/'PABPC1_progress_MD_replica_1.ipynb'
   cells=json.loads(p.read_text())['cells'];src=next(''.join(c['source']) for c in cells if c['cell_type']=='code' and 'run_until_pause' in ''.join(c['source']))
   tree=ast.parse(src);program=next(ast.literal_eval(x.value) for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='program' for t in x.targets))
   calls=[]
   def fake(*a,**kw):calls.append(1);return [{'id':'x','status':'interrupted' if len(calls)==1 else 'complete','detail':'production'}]
   m=types.ModuleType('pabpc1_md.batch');m.run_batch=fake
   env={'PABPC1_ROOT':'/fake','PABPC1_WORKBOOK':'/fake/a.xlsx','PABPC1_PDBZIP':'/fake/b.zip','PABPC1_REPLICA':'1','PABPC1_NS':'100','PABPC1_MAX_HOURS':'3','PABPC1_MAX_BATCH_CALLS':'4'}
   with patch.dict(sys.modules,{'pabpc1_md.batch':m}),patch.dict(os.environ,env):exec(compile(program,p.name,'exec'),{})
   self.assertEqual(len(calls),2)
