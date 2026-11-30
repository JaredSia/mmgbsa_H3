import ast,json,tempfile,unittest,os,sys,types
from pathlib import Path
from unittest.mock import patch
from pabpc1_resilient_notebooks.build_notebooks import build_all

class NotebookTests(unittest.TestCase):
 def test_generated_md_notebooks_keep_existing_core_and_automatically_resume(self):
  with tempfile.TemporaryDirectory() as d:
   build_all(Path(d)); paths=sorted(Path(d).glob('*.ipynb'));self.assertEqual(len(paths),3)
   for nb in paths:
    cells=[c for c in json.loads(nb.read_text())['cells'] if c['cell_type']=='code']
    src=[''.join(c['source']) for c in cells]
    for s in src:compile(s,nb.name,'exec')
    joined='\n'.join(src)
    self.assertIn('9a217ccae0b82ec269b00caa9a36472d970262c2',joined)
    self.assertIn("RUN_NAME = 'muller_nptfix_v4'",joined)
    self.assertIn('files.upload()',joined)
    cell=next(s for s in src if 'run_until_pause' in s)
    tree=ast.parse(cell)
    program=next(ast.literal_eval(x.value) for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='program' for t in x.targets))
    calls=[]
    def fake(*args,**kwargs):
     calls.append(1)
     return [{'id':'case','status':'interrupted' if len(calls)==1 else 'complete','detail':'production'}]
    fake_module=types.ModuleType('pabpc1_md.batch');fake_module.run_batch=fake
    env={'PABPC1_ROOT':'/fake','PABPC1_WORKBOOK':'/fake/a.xlsx','PABPC1_PDBZIP':'/fake/b.zip','PABPC1_REPLICA':'1','PABPC1_NS':'100','PABPC1_MAX_HOURS':'3','PABPC1_MAX_BATCH_CALLS':'4'}
    with patch.dict(sys.modules,{'pabpc1_md.batch':fake_module}),patch.dict(os.environ,env):exec(compile(program,nb.name,'exec'),{})
    self.assertEqual(len(calls),2)
