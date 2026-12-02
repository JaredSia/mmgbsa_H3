import ast,json,tempfile,unittest
from pathlib import Path
from pabpc1_gpu_compat_notebooks.build_notebooks import build_all

class NotebookTests(unittest.TestCase):
 def test_six_notebooks_use_isolated_versions_and_fresh_run(self):
  with tempfile.TemporaryDirectory() as d:
   build_all(Path(d),'a'*40);paths=sorted(Path(d).glob('*.ipynb'));self.assertEqual(len(paths),6)
   for p in paths:
    cells=[c for c in json.loads(p.read_text())['cells'] if c['cell_type']=='code'];src=[''.join(c['source']) for c in cells]
    for s in src:compile(s,p.name,'exec')
    joined='\n'.join(src)
    self.assertIn("RUN_NAME = 'muller_gpu2025_v7'",joined)
    self.assertIn('a'*40,joined);self.assertIn('files.upload()',joined)
    self.assertIn('gmx_cuda_2025_4',joined);self.assertIn('gmx_cpu_2025_4',joined)
    self.assertIn('gromacs=2025.4=nompi_cuda_h39c90b0_0',joined)
    self.assertIn('gromacs=2025.4=nompi_h26635d9_100',joined)
    self.assertIn('check_gpu',joined)
    if '_MD_' in p.name:self.assertIn('run_until_pause',joined)
    else:self.assertIn('analyze_batch',joined)
