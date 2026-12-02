import os,sys,tempfile,unittest
from pathlib import Path
from pabpc1_md import gpu_preflight

class PreflightTests(unittest.TestCase):
 def test_probe_contains_enough_nonbonded_particles_to_exercise_gpu_kernels(self):
  with tempfile.TemporaryDirectory() as tmp:
   gpu_preflight.write_probe_files(tmp)
   self.assertGreaterEqual(int((Path(tmp)/'probe.gro').read_text().splitlines()[1]),64)

 def _fake_gmx(self,root,failed):
  p=Path(root)/'gmx'
  p.write_text('#!'+sys.executable+'\nimport sys\nfrom pathlib import Path\na=sys.argv[1:]\nif a[0]=="grompp":\n Path("probe.tpr").write_text("fake")\n print("prepared")\nelse:\n assert "-nb" in a and a[a.index("-nb")+1]=="gpu"\n assert "-nsteps" in a and a[a.index("-nsteps")+1]=="0"\n '+('print("CUDA error 209");sys.exit(1)' if failed else 'print("1 GPU selected for this run")')+'\n')
  p.chmod(0o755);return p
 def test_gpu_failure_is_reported_before_batch_and_details_preserved(self):
  with tempfile.TemporaryDirectory() as tmp:
   f=self._fake_gmx(tmp,True)
   with self.assertRaisesRegex(RuntimeError,'CUDA error 209'):
    gpu_preflight.check_gpu(str(f),dict(os.environ),scratch_parent=tmp)
   self.assertEqual(sorted(p.name for p in Path(tmp).iterdir()),['gmx'])
 def test_gpu_success_does_not_create_persistent_probe_files(self):
  with tempfile.TemporaryDirectory() as tmp:
   f=self._fake_gmx(tmp,False)
   gpu_preflight.check_gpu(str(f),dict(os.environ),scratch_parent=tmp)
   self.assertEqual(sorted(p.name for p in Path(tmp).iterdir()),['gmx'])
