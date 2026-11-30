import unittest,os,sys,tempfile
from pathlib import Path
from pabpc1_md import parity
from pabpc1_md.parity import compare_components,_run


class ParityTests(unittest.TestCase):
    def test_energy_rerun_uses_one_rank_and_one_thread_on_cpu(self):
        with tempfile.TemporaryDirectory() as tmp:
            exe=Path(tmp)/'fake_gmx'
            exe.write_text('#!'+sys.executable+'\n'
                'import os,sys\n'
                'a=sys.argv[1:]\n'
                'def option(x): return a[a.index(x)+1] if x in a else None\n'
                'assert a[0]=="mdrun"\n'
                'assert option("-ntmpi")=="1", "GROMACS requires an explicit rank count on GPU hosts"\n'
                'assert option("-ntomp")=="1"\n'
                'assert option("-nb")=="cpu"\n'
                'assert os.environ["OMP_NUM_THREADS"]=="1"\n'
                'print("valid rerun")\n')
            exe.chmod(0o755)
            run=getattr(parity,'_run_energy_rerun',None)
            self.assertTrue(callable(run),'Energy rerun must configure ranks and CPU explicitly')
            run(str(exe),Path(tmp))
            self.assertIn('valid rerun',(Path(tmp)/'mdrun.log').read_text())

    def test_command_can_use_explicit_thread_environment(self):
        with tempfile.TemporaryDirectory() as tmp:
            env={**os.environ,'OMP_NUM_THREADS':'1'}
            out=_run([sys.executable,'-c','import os; print(os.environ["OMP_NUM_THREADS"])'],tmp,Path(tmp)/'command.log',env=env)
            self.assertEqual(out.strip(),'1')
    def test_energy_components_reject_scaling_mismatch(self):
        amber = {'BOND':10., 'ANGLE':20., 'DIHED':30., 'VDWAALS':-40.,
                 'EEL':-1000., '1-4 VDW':5., '1-4 EEL':50.}
        verify = {k:v*4.184 for k,v in amber.items()}
        compare_components(amber,verify)
        verify['1-4 EEL'] *= 2
        with self.assertRaises(ValueError):
            compare_components(amber,verify)

    def test_missing_energy_component_is_rejected(self):
        with self.assertRaises(ValueError):
            compare_components({'BOND':2},{'BOND':8.368})
