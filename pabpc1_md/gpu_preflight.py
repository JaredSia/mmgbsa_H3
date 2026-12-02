"""Run a disposable GROMACS GPU kernel check before an MD batch."""
import os
import subprocess
import tempfile
from pathlib import Path


def write_probe_files(root):
    root = Path(root)
    (root/'probe.mdp').write_text('''integrator = steep
nsteps = 0
cutoff-scheme = Verlet
nstlist = 1
rlist = 1.0
coulombtype = Cut-off
rcoulomb = 1.0
vdwtype = Cut-off
rvdw = 1.0
pbc = xyz
constraints = none
''')
    (root/'probe.top').write_text('''[ defaults ]
1 2 yes 0.5 0.833333
[ atomtypes ]
X 1 12.011 0.0 A 0.3 0.1
[ moleculetype ]
PRB 1
[ atoms ]
1 X 1 PRB C1 1 0.0 12.011
[ system ]
GPU preflight
[ molecules ]
PRB 64
''')
    atoms = [(i+1,'C1',i+1,0.5+0.5*(i//16),0.5+0.5*((i//4)%4),0.5+0.5*(i%4))
             for i in range(64)]
    lines = ['GPU preflight', str(len(atoms))]
    lines += [f'{res:5d}{"PRB":<5}{name:>5}{idx:5d}{x:8.3f}{y:8.3f}{z:8.3f}'
              for res,name,idx,x,y,z in atoms]
    lines.append('   4.00000   4.00000   4.00000')
    (root/'probe.gro').write_text('\n'.join(lines)+'\n')


def check_gpu(gmx, env, scratch_parent=None):
    """Require a real CUDA-backed mdrun to initialize; leave user files untouched."""
    with tempfile.TemporaryDirectory(prefix='pabpc1_gpu_preflight_',dir=scratch_parent) as tmp:
        root = Path(tmp)
        write_probe_files(root)
        child_env = dict(env, OMP_NUM_THREADS='2')
        commands = [
            [gmx,'grompp','-f','probe.mdp','-c','probe.gro','-p','probe.top','-o','probe.tpr','-maxwarn','0'],
            [gmx,'mdrun','-s','probe.tpr','-deffnm','probe','-nsteps','0','-nb','gpu','-ntmpi','1','-ntomp','2'],
        ]
        for command in commands:
            try:
                proc = subprocess.run([str(x) for x in command],cwd=root,env=child_env,
                    stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120)
            except subprocess.TimeoutExpired as exc:
                raise RuntimeError('GROMACS GPU preflight timed out; no batch was started') from exc
            if proc.returncode:
                raise RuntimeError('GROMACS GPU preflight failed; no batch was started.\n'+proc.stdout[-5000:])
        print('GPU preflight passed: GROMACS initialized a zero-step GPU calculation.',flush=True)
        return proc.stdout
