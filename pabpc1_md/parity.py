"""Compare Amber and converted GROMACS vacuum energy components per case."""
import json
import math
import re
import subprocess
import os
from pathlib import Path
from .simulation import _file_hash

COMPONENTS = ('BOND','ANGLE','DIHED','VDWAALS','EEL','1-4 VDW','1-4 EEL')


def compare_components(amber_kcal, gromacs_kj):
    if set(amber_kcal) != set(COMPONENTS) or set(gromacs_kj) != set(COMPONENTS):
        raise ValueError('Missing energy components for topology comparison')
    report = {}
    for name in COMPONENTS:
        a = float(amber_kcal[name]); b = float(gromacs_kj[name])/4.184
        if not math.isfinite(a) or not math.isfinite(b):
            raise ValueError('Non-finite energy in topology comparison')
        tolerance = .15 + .001*max(abs(a), abs(b))
        report[name] = {'amber_kcal_mol':a, 'gromacs_kcal_mol':b,
                        'absolute_difference_kcal_mol':abs(a-b), 'tolerance_kcal_mol':tolerance}
        if abs(a-b) > tolerance:
            raise ValueError(f'Amber/GROMACS energy mismatch for {name}: {a:.4f} vs {b:.4f} kcal/mol')
    return report


def _run(args, root, log, input_text=None, allow_error=False, env=None):
    proc = subprocess.run([str(x) for x in args],cwd=root,input=input_text,text=True,
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env)
    Path(log).write_text(proc.stdout)
    if proc.returncode and not allow_error:
        raise RuntimeError(f'{args[0]} failed; see {log}')
    return proc.stdout


def _run_energy_rerun(gmx, out):
    # The single-frame topology check is CPU-only; specify both rank and thread
    # counts because GPU-capable thread-MPI builds reject an unspecified rank.
    return _run([gmx,'mdrun','-s','energy.tpr','-rerun','coordinates.gro',
                 '-deffnm','rerun','-ntmpi','1','-ntomp','1','-nb','cpu'],
                out,out/'mdrun.log',env={**os.environ,'OMP_NUM_THREADS':'1'})


def _amber_energies(path):
    text = Path(path).read_text().split('FINAL RESULTS')[-1]
    result = {}
    for name in COMPONENTS:
        match = re.search(r'(?:^|\s)'+re.escape(name)+r'\s*=\s*([-+0-9.eE]+)',text,re.M)
        if not match:
            raise ValueError(f'Cannot parse Amber component {name}')
        result[name] = float(match.group(1))
    return result


def _xvg_energies(path):
    text = Path(path).read_text().splitlines()
    labels = {}
    for line in text:
        m = re.match(r'@\s+s(\d+)\s+legend\s+"([^"]+)"',line)
        if m: labels[int(m.group(1))] = m.group(2)
    data = [line for line in text if line and not line.startswith(('#','@'))]
    if len(data) != 1:
        raise ValueError('Energy comparison requires exactly one frame')
    values = [float(v) for v in data[0].split()][1:]
    raw = {name:values[i] for i,name in labels.items()}
    aliases = {'BOND':'Bond','ANGLE':'Angle','VDWAALS':'LJ (SR)', 'EEL':'Coulomb (SR)',
               '1-4 VDW':'LJ-14','1-4 EEL':'Coulomb-14'}
    try:
        result = {dst:raw[src] for dst,src in aliases.items()}
        dihedral_names = [k for k in raw if 'Dih.' in k]
        if not dihedral_names:
            raise KeyError('dihedral energy')
        result['DIHED'] = sum(raw[k] for k in dihedral_names)
        return result
    except KeyError as exc:
        raise ValueError(f'Missing GROMACS energy component {exc}') from exc


def verify_case_energy(case_dir, gmx='gmx'):
    """Compare full solute's per-component energies at the minimized coordinates.

    Both use a 5 nm unshifted cutoff in a large box; this is a topology conversion
    check, not a comparison of PME or of the explicit solvent ensemble.
    """
    import numpy as np
    import parmed as pmd
    root = Path(case_dir).resolve(); out = root/'energy_parity'; out.mkdir(exist_ok=True)
    names = ['dry.prmtop','min_free.gro','topol.top']
    hashes = {name:_file_hash(root/name) for name in names}
    previous = out/'pass.json'
    if previous.exists():
        record = json.loads(previous.read_text())
        if record.get('input_sha256') != hashes:
            raise ValueError('Energy parity input changed since it was checked')
        return record['components']
    dry = pmd.load_file(str(root/'dry.prmtop'))
    gro = pmd.load_file(str(root/'min_free.gro'),skip_bonds=True)
    top = pmd.load_file(str(root/'topol.top'))
    n = len(dry.atoms)
    if len(top.atoms) < n or len(gro.atoms) < n:
        raise ValueError('Converted topology or coordinates omit solute atoms')
    for a,b in zip(dry.atoms,top.atoms[:n]):
        if a.name != b.name or a.residue.name != b.residue.name:
            raise ValueError('Converted solute atom order changed')
    xyz = np.asarray(gro.coordinates[:n],dtype=float)
    if not np.isfinite(xyz).all():
        raise ValueError('Non-finite coordinates')
    xyz = xyz - xyz.min(axis=0) + 55.0
    box = (np.ptp(xyz,axis=0) + 110.0).tolist() + [90.,90.,90.]
    dry.coordinates = xyz; dry.box = box
    dry.save(str(out/'amber.rst7'),overwrite=True)
    converted = top[:n]; converted.coordinates = xyz; converted.box = box
    molecules = sorted(i for _,indices in converted.split() for i in indices)
    if len(molecules) not in (1,2):
        raise ValueError('Expected one RNA and one protein molecule')
    combine = [molecules] if len(molecules) == 2 else None
    converted.save(str(out/'gromacs.top'),overwrite=True,combine=combine)
    converted.save(str(out/'coordinates.gro'),overwrite=True,precision=7)
    (out/'amber.in').write_text('energy comparison\n&cntrl\n imin=1, maxcyc=1, ncyc=1, ntb=0, cut=50.0,\n/\n')
    _run(['sander','-O','-i','amber.in','-p',root/'dry.prmtop','-c','amber.rst7',
          '-o','amber.out','-r','unused.rst7'],out,out/'sander.log')
    mdp = '''integrator = md
nsteps = 0
cutoff-scheme = Verlet
nstlist = 1
pbc = xyz
rlist = 5.0
coulombtype = Cut-off
rcoulomb = 5.0
coulomb-modifier = None
rvdw = 5.0
vdw-modifier = None
constraints = none
'''
    (out/'energy.mdp').write_text(mdp)
    _run([gmx,'grompp','-f','energy.mdp','-c','coordinates.gro','-p','gromacs.top',
          '-o','energy.tpr','-maxwarn','0'],out,out/'grompp.log')
    _run_energy_rerun(gmx,out)
    menu = _run([gmx,'energy','-f','rerun.edr','-o','unused.xvg'],out,out/'energy_menu.log','0\n',True)
    choices = dict((name,int(number)) for number,name in re.findall(r'(\d+)\s+([A-Za-z][A-Za-z0-9_.()\-]+)',menu))
    required = ['Bond','Angle','LJ-14','Coulomb-14','LJ-(SR)','Coulomb-(SR)']
    dihedrals = [x for x in choices if 'Dih.' in x]
    if any(x not in choices for x in required) or not dihedrals:
        raise ValueError('GROMACS energy menu is missing required components')
    selected = [choices[x] for x in required+dihedrals]
    _run([gmx,'energy','-f','rerun.edr','-o','components.xvg'],out,out/'energy.log',
         ' '.join(map(str,selected))+' 0\n')
    amber = _amber_energies(out/'amber.out'); gromacs = _xvg_energies(out/'components.xvg')
    try:
        report = compare_components(amber,gromacs)
    except ValueError:
        (out/'mismatch.json').write_text(json.dumps({'amber_kcal':amber,'gromacs_kj':gromacs},indent=2)+'\n')
        raise
    (out/'pass.json').write_text(json.dumps({'cutoff_nm':5.0,'components':report,'input_sha256':hashes,
            'scope':'full solute; unshifted vacuum cutoff; PME and solvent not tested'},indent=2)+'\n')
    return report
