"""GROMACS stage definitions and restart fingerprints."""
import hashlib
import json
import math
import re
import subprocess
import time
from pathlib import Path


def production_steps(nanoseconds):
    ns = float(nanoseconds)
    if not math.isfinite(ns) or ns <= 0:
        raise ValueError('Production duration must be positive and finite')
    steps = ns * 500000
    if abs(round(steps) - steps) > 1e-6:
        raise ValueError('Duration must be an exact number of 2 fs steps')
    return int(round(steps))


def fingerprint(config, input_digest):
    data = json.dumps({'config': config, 'input_digest': input_digest}, sort_keys=True,
                      separators=(',', ':'), allow_nan=False).encode()
    return hashlib.sha256(data).hexdigest()


def checkpoint_step(text):
    matches = re.findall(r'^\s*step\s*=\s*(\d+)\s*$', text, re.M)
    if len(matches) != 1:
        raise ValueError('Checkpoint does not contain exactly one step')
    return int(matches[0])


def verify_restart_identity(saved, current):
    if saved != current:
        raise ValueError('Cannot resume: inputs or configuration changed')


def render_index(rna, protein, system_total, interface=None):
    a, b = list(rna), list(protein)
    if not a or not b or len(set(a)) != len(a) or len(set(b)) != len(b) or set(a) & set(b):
        raise ValueError('RNA and protein must be non-empty disjoint groups')
    if set(a) | set(b) != set(range(1, len(a) + len(b) + 1)) or system_total < len(a) + len(b):
        raise ValueError('Complex must cover the first contiguous topology atoms')
    groups = [('System', range(1, system_total + 1)), ('Protein', b), ('RNA', a),
              ('Complex', sorted(a + b))]
    if interface is not None:
        interface = sorted(set(interface))
        if not set(interface).issubset(set(a+b)) or not set(interface)&set(a) or not set(interface)&set(b):
            raise ValueError('Interface must include protein and RNA atoms only')
        groups.append(('Interface', interface))
    lines = []
    for name, indexes in groups:
        lines.append(f'[ {name} ]')
        indexes = list(indexes)
        for i in range(0, len(indexes), 15):
            lines.append(' '.join(map(str, indexes[i:i+15])))
    return '\n'.join(lines) + '\n'


def write_position_restraints(case_dir):
    import parmed as pmd
    root = Path(case_dir)
    dry = pmd.load_file(str(root / 'dry.prmtop'))
    if len(dry.residues) != 390:
        raise ValueError('Expected 30 RNA and 360 protein residues')
    rna_names = {"P", "O5'", "C5'", "C4'", "C3'", "O3'"}
    protein_names = {'N', 'CA', 'C', 'O'}
    ids = [a.idx + 1 for a in dry.atoms if a.atomic_number > 1 and
           a.name in (rna_names if a.residue.idx < 30 else protein_names)]
    if not ids:
        raise ValueError('No backbone atoms selected for restraints')
    for name, force in [('strong', 20920), ('weak', 4184)]:
        lines = ['[ position_restraints ]', '; atom type fx fy fz']
        lines += [f'{i} 1 {force} {force} {force}' for i in ids]
        (root / f'posre_{name}.itp').write_text('\n'.join(lines) + '\n')
    top_path = root / 'topol.top'
    top = top_path.read_text()
    markers = list(re.finditer(r'^\[\s*moleculetype\s*\]', top, re.M))
    if len(markers) < 2:
        raise ValueError('Cannot identify end of solute moleculetype')
    include = '\n#ifdef STRONG\n#include "posre_strong.itp"\n#endif\n#ifdef WEAK\n#include "posre_weak.itp"\n#endif\n\n'
    top_path.write_text(top[:markers[1].start()] + include + top[markers[1].start():])


def _command(args, cwd, logfile):
    proc = subprocess.run([str(x) for x in args], cwd=cwd, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True)
    Path(logfile).write_text(proc.stdout)
    if proc.returncode:
        raise RuntimeError(f'{args[0]} failed: see {logfile}')
    return proc.stdout


def _progress_command(args, cwd, logfile, stage, expected, interval_seconds=30):
    """Save the complete mdrun transcript and show throttled step updates."""
    if expected <= 0 or interval_seconds < 0:
        raise ValueError('Invalid progress parameters')
    previous = None
    with Path(logfile).open('w', encoding='utf-8', buffering=1) as log:
        proc = subprocess.Popen([str(x) for x in args], cwd=cwd, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, encoding='utf-8',
                                errors='replace', bufsize=1)
        try:
            for line in proc.stdout:
                log.write(line)
                match = re.search(r'\bstep\s*[=:]?\s*(\d+)', line, re.IGNORECASE)
                if match:
                    step = int(match.group(1)); now = time.monotonic()
                    if previous is None or now - previous >= interval_seconds or step == expected:
                        if stage.startswith('min_') or step > expected:
                            progress = f'step {step:,}'
                        else:
                            progress = f'step {step:,} / {expected:,} ({100*step/expected:.1f}%)'
                        print(f'  {stage}: {progress}', flush=True)
                        previous = now
            code = proc.wait()
        finally:
            if proc.stdout:
                proc.stdout.close()
            if proc.poll() is None:
                proc.terminate()
                proc.wait()
    if code:
        raise RuntimeError(f'{args[0]} failed: see {logfile}')


def _md_steps(stage, nanoseconds):
    return {'heat': 25000, 'nvt': 500000, 'npt': 2500000,
            'production': production_steps(nanoseconds)}[stage]


def _file_hash(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def run_stage(case_dir, stage, seed, production_ns=100, gmx='gmx', gpu=True, max_hours=3):
    """Run or safely resume a stage. Return False if the checkpoint is incomplete."""
    root = Path(case_dir).resolve()
    names = ['min_strong', 'min_weak', 'min_free', 'heat', 'nvt', 'npt', 'production']
    if stage not in names:
        raise ValueError('Unknown stage')
    previous = names[names.index(stage)-1] if stage != names[0] else None
    start = root / (f'{previous}.gro' if previous else 'solvated.gro')
    if not start.exists():
        raise FileNotFoundError(f'Previous stage missing: {start}')
    complete = root / f'{stage}.complete.json'
    expected = 5000 if stage.startswith('min_') else _md_steps(stage, production_ns)
    if complete.exists():
        metadata = json.loads(complete.read_text())
        if metadata.get('expected_steps') != expected:
            raise ValueError('Completed stage metadata or output changed')
        for name, digest in metadata.get('hashes', {}).items():
            path = root / name
            if not path.is_file() or _file_hash(path) != digest:
                raise ValueError(f'Completed stage file changed: {name}')
        if not metadata.get('hashes'):
            raise ValueError('Completed stage lacks checksums')
        return True
    mdp = root / f'{stage}.mdp'; wanted = mdp_text(stage, production_ns, seed)
    if mdp.exists() and mdp.read_text() != wanted:
        raise ValueError(f'{stage} settings changed; cannot resume')
    mdp.write_text(wanted)
    tpr = root / f'{stage}.tpr'; checkpoint = root / f'{stage}.cpt'
    tpr_hash_path = root / f'{stage}.tpr.sha256'
    if not tpr.exists():
        if checkpoint.exists():
            raise ValueError('Checkpoint exists but input TPR is missing')
        args = [gmx, 'grompp', '-f', mdp, '-c', start, '-r', root / 'solvated.gro',
                '-p', root / 'topol.top', '-o', tpr, '-maxwarn', '0']
        if previous in {'heat', 'nvt', 'npt'}:
            prev_cpt = root / f'{previous}.cpt'
            if not prev_cpt.exists():
                raise ValueError(f'Missing previous checkpoint {prev_cpt}')
            args += ['-t', prev_cpt]
        _command(args, root, root / f'{stage}.grompp.log')
        tpr_hash_path.write_text(_file_hash(tpr) + '\n')
    elif not tpr_hash_path.is_file() or tpr_hash_path.read_text().strip() != _file_hash(tpr):
        raise ValueError('Stage TPR is missing its checksum or has changed')
    args = [gmx, 'mdrun', '-s', tpr, '-deffnm', stage, '-cpt', '5', '-maxh', max_hours, '-v']
    if gpu:
        args += ['-nb', 'gpu']
    if checkpoint.exists():
        args += ['-cpi', checkpoint, '-append']
    _progress_command(args, root, root / f'{stage}.command.log', stage, expected)
    if stage.startswith('min_'):
        log = (root / f'{stage}.log').read_text(errors='replace')
        if not (root / f'{stage}.gro').exists():
            raise ValueError('Minimization did not write final coordinates')
        summary = re.search(r'Steepest Descents (did not converge|converged) to Fmax.*? in (\d+) steps', log, re.I)
        if not summary:
            raise ValueError('Cannot determine minimization completion')
        converged = summary.group(1).lower() == 'converged'
        if not converged and int(summary.group(2)) < expected:
            return False
        if stage == 'min_free' and not converged:
            raise ValueError('Final minimization did not meet the configured force threshold')
    else:
        if not checkpoint.exists():
            raise ValueError('No checkpoint written for MD stage')
        result = _command([gmx, 'dump', '-cp', checkpoint], root, root / f'{stage}.checkpoint.log')
        step = checkpoint_step(result)
        if step < expected:
            return False
        if step != expected:
            raise ValueError('Unexpected final checkpoint step')
    outputs = [f'{stage}.tpr', f'{stage}.gro', f'{stage}.edr', f'{stage}.log']
    if not stage.startswith('min_'):
        outputs += [f'{stage}.cpt', f'{stage}.xtc']
    if stage == 'production':
        outputs += ['topol.top', 'index.ndx', 'rna_links.json', 'posre_strong.itp', 'posre_weak.itp',
                    'energy_parity/pass.json']
    for name in outputs:
        if not (root/name).is_file():
            raise ValueError(f'Completed stage output missing: {name}')
    metadata = {'stage': stage, 'expected_steps': expected,
                'hashes': {name:_file_hash(root/name) for name in outputs}}
    temporary = complete.with_suffix('.tmp')
    temporary.write_text(json.dumps(metadata) + '\n'); temporary.replace(complete)
    return True


def mdp_text(stage, nanoseconds, seed):
    if stage not in {'min_strong', 'min_weak', 'min_free', 'heat', 'nvt', 'npt', 'production'}:
        raise ValueError('Unknown GROMACS stage')
    if not isinstance(seed, int) or not 1 <= seed <= 2147483646:
        raise ValueError('Invalid simulation random seed')
    shared = '''cutoff-scheme = Verlet
nstlist = 20
rlist = 1.0
coulombtype = PME
rcoulomb = 1.0
vdwtype = Cut-off
rvdw = 1.0
pbc = xyz
constraints = h-bonds
constraint-algorithm = lincs
lincs-order = 4
'''
    if stage.startswith('min_'):
        defines = {'min_strong': '-DSTRONG', 'min_weak': '-DWEAK', 'min_free': ''}
        return shared + f'''integrator = steep
nsteps = 5000
emtol = 1000
emstep = 0.01
define = {defines[stage]}
'''
    duration = {'heat': 25000, 'nvt': 500000, 'npt': 2500000,
                'production': production_steps(nanoseconds)}[stage]
    result = shared + f'''integrator = md
dt = 0.002
nsteps = {duration}
nstxout = 0
nstvout = 0
nstfout = 0
nstxout-compressed = 5000
nstenergy = 5000
nstlog = 5000
tcoupl = V-rescale
tc-grps = System
tau-t = 1.0
ref-t = 310.15
ld-seed = {seed}
'''
    if stage == 'heat':
        result += f'''define = -DSTRONG
continuation = no
gen-vel = yes
gen-temp = 10
gen-seed = {seed}
pcoupl = no
annealing = single
annealing-npoints = 2
annealing-time = 0 50
annealing-temp = 0 310.15
'''
    else:
        result += 'gen-vel = no\ncontinuation = yes\n'
        if stage == 'nvt':
            result += 'define = -DWEAK\npcoupl = no\n'
        else:
            result += '''pcoupl = C-rescale
pcoupltype = isotropic
tau-p = 5.0
ref-p = 1.01325
compressibility = 4.5e-5
'''
            if stage == 'npt':
                result += 'define = -DWEAK\nrefcoord-scaling = all\n'
    return result
