"""Solvent count and parameter preparation."""
import math
import json
import re
import shutil
import subprocess
from pathlib import Path
from .manifest import counts_for_volume


def solvent_counts(volume_nm3):
    audit = counts_for_volume(volume_nm3)
    potassium = audit['potassium_acetate']['count']
    magnesium = audit['magnesium']['count']
    sodium = audit['sodium_chloride']['count']
    return {'potassium': potassium, 'magnesium': magnesium, 'sodium': sodium,
            'chloride': sodium, 'acetate': potassium + 2 * magnesium,
            'glycerol': audit['glycerol']['count'], 'concentration_audit': audit}


def verify_charge(charge):
    if not math.isfinite(charge) or abs(charge) > .001:
        raise ValueError(f'Box net charge is {charge:.6f} e; expected neutral')


def verify_stereo(parent_atoms, modified_atoms, kind):
    """Check local C1'/C2' chirality relative to the uploaded canonical U."""
    import numpy as np
    attach = {'Um': 'N1', 'Uf': 'N1', 'Psi': 'C5', 'm1Psi': 'C1'}.get(kind)
    if attach is None:
        raise ValueError('Unsupported uridine chemistry')
    def volume(atoms, center, a, b, c):
        x, y, z, w = (np.asarray(atoms[name], dtype=float) for name in (center, a, b, c))
        return float(np.dot(y-x, np.cross(z-x, w-x)))
    try:
        pairs = [
            (volume(parent_atoms, "C1'", "O4'", "C2'", 'N1'),
             volume(modified_atoms, "C1'", "O4'", "C2'", attach)),
            (volume(parent_atoms, "C2'", "C1'", "C3'", "O2'"),
             volume(modified_atoms, "C2'", "C1'", "C3'", "F2'" if kind == 'Uf' else "O2'"))]
    except KeyError as exc:
        raise ValueError(f'Missing atom needed for stereochemistry check: {exc}') from exc
    for before, after in pairs:
        if not math.isfinite(before) or not math.isfinite(after) or min(abs(before), abs(after)) < .1 or before*after <= 0:
            raise ValueError('Modified RNA sugar stereochemistry is inverted or ambiguous')


def _run(args, cwd, log):
    result = subprocess.run([str(a) for a in args], cwd=cwd, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(log).write_text(result.stdout)
    if result.returncode:
        raise RuntimeError(f'{args[0]} failed; inspect {log}')
    return result.stdout


def _leap(lines, case_dir, label):
    script = case_dir / (label + '.in')
    script.write_text('\n'.join([*lines, 'quit', '']))
    output = _run(['tleap', '-f', script.name], case_dir, case_dir / (label + '.log'))
    if 'Fatal Error' in output or not re.search(r'Errors\s*=\s*0\b', output):
        raise RuntimeError(f'tleap reported errors; inspect {label}.log')
    return output


def build_variant(case, pdb_path, output):
    from .utr_prep import build_variant as prior_build
    assets = Path(__file__).resolve().parent / 'parameter_assets'
    mods = [{'position': i, 'kind': case['kind']} for i in case['positions']]
    return prior_build(pdb_path, case['sequence'], assets / 'libraries',
                       assets / 'modxna', output, mods)


def _molecule_templates(case_dir):
    import parmed as pmd
    assets = Path(__file__).resolve().parent / 'parameter_assets' / 'cosolvent'
    for file in assets.glob('*'):
        shutil.copy2(file, case_dir / file.name)
    setup = ['source leaprc.gaff2', 'source leaprc.water.tip3p',
             'loadamberparams acetate.frcmod', 'loadamberparams glycerol.frcmod',
             'ACT = loadmol2 acetate.mol2', 'GOL = loadmol2 glycerol.mol2',
             'saveamberparm ACT act.prmtop act.inpcrd',
             'saveamberparm GOL gol.prmtop gol.inpcrd']
    _leap(setup, case_dir, 'cosolvent_templates')
    for name, expected in [('act', -1), ('gol', 0)]:
        mol = pmd.load_file(str(case_dir / f'{name}.prmtop'), xyz=str(case_dir / f'{name}.inpcrd'))
        if abs(sum(a.charge for a in mol.atoms) - expected) > .0001:
            raise ValueError(f'Invalid {name} molecular charge')
        mol.save(str(case_dir / f'{name}.gro'), overwrite=True)


def _water_count(gro):
    lines = Path(gro).read_text().splitlines()
    count = int(lines[1])
    return sum(line[5:10].strip() == 'WAT' and line[10:15].strip() == 'O'
               for line in lines[2:2+count])


def solvation_leap_setup(lines, repaired_pdb=None):
    """Load the repaired solute when requested, retaining all parameter libraries."""
    setup=[]
    for line in lines:
        if line.startswith('saveamberparm'):break
        setup.append(line)
    matches=[i for i,line in enumerate(setup) if line.startswith('complex = loadpdb')]
    if len(matches)!=1:raise ValueError('Expected exactly one complex construction in leap.in')
    if repaired_pdb is not None:
        if repaired_pdb!='soft_repair.pdb':raise ValueError('Unexpected repaired PDB filename')
        i=matches[0]
        setup[i:i+1]=['addPdbAtomMap { { "H111" "1H11" } { "H112" "2H11" } { "H113" "3H11" } }',
                      'complex = loadpdb soft_repair.pdb']
    return setup


def verify_reloaded_solute(dry, solv):
    """Reject topology changes introduced while reloading repaired coordinates."""
    if len(dry.residues)!=390 or len(solv.residues)<=390 or len(solv.atoms)<len(dry.atoms):
        raise ValueError('Unexpected solute size after solvation')
    for a,b in zip(dry.atoms,solv.atoms[:len(dry.atoms)]):
        if (a.residue.idx,a.residue.name,a.name,a.atomic_number,a.type)!=(b.residue.idx,b.residue.name,b.name,b.atomic_number,b.type) or abs(a.charge-b.charge)>1e-5 or abs(a.mass-b.mass)>1e-5:
            raise ValueError(f'Solute atom changed on solvation reload: {a.idx+1} {a.name}')
    def bonds(top,limit):
        result=[]
        for b in top.bonds:
            if b.atom1.idx>=limit or b.atom2.idx>=limit:continue
            if b.type is None:raise ValueError('Solute bond has no parameters')
            result.append((min(b.atom1.idx,b.atom2.idx),max(b.atom1.idx,b.atom2.idx),round(b.type.req,5),round(b.type.k,5)))
        return sorted(result)
    if bonds(dry,len(dry.atoms))!=bonds(solv,len(dry.atoms)):
        raise ValueError('Solute bonds or bond parameters changed on solvation reload')


def solvate_case(case_dir, seed, gmx='gmx', padding_A=12.0, repaired_pdb=None):
    """Create a neutral acetate/Mg/glycerol solvent and an equivalent GROMACS topology."""
    import parmed as pmd
    case_dir = Path(case_dir).resolve()
    if padding_A < 10:
        raise ValueError('Padding below 10 Å cannot be used with the 1 nm cutoff')
    dry = pmd.load_file(str(case_dir / 'dry.prmtop'), xyz=str(case_dir / 'dry.inpcrd'))
    charge = sum(a.charge for a in dry.atoms)
    if abs(charge - round(charge)) > .001:
        raise ValueError('Dry complex charge is not integral')
    if repaired_pdb is not None and not (case_dir/repaired_pdb).is_file():
        raise FileNotFoundError('Missing repaired solute coordinates')
    setup = solvation_leap_setup((case_dir/'leap.in').read_text().splitlines(),repaired_pdb)
    setup += ['source leaprc.water.tip3p', 'loadamberparams frcmod.ions234lm_126_tip3p']
    common = [f'solvatebox complex TIP3PBOX {padding_A:.3f}']
    probe = _leap(setup + common, case_dir, 'box_probe')
    match = re.search(r'Volume:\s*([\d.]+)\s+A\^3', probe)
    if not match:
        raise ValueError('LEaP did not report box volume')
    volume_nm3 = float(match.group(1)) / 1000
    counts = solvent_counts(volume_nm3)
    additions = []
    neutral = int(round(charge))
    if neutral < 0:
        additions.append(f'addionsrand complex K+ {-neutral}')
    elif neutral > 0:
        additions.append(f'addionsrand complex Cl- {neutral}')
    for name, count in [('K+', counts['potassium']), ('MG', counts['magnesium']),
                        ('Na+', counts['sodium']), ('Cl-', counts['chloride'])]:
        if count:
            additions.append(f'addionsrand complex {name} {count}')
    _leap(setup + common + additions + ['saveamberparm complex solv.prmtop solv.inpcrd'],
          case_dir, 'solvate')
    solv = pmd.load_file(str(case_dir / 'solv.prmtop'), xyz=str(case_dir / 'solv.inpcrd'))
    if repaired_pdb is not None:verify_reloaded_solute(dry,solv)
    solv.save(str(case_dir / 'solv.gro'), overwrite=True)
    _molecule_templates(case_dir)
    initial_water = sum(r.name == 'WAT' for r in solv.residues)
    if initial_water == 0 or any(r.name != 'WAT' for r in solv.residues[-initial_water:]):
        raise ValueError('Expected contiguous waters at the end of LEaP topology')
    current = case_dir / 'solv.gro'
    for index, (molecule, key) in enumerate([('act', 'acetate'), ('gol', 'glycerol')]):
        count = counts[key]
        if count == 0:
            continue
        target = case_dir / f'insert_{molecule}.gro'
        out = _run([gmx, 'insert-molecules', '-f', current, '-ci', case_dir / f'{molecule}.gro',
                    '-replace', 'resname WAT', '-nmol', count, '-try', 500,
                    '-seed', seed + index, '-o', target], case_dir, case_dir / f'insert_{molecule}.log')
        m = re.search(r'Added\s+(\d+)\s+molecules\s+\(out of\s+(\d+)', out)
        if not m or tuple(map(int, m.groups())) != (count, count):
            raise ValueError(f'Could not place all {key} molecules')
        current = target
    remaining = _water_count(current)
    removed = initial_water - remaining
    if remaining <= 0 or removed < 0:
        raise ValueError('Invalid water replacement count')
    mixture = solv[:len(solv.atoms) - 3 * removed]
    act = pmd.load_file(str(case_dir / 'act.prmtop'))
    gol = pmd.load_file(str(case_dir / 'gol.prmtop'))
    if counts['acetate']:
        mixture += act * counts['acetate']
    if counts['glycerol']:
        mixture += gol * counts['glycerol']
    mixture.box = solv.box
    verify_charge(sum(a.charge for a in mixture.atoms))
    gro = pmd.load_file(str(current), skip_bonds=True)
    if len(gro.atoms) != len(mixture.atoms):
        raise ValueError('Coordinate/topology atom count mismatch')
    for a, b in zip(gro.atoms, mixture.atoms):
        if a.name != b.name or a.residue.name != b.residue.name:
            raise ValueError(f'Coordinate/topology atom ordering mismatch: {a} / {b}')
    molecules = dry.split()
    solute_molecules = sorted(n for _, numbers in molecules for n in numbers)
    if solute_molecules != list(range(len(solute_molecules))) or len(solute_molecules) not in (1, 2):
        raise ValueError('Expected one or two connected solute molecules')
    combine = [solute_molecules] if len(solute_molecules) == 2 else None
    mixture.save(str(case_dir / 'topol.top'), overwrite=True, combine=combine)
    shutil.copy2(current, case_dir / 'solvated.gro')
    counts.update({'volume_nm3': volume_nm3, 'neutralization_charge_e': neutral,
                   'water_before': initial_water, 'water_after': remaining,
                   'net_charge_e': sum(a.charge for a in mixture.atoms),
                   'magnesium_model': 'Li/Merz TIP3P 12-6 compromise set',
                   'note': 'Finite count is total, not bulk free Mg concentration.'})
    total_k = counts['potassium'] + max(-neutral, 0)
    total_cl = counts['chloride'] + max(neutral, 0)
    counts['total_ions_initial_box'] = {'K+': total_k, 'Mg2+': counts['magnesium'],
                                       'Na+': counts['sodium'], 'Cl-': total_cl,
                                       'acetate': counts['acetate']}
    counts['total_ions_initial_mM'] = {k: v/(volume_nm3*.602214076)*1000
                                      for k,v in counts['total_ions_initial_box'].items()}
    (case_dir / 'solvent_audit.json').write_text(json.dumps(counts, indent=2))
    return counts
