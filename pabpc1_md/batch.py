"""One-replica batch orchestration for the 25 workbook-selected complexes."""
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import os
import tempfile
import zipfile
from pathlib import Path

from .manifest import read_cases, match_inputs, seed_for
from .preparation import build_variant, solvate_case, verify_stereo
from .simulation import run_stage, render_index, verify_restart_identity, write_position_restraints, production_steps
from .analysis import analyze_case, trajectory_qa, combine_replicas, frame_controls, gb_input
from .parity import verify_case_energy
from .soft_repair import soft_repair


def _sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def _code_sha():
    root = Path(__file__).resolve().parent
    h = hashlib.sha256()
    for path in sorted(x for x in root.rglob('*') if x.is_file() and
                       (x.suffix == '.py' and 'tests' not in x.parts or 'parameter_assets' in x.parts)):
        h.update(str(path.relative_to(root)).encode()); h.update(path.read_bytes())
    return h.hexdigest()


def _atomic_json(path, data):
    path = Path(path); temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def _versions(gmx):
    import parmed
    import openmm
    result = subprocess.run([gmx, '--version'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, check=True)
    version_line = next((x.strip() for x in result.stdout.splitlines() if x.startswith('GROMACS version:')), '')
    gpu_line = next((x.strip() for x in result.stdout.splitlines() if x.startswith('GPU support:')), '')
    amberhome = Path(os.environ.get('AMBERHOME','/nonexistent'))
    records = list((amberhome/'conda-meta').glob('ambertools-*.json'))
    if len(records) != 1 or not version_line:
        raise ValueError('Cannot identify AmberTools or GROMACS version')
    amber = json.loads(records[0].read_text())
    return {'python':sys.version.split()[0], 'parmed':parmed.__version__,'openmm':openmm.__version__,
            'ambertools':amber['version'], 'ambertools_build':amber['build'],
            'gromacs':version_line, 'gromacs_gpu':gpu_line}


def prepare_run(root, workbook, pdb_zip, replica, production_ns=100, gmx='gmx', gpu=True):
    root = Path(root).resolve(); root.mkdir(parents=True, exist_ok=True)
    cases = read_cases(workbook); mapping = match_inputs(cases, pdb_zip)
    if replica not in (1, 2, 3):
        raise ValueError('Replica must be 1, 2 or 3')
    production_steps(production_ns)
    versions = _versions(gmx)
    if gpu and 'CUDA' not in versions['gromacs_gpu']:
        raise ValueError('A CUDA-enabled GROMACS build is required for GPU production')
    config = {'replica': replica, 'production_ns': float(production_ns),
              'workbook_sha256': _sha(workbook), 'pdb_zip_sha256': _sha(pdb_zip),
              'code_sha256': _code_sha(), 'temperature_K': 310.15, 'gpu_required':gpu,
              'initial_geometry_repair':'OpenMM CPU soft overlap, backbone restraints, all bonds constrained, up to 1500 iterations',
              'software_versions':versions}
    digest = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()
    metadata = root / 'run.json'
    if metadata.exists():
        verify_restart_identity(json.loads(metadata.read_text())['fingerprint'], digest)
    else:
        _atomic_json(metadata, {'fingerprint': digest, **config, 'cases': cases, 'input_mapping': mapping})
    return cases, mapping


def _validate_and_index(case_dir):
    import numpy as np
    import parmed as pmd
    from scipy.spatial import cKDTree
    root = Path(case_dir)
    dry = pmd.load_file(str(root/'dry.prmtop'))
    coordinates = pmd.load_file(str(root/'min_free.gro'), skip_bonds=True)
    xyz = coordinates.coordinates
    if len(dry.residues) != 390 or len(xyz) < len(dry.atoms) or not np.isfinite(xyz).all():
        raise ValueError('Invalid minimised coordinates or solute topology')
    defects = []
    for bond in dry.bonds:
        a, b = bond.atom1, bond.atom2
        if a.atomic_number <= 1 or b.atomic_number <= 1:
            continue
        distance = float(np.linalg.norm(xyz[a.idx] - xyz[b.idx]))
        if bond.type is None or abs(distance - bond.type.req) > .30:
            defects.append((a.idx+1, b.idx+1, distance))
    if defects:
        raise ValueError(f'Heavy-atom bond deviations >0.30 Å after minimization: {defects[:5]}')
    case = json.loads((root/'prepared.json').read_text())['case']
    parent_by_residue = {}
    for line in (root/'parent.pdb').read_text().splitlines():
        if line.startswith('ATOM  ') and line[21] == 'A':
            residue = int(line[22:26]); name = line[12:16].strip()
            parent_by_residue.setdefault(residue, {})[name] = [float(line[i:i+8]) for i in (30,38,46)]
    attachment = {'Um': ("C1'", 'N1'), 'Uf': ("C1'", 'N1'),
                  'Psi': ("C1'", 'C5'), 'm1Psi': ("C1'", 'C1')}
    extra = {'Um': ("O2'", 'CM2'), 'Uf': ("C2'", "F2'"),
             'Psi': ("C1'", 'C5'), 'm1Psi': ('N5', 'C8')}
    for position in case['positions']:
        residue = dry.residues[position-1]
        if residue.name not in ('X10','X15'):
            raise ValueError(f'Modified residue {position} has wrong template')
        atoms = {a.name: xyz[a.idx] for a in residue.atoms}
        bonds = {frozenset((b.atom1.name,b.atom2.name)) for b in dry.bonds
                 if b.atom1.residue is residue and b.atom2.residue is residue}
        if frozenset(attachment[case['kind']]) not in bonds or frozenset(extra[case['kind']]) not in bonds:
            raise ValueError(f'Incorrect {case["kind"]} bond pattern at {position}')
        verify_stereo(parent_by_residue[position], atoms, case['kind'])
    rna = [a.idx+1 for a in dry.atoms if a.residue.idx < 30]
    protein = [a.idx+1 for a in dry.atoms if a.residue.idx >= 30]
    rna_heavy = [a.idx for a in dry.atoms if a.residue.idx < 30 and a.atomic_number > 1]
    protein_heavy = [a.idx for a in dry.atoms if a.residue.idx >= 30 and a.atomic_number > 1]
    minimum = float(cKDTree(xyz[protein_heavy]).query(xyz[rna_heavy])[0].min())
    if minimum < 1.8:
        raise ValueError(f'Protein–RNA heavy-atom distance {minimum:.2f} Å is too close')
    neighbours = cKDTree(xyz[protein_heavy]).query_ball_point(xyz[rna_heavy], 5.0)
    rna_contacts = [rna_heavy[i]+1 for i,near in enumerate(neighbours) if near]
    protein_contacts = sorted({protein_heavy[j]+1 for near in neighbours for j in near})
    if not rna_contacts or not protein_contacts:
        raise ValueError('No protein–RNA heavy-atom contacts within 5 Å; inspect the starting pose')
    (root/'index.ndx').write_text(render_index(rna, protein, len(xyz), rna_contacts+protein_contacts))
    links = []
    graph = {frozenset((bond.atom1.idx+1,bond.atom2.idx+1)) for bond in dry.bonds}
    for i in range(29):
        left = [a.idx+1 for a in dry.residues[i].atoms if a.name == "O3'"]
        right = [a.idx+1 for a in dry.residues[i+1].atoms if a.name == 'P']
        if len(left) != 1 or len(right) != 1 or frozenset((left[0],right[0])) not in graph:
            raise ValueError(f'Missing RNA phosphodiester bond at positions {i+1}/{i+2}')
        links.append([left[0],right[0]])
    _atomic_json(root/'rna_links.json', links)
    _atomic_json(root/'geometry_screen.json', {'minimum_protein_rna_heavy_A': minimum,
                 'heavy_bond_deviation_limit_A': .30,
                 'initial_interface_cutoff_A': 5.0,
                 'interface_rna_heavy_atoms': len(rna_contacts),
                 'interface_protein_heavy_atoms': len(protein_contacts),
                 'modified_sugar_chirality': 'matched to uploaded parent at each changed residue',
                 'limitations': 'Screen does not validate absolute stereochemistry, pose or convergence.'})


def run_batch(root, workbook, pdb_zip, replica, production_ns=100, gmx='gmx', gpu=True, max_hours=3):
    root = Path(root).resolve(); cases, mapping = prepare_run(root, workbook, pdb_zip, replica, production_ns, gmx, gpu)
    status = [{'id': c['id'], 'status': 'not_started', 'detail': ''} for c in cases]
    for case_index, case in enumerate(cases):
        cid = case['id']
        print(f"\nReplica {replica} | case {case_index + 1}/{len(cases)} | "
              f"{case['gene']} | {case['kind']} | {cid}", flush=True)
        folder = root/'cases'/cid; folder.mkdir(parents=True, exist_ok=True)
        prepared = folder/'prepared'
        try:
            if not prepared.exists():
                tmp = Path(tempfile.mkdtemp(prefix='prep_', dir=folder))
                try:
                    with zipfile.ZipFile(pdb_zip) as z:
                        raw = z.read(mapping[case['parent_id']]['member'])
                    if hashlib.sha256(raw).hexdigest() != case['pdb_sha256']:
                        raise ValueError('Parent PDB hash changed')
                    pdb = tmp/'parent.pdb'; pdb.write_bytes(raw)
                    build_variant(case, pdb, tmp)
                    print('  Repairing severe initial overlaps before solvation',flush=True)
                    repair=soft_repair(tmp/'dry.prmtop',tmp/'dry.inpcrd',pdb,case,tmp/'soft_repair.pdb')
                    _atomic_json(tmp/'soft_repair.json',repair)
                    print('  Repair minimum RNA–protein distance (Å):',round(repair['rna_protein_min_A'],3),flush=True)
                    solvate_case(tmp, seed_for(replica,cid), gmx=gmx,repaired_pdb='soft_repair.pdb')
                    write_position_restraints(tmp)
                    files = ['parent.pdb', 'dry.prmtop', 'dry.inpcrd', 'soft_repair.pdb','soft_repair.json','topol.top', 'solvated.gro',
                             'posre_strong.itp', 'posre_weak.itp', 'solvent_audit.json']
                    _atomic_json(tmp/'prepared.json', {'case': case, 'seed': seed_for(replica,cid),
                                                      'hashes':{name:_sha(tmp/name) for name in files}})
                    tmp.rename(prepared)
                except Exception as exc:
                    failed = folder/('failed_' + tmp.name)
                    tmp.rename(failed)
                    raise RuntimeError(f'{exc}; preparation files retained in {failed}') from exc
            saved = json.loads((prepared/'prepared.json').read_text())
            if saved['case'] != case or saved['seed'] != seed_for(replica,cid):
                raise ValueError('Prepared case or seed changed')
            if not saved.get('hashes'):
                raise ValueError('Prepared system is missing its checksums')
            for name, digest in saved['hashes'].items():
                if not (prepared/name).is_file() or _sha(prepared/name) != digest:
                    raise ValueError(f'Prepared system changed: {name}')
            pending = False
            for stage in ('min_strong','min_weak','min_free','heat','nvt','npt','production'):
                print(f'  {stage}: starting or checking checkpoint', flush=True)
                done = run_stage(prepared, stage, seed_for(replica,cid), production_ns,
                                 gmx=gmx, gpu=gpu, max_hours=max_hours)
                if not done:
                    print(f'  {stage}: paused at a checkpoint', flush=True)
                    status[case_index] = {'id':cid, 'status':'interrupted', 'detail':stage}
                    pending = True; break
                print(f'  {stage}: complete and verified', flush=True)
                if stage == 'min_free':
                    _validate_and_index(prepared)
                    print('  Checking Amber/GROMACS energy components', flush=True)
                    verify_case_energy(prepared, gmx=gmx)
            if pending:
                break
            print('  Checking trajectory for MM/GBSA preparation', flush=True)
            trajectory_qa(prepared, gmx=gmx)
            status[case_index] = {'id': cid, 'status': 'complete', 'detail': ''}
            print(f'  Case {case_index + 1}/{len(cases)} complete', flush=True)
        except Exception as exc:
            status[case_index] = {'id': cid, 'status': 'failed', 'detail': str(exc)}
            print('FAILED:', str(exc), flush=True)
        finally:
            _atomic_json(root/'run_status.json', status)
    return status


def analyze_batch(root, gmx='gmx', mmpbsa='gmx_MMPBSA', startframe=None, interval=None):
    root = Path(root).resolve(); meta = json.loads((root/'run.json').read_text())
    if _code_sha() != meta['code_sha256']:
        raise ValueError('Analysis code differs from the code used for MD')
    if startframe is None and interval is None:
        startframe, interval = frame_controls(meta['production_ns'])
    elif startframe is None or interval is None:
        raise ValueError('Specify both startframe and interval or neither')
    mmpbsa_version = subprocess.run([mmpbsa, '--version'], stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, check=True).stdout.strip()
    protocol = {'gb_input': gb_input(startframe, interval), 'mmpbsa_version':mmpbsa_version,
                'analysis_versions':_versions(gmx), 'code_sha256':_code_sha()}
    protocol_path = root/'mmpbsa_protocol.json'
    if protocol_path.exists() and json.loads(protocol_path.read_text()) != protocol:
        raise ValueError('MM/GBSA protocol or software differs from the existing results')
    if not protocol_path.exists():
        _atomic_json(protocol_path, protocol)
    status_path = root/'run_status.json'
    if not status_path.is_file():
        raise ValueError('MD run status is missing')
    current_status = {row['id']:row['status'] for row in json.loads(status_path.read_text())}
    cases = meta['cases']; reports = []
    for case in cases:
        folder = root/'cases'/case['id']/'prepared'
        try:
            if current_status.get(case['id']) != 'complete':
                raise ValueError('MD case is not marked complete including diagnostics')
            score = analyze_case(folder, startframe, interval, gmx, mmpbsa)
            reports.append({**case, 'status': 'scored', **score})
        except Exception as exc:
            reports.append({**case, 'status': 'failed', 'detail': str(exc)})
            print('FAILED',case['id'],str(exc),flush=True)
    means = {r['id']:r['mean_kcal_mol'] for r in reports if r['status']=='scored' and r['kind']=='unmodified'}
    fields = ['id','parent_id','gene','kind','status','frames','mean_kcal_mol',
              'frame_sd_kcal_mol','block_sem_kcal_mol','parent_difference_kcal_mol','detail']
    with tempfile.NamedTemporaryFile('w', newline='', dir=root, prefix='.mmpbsa_summary_',
                                     suffix='.tmp', delete=False) as f:
        temp = Path(f.name)
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore'); writer.writeheader()
        for r in reports:
            if r['status']=='scored' and r['parent_id'] in means:
                r['parent_difference_kcal_mol'] = r['mean_kcal_mol'] - means[r['parent_id']]
            writer.writerow(r)
    temp.replace(root/'mmpbsa_summary.csv')
    return reports


def aggregate_replicas(run_dir):
    run_dir = Path(run_dir).resolve(); rows = []; reference = None; scoring_reference = None
    for replica in (1,2,3):
        root = run_dir/f'replica_{replica}'
        if not (root/'run.json').exists() or not (root/'mmpbsa_summary.csv').exists():
            rows.append([]); continue
        metadata = json.loads((root/'run.json').read_text())
        if metadata.get('replica') != replica:
            raise ValueError('Replica folder and metadata disagree')
        identity = tuple(metadata[x] for x in ('production_ns','workbook_sha256','pdb_zip_sha256',
                                                'code_sha256','software_versions','gpu_required'))
        if reference is not None and identity != reference:
            raise ValueError('Replicate inputs or protocols do not match')
        reference = identity
        protocol_file = root/'mmpbsa_protocol.json'
        if not protocol_file.is_file():
            raise ValueError('Scored replicate is missing MM/GBSA protocol provenance')
        protocol = json.loads(protocol_file.read_text())
        if scoring_reference is not None and protocol != scoring_reference:
            raise ValueError('MM/GBSA frame settings or software do not match across replicates')
        scoring_reference = protocol
        with (root/'mmpbsa_summary.csv').open(newline='') as f:
            rows.append(list(csv.DictReader(f)))
    combined = combine_replicas(rows)
    fields = ['id','parent_id','kind','n_replicates','replica_1','replica_2','replica_3',
              'mean_difference_kcal_mol','sd_difference_kcal_mol','complete_3_replicates']
    with tempfile.NamedTemporaryFile('w', newline='', dir=run_dir, prefix='.replicate_summary_',
                                     suffix='.tmp', delete=False) as f:
        temp = Path(f.name)
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');writer.writeheader()
        for r in combined:
            for number in (1,2,3):
                r[f'replica_{number}'] = r['replicate_differences_kcal_mol'].get(number)
            writer.writerow(r)
    temp.replace(run_dir/'across_replicates.csv')
    return combined
