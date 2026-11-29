"""Trajectory-based single-trajectory GBn1 analysis."""
import csv
import json
import math
import statistics
import subprocess
from pathlib import Path
from .simulation import _file_hash, production_steps


def gb_input(startframe=101, interval=100):
    if startframe < 1 or interval < 1:
        raise ValueError('Frame controls must be positive')
    return f'''&general
 startframe={startframe}, interval={interval}, PBRadii=1, radii_audit=1, keep_files=2,
/
&gb
 igb=7, saltcon=0.09, intdiel=2.0, extdiel=78.5,
 surften=0.0072, surfoff=0.0, molsurf=0,
/
'''


def frame_controls(production_ns):
    frames_after_zero = production_steps(production_ns) // 5000
    if frames_after_zero == 0:
        return (1, 1)
    interval = max(1, frames_after_zero // 100)
    return (interval + 1, interval)


def parse_delta_frames(path):
    lines = Path(path).read_text().splitlines()
    try:
        start = lines.index('Delta Energy Terms') + 1
    except ValueError as exc:
        raise ValueError('Missing Delta Energy Terms in gmx_MMPBSA CSV') from exc
    header = next(csv.reader([lines[start]]))
    if 'TOTAL' not in header or 'Frame #' not in header:
        raise ValueError('Missing frame or TOTAL column')
    result = []
    for line in lines[start+1:]:
        if not line.strip():
            break
        values = next(csv.reader([line]))
        if len(values) != len(header):
            raise ValueError('Malformed Delta Energy Terms row')
        value = float(values[header.index('TOTAL')])
        if not math.isfinite(value):
            raise ValueError('Non-finite binding energy')
        result.append(value)
    if not result:
        raise ValueError('No MM/GBSA frames')
    return result


def summarize_frames(values):
    n = len(values)
    if n == 0:
        raise ValueError('No frames')
    blocks = min(5, n)
    means = [statistics.mean(values[i*n//blocks:(i+1)*n//blocks]) for i in range(blocks)]
    return {'frames': n, 'mean_kcal_mol': statistics.mean(values),
            'frame_sd_kcal_mol': statistics.stdev(values) if n > 1 else None,
            'block_means_kcal_mol': means,
            'block_sem_kcal_mol': statistics.stdev(means)/math.sqrt(blocks) if blocks > 1 else None,
            'uncertainty_note': 'Contiguous block SEM is descriptive; blocks may remain correlated.'}


def combine_replicas(replica_rows):
    """Combine matched-parent differences, keeping each trajectory as one observation."""
    grouped = {}
    for number, rows in enumerate(replica_rows, 1):
        seen = set()
        for row in rows:
            case = row['id']
            if case in seen:
                raise ValueError(f'Duplicate case {case} in replica {number}')
            seen.add(case)
            key = (row['parent_id'], row['kind'])
            if case in grouped and grouped[case]['identity'] != key:
                raise ValueError(f'Case identity differs across replicates: {case}')
            item = grouped.setdefault(case, {'identity':key, 'values':{}})
            if row['status'] == 'scored' and row.get('parent_difference_kcal_mol') not in ('', None):
                value = float(row['parent_difference_kcal_mol'])
                if not math.isfinite(value):
                    raise ValueError(f'Non-finite replicate result: {case}')
                item['values'][number] = value
    result = []
    for case, item in sorted(grouped.items()):
        values = list(item['values'].values()); n = len(values)
        result.append({'id':case, 'parent_id':item['identity'][0], 'kind':item['identity'][1],
                       'n_replicates':n, 'replicate_differences_kcal_mol':item['values'],
                       'mean_difference_kcal_mol':statistics.mean(values) if n else None,
                       'sd_difference_kcal_mol':statistics.stdev(values) if n > 1 else None,
                       'complete_3_replicates':n == 3})
    return result


def prepare_trajectory(case_dir, gmx='gmx'):
    root = Path(case_dir).resolve()
    marker = root / 'production.complete.json'
    if not marker.is_file():
        raise ValueError('Production MD has not completed')
    manifest = json.loads(marker.read_text())
    if not manifest.get('hashes'):
        raise ValueError('Production completion marker has no checksums')
    for name, digest in manifest['hashes'].items():
        if not (root/name).is_file() or _file_hash(root/name) != digest:
            raise ValueError(f'Production output failed checksum: {name}')
    for name in ('production.tpr', 'production.xtc', 'topol.top', 'index.ndx'):
        if not (root / name).is_file():
            raise FileNotFoundError(root / name)
    out = root / 'trajectory_qa'; out.mkdir(exist_ok=True)
    corrected = root / 'production_cluster.xtc'
    pbc_manifest = out / 'pbc_manifest.json'
    source_hash = manifest['hashes']['production.xtc']
    if corrected.exists() and pbc_manifest.exists():
        saved = json.loads(pbc_manifest.read_text())
        if saved.get('source_sha256') != source_hash or saved.get('corrected_sha256') != _file_hash(corrected):
            raise ValueError('PBC-corrected trajectory checksum mismatch')
    else:
        temporary = root / 'production_cluster.tmp.xtc'
        temporary.unlink(missing_ok=True)
        args = [gmx, 'trjconv', '-s', root/'production.tpr', '-f', root/'production.xtc',
                '-n', root/'index.ndx', '-o', temporary, '-pbc', 'cluster', '-center']
        p = subprocess.run([str(x) for x in args], cwd=out, input='3\n3\n0\n', text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (out / 'trjconv.log').write_text(p.stdout)
        if p.returncode:
            temporary.unlink(missing_ok=True)
            raise RuntimeError('Trajectory PBC correction failed; see trjconv.log')
        temporary.replace(corrected)
        pbc_manifest.write_text(json.dumps({'source_sha256': source_hash,
                                             'corrected_sha256': _file_hash(corrected)}) + '\n')
    return corrected


def trajectory_qa(case_dir, gmx='gmx'):
    root = Path(case_dir).resolve(); corrected = prepare_trajectory(root, gmx)
    out = root / 'trajectory_qa'
    marker = out/'complete.json'
    marker.unlink(missing_ok=True)
    links = json.loads((root/'rna_links.json').read_text())
    if len(links) != 29 or any(len(pair) != 2 for pair in links):
        raise ValueError('Expected 29 RNA backbone links')
    link_selection = '; '.join(f'atomnr {a} plus atomnr {b}' for a,b in links)
    jobs = [
        ('thermodynamics', [gmx, 'energy', '-f', root/'production.edr', '-o', out/'thermodynamics.xvg'],
         'Temperature\nPressure\nDensity\nPotential\n0\n'),
        ('protein_rmsd', [gmx, 'rms', '-s', root/'production.tpr', '-f', corrected,
                          '-n', root/'index.ndx', '-o', out/'protein_rmsd.xvg', '-tu', 'ns'], '1\n1\n'),
        ('rna_rmsd', [gmx, 'rms', '-s', root/'production.tpr', '-f', corrected,
                      '-n', root/'index.ndx', '-o', out/'rna_rmsd_protein_fit.xvg', '-tu', 'ns'], '1\n2\n'),
        ('interface_rmsd', [gmx, 'rms', '-s', root/'production.tpr', '-f', corrected,
                            '-n', root/'index.ndx', '-o', out/'interface_rmsd.xvg', '-tu', 'ns'], '1\n4\n'),
        ('contacts', [gmx, 'mindist', '-s', root/'production.tpr', '-f', corrected,
                      '-n', root/'index.ndx', '-od', out/'minimum_distance.xvg',
                      '-on', out/'contacts.xvg', '-d', '0.35', '-tu', 'ns'], '1\n2\n'),
        ('rna_backbone', [gmx, 'distance', '-s', root/'production.tpr', '-f', corrected,
                          '-select',link_selection,'-oall',out/'rna_backbone_bonds.xvg',
                          '-tu','ns'], None)]
    for label, args, user_input in jobs:
        proc = subprocess.run([str(x) for x in args], cwd=out, input=user_input, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (out/f'{label}.log').write_text(proc.stdout)
        if proc.returncode:
            raise RuntimeError(f'Trajectory diagnostic {label} failed; inspect its log')
    outputs = ['thermodynamics.xvg','protein_rmsd.xvg','rna_rmsd_protein_fit.xvg',
               'interface_rmsd.xvg','minimum_distance.xvg','contacts.xvg','rna_backbone_bonds.xvg']
    for name in outputs:
        path = out/name
        data = [line for line in path.read_text().splitlines() if line and not line.startswith(('#','@'))]
        if not data:
            raise ValueError(f'Trajectory diagnostic has no frames: {name}')
        for line in data:
            values = [float(x) for x in line.split()]
            if not all(math.isfinite(x) for x in values):
                raise ValueError(f'Non-finite diagnostic in {name}')
            if name == 'rna_backbone_bonds.xvg' and (len(values) != 30 or any(x < .11 or x > .25 for x in values[1:])):
                raise ValueError('RNA backbone bond is outside the 0.11–0.25 nm screening range')
    (out/'README.txt').write_text('RMSDs use a protein fit to the start of production. '
                                  'Contact cutoff 0.35 nm; review curves and sampling across replicates. '
                                  'The interface is defined by protein–RNA heavy atoms within 0.5 nm after minimization. '
                                  'RNA O3-prime–P bonds are screened between 0.11 and 0.25 nm. '
                                  'These diagnostics do not establish convergence.\n')
    marker.write_text(json.dumps({'hashes':{name:_file_hash(out/name) for name in outputs}})+'\n')
    return corrected


def analyze_case(case_dir, startframe=101, interval=100, gmx='gmx', mmpbsa='gmx_MMPBSA'):
    root = Path(case_dir).resolve()
    corrected = prepare_trajectory(root, gmx)
    qa_marker = root/'trajectory_qa'/'complete.json'
    if not qa_marker.is_file():
        raise ValueError('Trajectory diagnostics have not completed successfully')
    qa = json.loads(qa_marker.read_text())
    if not qa.get('hashes') or any(not (root/'trajectory_qa'/name).is_file() or
                                  _file_hash(root/'trajectory_qa'/name) != digest
                                  for name,digest in qa['hashes'].items()):
        raise ValueError('Trajectory diagnostics changed or are incomplete')
    out = root / 'mmpbsa'; out.mkdir(exist_ok=True)
    settings = gb_input(startframe, interval)
    inp = out / 'mmpbsa.in'
    if inp.exists() and inp.read_text() != settings:
        raise ValueError('MM/GBSA settings changed; use a new output folder')
    inp.write_text(settings)
    args = [mmpbsa, '-O', '-i', inp, '-cs', root/'production.tpr', '-ci', root/'index.ndx',
            '-cg', '1', '2', '-ct', corrected, '-cp', root/'topol.top',
            '-o', out/'FINAL_RESULTS_MMPBSA.dat', '-eo', out/'frames.csv', '-nogui']
    proc = subprocess.run([str(x) for x in args], cwd=out, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True)
    (out / 'command.log').write_text(proc.stdout)
    if proc.returncode:
        raise RuntimeError('gmx_MMPBSA failed; see command.log')
    summary = summarize_frames(parse_delta_frames(out/'frames.csv'))
    (out/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
    return summary
