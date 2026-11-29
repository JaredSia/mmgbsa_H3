"""Validate case selection and derive deterministic, auditable setup values."""
import hashlib
import math
import re
import zipfile
from pathlib import PurePosixPath
from openpyxl import load_workbook

KINDS = ('Um', 'Uf', 'Psi', 'm1Psi')
PROTEIN_HASH = 'c1dce627bff2d1379050b11be1b012159e7137f7ed602f58f6f1a4b89df81e68'


def _pdb_sequence(raw):
    try:
        lines = raw.decode('ascii').splitlines()
    except UnicodeDecodeError as exc:
        raise ValueError('PDB must be ASCII') from exc
    rna, protein, atom_ids, models = {}, {}, set(), 0
    for line in lines:
        if line.startswith('MODEL '):
            models += 1
        if line.startswith('HETATM'):
            raise ValueError('PDB contains unreviewed HETATM records')
        if not line.startswith('ATOM  '):
            continue
        if len(line) < 78 or line[16].strip() or line[26].strip():
            raise ValueError('Malformed PDB or alternate/insertion codes')
        chain, residue, atom = line[21], line[17:20].strip(), line[12:16].strip()
        if chain not in ('A', 'B'):
            raise ValueError('Expected RNA chain A and protein chain B')
        try:
            number = int(line[22:26]); xyz = [float(line[i:i+8]) for i in (30, 38, 46)]
        except ValueError as exc:
            raise ValueError('Invalid PDB coordinates or residue number') from exc
        if not all(math.isfinite(x) for x in xyz) or (chain, number, atom) in atom_ids:
            raise ValueError('Non-finite coordinates or duplicated PDB atom')
        atom_ids.add((chain, number, atom))
        target = rna if chain == 'A' else protein
        if number in target and target[number] != residue:
            raise ValueError('Conflicting residue names')
        target[number] = residue
    if models > 1 or list(rna) != list(range(1, 31)) or list(protein) != list(range(1, 361)):
        raise ValueError('Expected one 30-nt RNA chain A and 360-residue protein chain B')
    sequence = ''.join(rna.values())
    if len(sequence) != 30 or set(sequence) - set('ACGU'):
        raise ValueError('RNA must be canonical A/C/G/U')
    residues = ['HIS' if x == 'HIE' else x for x in protein.values()]
    if hashlib.sha256(' '.join(residues).encode()).hexdigest() != PROTEIN_HASH:
        raise ValueError('Protein sequence does not match the workbook PABPC1 model')
    return sequence


def match_inputs(cases, archive):
    parents = {c['pdb_sha256']: c for c in cases if c['kind'] == 'unmodified'}
    if len(parents) != 5:
        raise ValueError('Expected five unique parent hashes')
    matched = {}
    with zipfile.ZipFile(archive) as z:
        members = [m for m in z.infolist() if not m.is_dir() and m.filename.lower().endswith('.pdb')]
        if len({m.filename for m in members}) != len(members):
            raise ValueError('Duplicate ZIP paths')
        for member in members:
            path = PurePosixPath(member.filename)
            if path.is_absolute() or '..' in path.parts or '\\' in member.filename:
                raise ValueError('unsafe ZIP path')
            if member.file_size > 20 * 1024 * 1024:
                raise ValueError('PDB exceeds 20 MiB')
            raw = z.read(member)
            sha = hashlib.sha256(raw).hexdigest()
            if sha not in parents:
                raise ValueError(f'PDB hash has no matching workbook parent: {member.filename}')
            parent = parents[sha]
            if parent['id'] in matched or _pdb_sequence(raw) != parent['sequence']:
                raise ValueError('Duplicate or mismatched parent structure')
            matched[parent['id']] = {'member': member.filename, 'sha256': sha}
    if len(matched) != 5:
        raise ValueError('Expected five matching PDB files')
    return matched


def read_cases(workbook):
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        rows = iter(book['Scores'].values)
        headers = next(rows)
        if len(set(headers)) != len(headers):
            raise ValueError('Duplicate Scores sheet headers')
        required = {'id', 'parent_id', 'gene', 'group', 'kind', 'positions_1_to_15',
                    'positions_relative_to_tail', 'sequence', 'modified_sequence_tokens', 'pdb_sha256'}
        if not required.issubset(set(headers)):
            raise ValueError('Missing required Scores sheet columns')
        cases = []
        for values in rows:
            row = dict(zip(headers, values))
            kind, group = row['kind'], row['group']
            if not ((kind == 'unmodified' and group == 'parent') or (kind in KINDS and group == 'variant')):
                continue
            cid, pid, seq = row['id'], row['parent_id'], row['sequence']
            if not all(isinstance(x, str) and re.fullmatch(r'[A-Za-z0-9_-]+', x) for x in (cid, pid)):
                raise ValueError('Invalid sample ID')
            if not isinstance(seq, str) or len(seq) != 30 or seq[15:] != 'A' * 15 or set(seq) - set('ACGU'):
                raise ValueError(f'Invalid 30-nt sequence for {cid}')
            tokens = str(row['modified_sequence_tokens']).split('|')
            positions = [] if kind == 'unmodified' else [i + 1 for i, base in enumerate(seq[:15]) if base == 'U']
            expected = [kind if i + 1 in positions else base for i, base in enumerate(seq)]
            if not positions and kind != 'unmodified' or tokens != expected:
                raise ValueError(f'Invalid modified tokens for {cid}')
            declared = [] if row['positions_1_to_15'] is None else [int(x) for x in str(row['positions_1_to_15']).split(';')]
            relative = [] if row['positions_relative_to_tail'] is None else [int(x) for x in str(row['positions_relative_to_tail']).split(';')]
            if declared != positions or relative != [i - 16 for i in positions]:
                raise ValueError(f'Invalid position mapping for {cid}')
            sha = row['pdb_sha256']
            if not isinstance(sha, str) or not re.fullmatch('[a-f0-9]{64}', sha):
                raise ValueError(f'Invalid PDB hash for {cid}')
            cases.append({'id': cid, 'parent_id': pid, 'gene': row['gene'], 'group': group,
                          'kind': kind, 'positions': positions, 'sequence': seq, 'tokens': tokens,
                          'pdb_sha256': sha})
        if len(cases) != 25 or len({c['id'] for c in cases}) != 25:
            raise ValueError('Expected exactly 25 uniquely identified cases')
        parents = {c['id']: c for c in cases if c['kind'] == 'unmodified'}
        if len(parents) != 5:
            raise ValueError('Expected five parent cases')
        for pid, parent in parents.items():
            members = [c for c in cases if c['parent_id'] == pid]
            if parent['parent_id'] != pid or {c['kind'] for c in members} != {'unmodified', *KINDS} or len(members) != 5:
                raise ValueError(f'Incomplete matched panel for {pid}')
            if any(c['sequence'] != parent['sequence'] or c['pdb_sha256'] != parent['pdb_sha256'] for c in members):
                raise ValueError(f'Parent mismatch for {pid}')
        if any(c['parent_id'] not in parents for c in cases):
            raise ValueError('Unknown parent')
        return cases
    finally:
        book.close()


def seed_for(replica, case_id):
    if replica not in (1, 2, 3) or not isinstance(case_id, str) or not case_id:
        raise ValueError('Invalid replica or case ID')
    digest = hashlib.sha256(f'pabpc1-md-v1:{replica}:{case_id}'.encode()).digest()
    return int.from_bytes(digest[:8], 'big') % 2147483646 + 1


def counts_for_volume(volume_nm3):
    volume_nm3 = float(volume_nm3)
    if not math.isfinite(volume_nm3) or volume_nm3 <= 0:
        raise ValueError('Box volume must be positive and finite')
    # 1 M in 1 nm³ corresponds to 0.602214076 molecules; glycerol
    # target is derived from 8 mL pure glycerol per 100 mL final solution.
    targets = {'potassium_acetate': .089, 'magnesium': .00089,
               'sodium_chloride': .0017, 'glycerol': .08 * 1.261 / 92.094 * 1000}
    result = {}
    for name, molar in targets.items():
        expected = molar * volume_nm3 * 0.602214076
        count = math.floor(expected + .5)
        result[name] = {'target_mM': molar * 1000, 'expected_count': expected, 'count': count,
                        'actual_mM': count / (volume_nm3 * .602214076) * 1000}
    return result
