import sys
import tempfile
import unittest
from pathlib import Path
from openpyxl import load_workbook, Workbook

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pabpc1_md.manifest import read_cases, seed_for, counts_for_volume, match_inputs
import hashlib
import zipfile

PROTEIN = ('ASLYVGDLHPDVTEAMLYEKFSPAGPILSIRVCRDMITRRSLGYAYVNFQQPADAERALDTMNFDVIKGKPVRIMWSQRDPSLRKSGVGN'
           'IFIKNLDKSIDNKALYDTFSAFGNILSCKVVCDENGSKGYGFVHFETQEAAERAIEKMNGMLLNDRKVFVGRFKSRKEREAELGARAKEF'
           'TNVYIKNFGEDMDDERLKDLFGKFGPALSVKVMTDESGKSKGFGFVSFERHEDAQKAVDEMNGKELNGKQIYVGRAQKKVERQTELKRK'
           'FEQMKQDRITRYQGVNLYVKNLDDGIDDERLRKEFSPFGTITSAKVMMEGGRSKGFGFVCFSSPEEATKAVTEMNGRIVATKPLYVALAQR')
THREE = dict(zip('ACDEFGHIKLMNPQRSTVWY',
                 'ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split()))


def synthetic_pdb(sequence):
    lines = []
    for chain, residues, atom in [('A', list(sequence), 'P'), ('B', [THREE[x] for x in PROTEIN], 'CA')]:
        for number, residue in enumerate(residues, 1):
            serial = len(lines)+1
            lines.append(f'ATOM  {serial:5d} {atom:<4} {residue:>3} {chain}{number:4d}    '
                         f'{1.0:8.3f}{2.0:8.3f}{3.0:8.3f}{1.0:6.2f}{0.0:6.2f}          '
                         f'{atom[0]:>2}  \n')
    return ''.join(lines).encode()

def make_workbook(path):
    wb = Workbook()
    sheet = wb.active
    sheet.title = 'Scores'
    sheet.append(['id', 'parent_id', 'gene', 'group', 'kind', 'positions_1_to_15',
                  'positions_relative_to_tail', 'sequence', 'modified_sequence_tokens', 'pdb_sha256'])
    for idx in range(5):
        pid = f'parent_{idx}'
        sequence = 'U' * (idx + 1) + 'A' * (13 - idx) + 'G' + 'A' * 15
        sha = hashlib.sha256(pid.encode()).hexdigest()
        sheet.append([pid, pid, 'gene', 'parent', 'unmodified', None, None, sequence, '|'.join(sequence), sha])
        for kind in ('Um', 'Uf', 'Psi', 'm1Psi'):
            positions = [i+1 for i, letter in enumerate(sequence[:15]) if letter == 'U']
            tokens = [kind if i+1 in positions else letter for i, letter in enumerate(sequence)]
            sheet.append([pid + '_' + kind, pid, 'gene', 'variant', kind,
                          ';'.join(map(str, positions)), ';'.join(str(i-16) for i in positions),
                          sequence, '|'.join(tokens), sha])
        sheet.append([pid+'_m6A', pid, 'gene', 'variant', 'm6A', '1', '-15', sequence, '|'.join(sequence), sha])
    wb.save(path)


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.workbook = Path(self.tmp.name) / 'scores.xlsx'
        make_workbook(self.workbook)

    def test_workbook_cases_are_parents_and_u_only(self):
        cases = read_cases(self.workbook)
        self.assertEqual(len(cases), 25)
        self.assertEqual(len({c['id'] for c in cases}), 25)
        self.assertEqual(sum(c['kind'] == 'unmodified' for c in cases), 5)
        for case in cases:
            tokens = case['tokens']
            self.assertEqual(tokens[15:], ['A'] * 15)
            self.assertIn(case['kind'], {'unmodified', 'Um', 'Uf', 'Psi', 'm1Psi'})
            if case['kind'] != 'unmodified':
                self.assertEqual(case['positions'], [i + 1 for i, base in enumerate(case['sequence'][:15]) if base == 'U'])

    def test_modified_tail_rejected(self):
        workbook = load_workbook(self.workbook)
        sheet = workbook['Scores']
        for row in range(2, sheet.max_row + 1):
            if sheet.cell(row, 5).value == 'Um':
                tokens = sheet.cell(row, 9).value.split('|')
                tokens[15] = 'Um'
                sheet.cell(row, 9).value = '|'.join(tokens)
                break
        with tempfile.TemporaryDirectory() as tmp:
            name = Path(tmp) / 'corrupt.xlsx'
            workbook.save(name)
            with self.assertRaises(ValueError):
                read_cases(name)

    def test_seeds_are_deterministic_and_distinct(self):
        self.assertEqual(seed_for(1, 'sample'), seed_for(1, 'sample'))
        self.assertNotEqual(seed_for(1, 'sample'), seed_for(2, 'sample'))
        self.assertNotEqual(seed_for(1, 'sample'), seed_for(1, 'other'))

    def test_molar_counts_and_zero_magnesium_are_visible(self):
        values = counts_for_volume(500.0)
        self.assertEqual(values['magnesium']['count'], 0)
        self.assertAlmostEqual(values['magnesium']['expected_count'], .268, places=3)
        self.assertAlmostEqual(counts_for_volume(2000.0)['magnesium']['actual_mM'], .830, places=3)
        with self.assertRaises(ValueError):
            counts_for_volume(0)

    def test_match_archive_rejects_wrong_parent_content_hash(self):
        cases = read_cases(self.workbook)
        with tempfile.TemporaryDirectory() as tmp:
            name = Path(tmp) / 'structures.zip'
            with zipfile.ZipFile(name, 'w') as archive:
                for case in cases:
                    if case['kind'] == 'unmodified':
                        archive.writestr(case['id'] + '.pdb', b'ATOM wrong')
            with self.assertRaisesRegex(ValueError, 'hash|matching'):
                match_inputs(cases, name)

    def test_match_archive_rejects_duplicate_or_unsafe_paths(self):
        cases = read_cases(self.workbook)
        with tempfile.TemporaryDirectory() as tmp:
            name = Path(tmp) / 'structures.zip'
            with zipfile.ZipFile(name, 'w') as archive:
                archive.writestr('../evil.pdb', b'ATOM wrong')
            with self.assertRaisesRegex(ValueError, 'unsafe'):
                match_inputs(cases, name)

    def test_matching_exact_five_valid_parent_hashes(self):
        cases = read_cases(self.workbook)
        with tempfile.TemporaryDirectory() as tmp:
            name = Path(tmp) / 'structures.zip'
            with zipfile.ZipFile(name, 'w') as archive:
                for case in cases:
                    if case['kind'] != 'unmodified':
                        continue
                    raw = synthetic_pdb(case['sequence'])
                    digest = hashlib.sha256(raw).hexdigest()
                    for sibling in cases:
                        if sibling['parent_id'] == case['id']:
                            sibling['pdb_sha256'] = digest
                    archive.writestr(case['id']+'.pdb', raw)
            matching = match_inputs(cases, name)
            self.assertEqual(len(matching), 5)


if __name__ == '__main__':
    unittest.main()
