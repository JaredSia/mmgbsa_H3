import unittest
from types import SimpleNamespace
from pabpc1_md.preparation import solvent_counts, verify_charge, verify_stereo
from pabpc1_md.preparation import solvation_leap_setup,verify_reloaded_solute


class PreparationTests(unittest.TestCase):
    def test_solvation_uses_repaired_coordinates_not_original_input(self):
        lines=['source leaprc.protein.ff14SB','loadoff X05.lib',
               'complex = loadpdb input.pdb','saveamberparm complex dry.prmtop dry.inpcrd','quit']
        result=solvation_leap_setup(lines,'soft_repair.pdb')
        self.assertIn('complex = loadpdb soft_repair.pdb',result)
        self.assertNotIn('complex = loadpdb input.pdb',result)
        self.assertTrue(any('addPdbAtomMap' in line for line in result))
        self.assertLess(next(i for i,line in enumerate(result) if 'addPdbAtomMap' in line),result.index('complex = loadpdb soft_repair.pdb'))

    def test_solvation_refuses_missing_or_multiple_complex_loads(self):
        with self.assertRaises(ValueError):solvation_leap_setup(['source leaprc.water.tip3p'],'soft_repair.pdb')
        with self.assertRaises(ValueError):solvation_leap_setup(['complex = loadpdb input.pdb','complex = loadpdb other.pdb'],'soft_repair.pdb')

    def test_reloaded_solute_parameter_and_bond_changes_are_rejected(self):
        def structure(extra=False):
            residues=[SimpleNamespace(idx=i,name='A') for i in range(391 if extra else 390)]
            atoms=[SimpleNamespace(idx=i,residue=r,name='C',atomic_number=6,type='ca',charge=0.,mass=12.) for i,r in enumerate(residues)]
            bond=SimpleNamespace(atom1=atoms[0],atom2=atoms[1],type=SimpleNamespace(req=1.4,k=469.))
            return SimpleNamespace(residues=residues,atoms=atoms,bonds=[bond])
        dry=structure();solv=structure(True);verify_reloaded_solute(dry,solv)
        solv.atoms[1].charge=0.1
        with self.assertRaisesRegex(ValueError,'Solute atom changed'):verify_reloaded_solute(dry,solv)
        solv.atoms[1].charge=0.;solv.bonds[0].type.k=10.
        with self.assertRaisesRegex(ValueError,'Solute bonds'):verify_reloaded_solute(dry,solv)
    def test_salt_neutrality_accounts_for_magnesium_acetate(self):
        values = solvent_counts(2000)
        self.assertEqual(values['acetate'], values['potassium'] + 2 * values['magnesium'])
        self.assertEqual(values['sodium'], values['chloride'])
        self.assertEqual(values['magnesium'], 1)
        self.assertGreater(values['glycerol'], 1000)

    def test_charge_check_rejects_non_neutral_solvent(self):
        verify_charge(0.0001)
        with self.assertRaises(ValueError):
            verify_charge(0.1)

    def test_inverted_modified_base_attachment_is_rejected(self):
        parent = {"C1'":(0,0,0), "O4'":(1,0,0), "C2'":(0,1,0),
                  'N1':(0,0,1), "C3'":(0,1,1), "O2'":(1,1,0)}
        same = dict(parent); same['C5'] = same['N1']
        verify_stereo(parent, same, 'Psi')
        same['C5'] = (0,0,-1)
        with self.assertRaises(ValueError):
            verify_stereo(parent, same, 'Psi')
