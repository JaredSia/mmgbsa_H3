import unittest
from types import SimpleNamespace
import numpy as np
from pabpc1_md.soft_repair import soft_repair,check_heavy_bond_deviations

class SoftRepairTests(unittest.TestCase):
 def test_rejects_distorted_aromatic_bond(self):
  a=SimpleNamespace(idx=0,atomic_number=6);b=SimpleNamespace(idx=1,atomic_number=6)
  parm=SimpleNamespace(bonds=[SimpleNamespace(atom1=a,atom2=b,type=SimpleNamespace(req=1.4))])
  check_heavy_bond_deviations(parm,np.array([[0.,0.,0.],[1.4,0.,0.]]))
  with self.assertRaisesRegex(ValueError,'bond deviation'):check_heavy_bond_deviations(parm,np.array([[0.,0.,0.],[2.57,0.,0.]]))
 def test_rejects_nonpositive_iteration_limit_before_loading_system(self):
  with self.assertRaisesRegex(ValueError,'iterations'):
   soft_repair('missing.prmtop','missing.inpcrd','missing.pdb',{'positions':[]},'out.pdb',max_iterations=0)

if __name__=='__main__':unittest.main()
