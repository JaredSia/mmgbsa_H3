"""Build modified 30-nt variants from the exact canonical parent PDB."""
from pathlib import Path
from collections import Counter
import subprocess
import parmed
from .prep import build_direct,_library_copy
from .manifest import KINDS
MOD_BASE = {name: "U" for name in KINDS}

SUGAR={"P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'"}

def build_variant(pdb,sequence,libdir,moddir,output,modifications):
 output=Path(output);libdir=Path(libdir)
 mods={int(m['position']):m['kind'] for m in modifications}
 if len(mods)!=len(modifications) or any(i<1 or i>15 or k not in MOD_BASE or sequence[i-1]!=MOD_BASE[k] for i,k in mods.items()):raise ValueError('Invalid modification site, chemistry or parent base')
 if len(set(mods.values()))>1:raise ValueError('Only one chemistry per variant is supported')
 result=build_direct(pdb,sequence,libdir,moddir,output)
 if not mods:return result
 kind=next(iter(mods.values()));sources={'X10':libdir/'library_tests'/kind/'ZAA.lib'}
 if 1 in mods:sources['X15']=libdir/'library_tests'/(kind+'5')/'ZAA.lib'
 allowed={}
 for tag,path in sources.items():
  if not path.is_file():raise FileNotFoundError('Missing modification library '+str(path))
  _library_copy(path,output/(tag+'.lib'),tag)
  fragment=parmed.load_file(str(path.parent/'tmp.opt.mol2'))
  allowed[tag]={a.name for a in fragment.atoms if a.atomic_number!=1}
 parent_input=(output/'input.pdb').read_text().splitlines(keepends=True);variant=[]
 for line in parent_input:
  if line.startswith('ATOM') and line[21]=='A':
   n=int(line[22:26]);atom=line[12:16].strip()
   if n in mods:
    tag='X15' if n==1 else 'X10'
    if kind in ('Psi','m1Psi') and atom not in SUGAR:continue
    if atom not in allowed[tag]:continue
    line=line[:17]+tag+line[20:]
  variant.append(line)
 (output/'input.pdb').write_text(''.join(variant))
 lines=(output/'leap.in').read_text().splitlines();i=next(i for i,x in enumerate(lines) if x.startswith('complex = loadpdb'))
 lines[i:i]=['loadoff '+tag+'.lib' for tag in sources];(output/'leap.in').write_text('\n'.join(lines)+'\n')
 for name in ('dry.prmtop','dry.inpcrd'):(output/name).unlink(missing_ok=True)
 run=subprocess.run(['tleap','-f','leap.in'],cwd=output,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
 (output/'leap.log').write_text(run.stdout)
 if run.returncode or 'FATAL:' in run.stdout or 'Fatal Error' in run.stdout:raise RuntimeError('Modified tleap failed; inspect leap.log')
 p=parmed.load_file(str(output/'dry.prmtop'),xyz=str(output/'dry.inpcrd'))
 if len(p.residues)!=390:raise ValueError('Unexpected residue count')
 expected=['X15' if i==1 and i in mods else 'X10' if i in mods else 'X05' if i==1 else 'X03' if i==30 else sequence[i-1] for i in range(1,31)]
 if [r.name for r in p.residues[:30]]!=expected:raise ValueError('Modified topology residue order mismatch')
 for pos in mods:
  tag='X15' if pos==1 else 'X10';actual={a.name for a in p.residues[pos-1].atoms if a.atomic_number!=1}
  if actual!=allowed[tag]:raise ValueError('Modified residue heavy-atom mismatch at '+str(pos))
 # Every unchanged source heavy atom must survive; missing modified atoms are built by tleap.
 source=Counter()
 for line in variant:
  if not line.startswith('ATOM  '):continue
  chain=line[21];num=int(line[22:26]);idx=num-1 if chain=='A' else 30+num-1
  source[(idx,line[12:16].strip())]+=1
 topology=Counter((a.residue.idx,a.name) for a in p.atoms if a.atomic_number!=1)
 if source-topology:raise ValueError('Input heavy atoms were lost from modified topology')
 if any(idx+1 not in mods for idx,name in (topology-source).elements()):raise ValueError('Unexpected heavy atoms rebuilt outside modified residues')
 charge=sum(a.charge for a in p.atoms)
 if abs(charge-round(charge))>0.001:raise ValueError('Non-integral modified complex charge')
 return {'atoms':len(p.atoms),'residues':len(p.residues),'charge':charge,'chemistry':kind,'modified_positions':sorted(mods),'modeled_atoms_note':'tleap builds atoms missing from canonical parent; geometry must be reviewed'}
