"""Direct 30-nt input adapter: same Amber/modXNA terminal libraries as notebook."""
from pathlib import Path
import subprocess,os
from collections import Counter
import parmed

def _library_copy(src,dst,new):
    text=Path(src).read_text()
    if 'ZAA' not in text:raise ValueError('Unexpected modXNA library naming.')
    Path(dst).write_text(text.replace('ZAA',new))

def build_direct(pdb_path, sequence, libdir, modxna_dir, output):
    if len(sequence)!=30 or sequence[-15:]!='A'*15 or set(sequence)-set('ACGU'):
        raise ValueError('Expected an unmodified 30-nt RNA: 15-nt UTR + A15.')
    output=Path(output);output.mkdir(parents=True,exist_ok=True);libdir=Path(libdir)
    sources={'X03':libdir/'cap_tests/A3/ZAA.lib',
             'X05':libdir/('cap_tests/'+sequence[0]+'5/ZAA.lib')}
    allowed={}
    for tag,path in sources.items():
        if not path.is_file():raise FileNotFoundError(str(path))
        _library_copy(path,output/(tag+'.lib'),tag)
        fragment=parmed.load_file(str(path.parent/'tmp.opt.mol2'))
        allowed[tag]={a.name for a in fragment.atoms if a.atomic_number!=1}
    lines=Path(pdb_path).read_text().splitlines(keepends=True)
    residues=[];protein=[];rna=[];observed=set()
    for line in lines:
        if not line.startswith('ATOM'):continue
        chain=line[21:22];elem=line[76:78].strip().upper()
        if elem in ('H','D'):continue
        if chain=='A':
            num=int(line[22:26]);res=line[17:20].strip();atom=line[12:16].strip()
            if num not in observed:residues.append((num,res));observed.add(num)
            if num<1 or num>30:raise ValueError('Unexpected RNA residue number '+str(num))
            if num==1 and atom in ('P','OP1','OP2'):continue
            tag='X05' if num==1 else ('X03' if num==30 else None)
            if tag:
                if atom not in allowed[tag]:raise ValueError(f'Unexpected terminal RNA heavy atom {atom} at residue {num}')
                line=line[:17]+tag+line[20:]
            rna.append(line)
        elif chain=='B':
            if line[17:20].strip() in ('HIS','HIE'):line=line[:17]+'HIE'+line[20:]
            protein.append(line)
        else:raise ValueError('Unexpected atom-containing chain '+repr(chain))
    if [x[0] for x in residues]!=list(range(1,31)) or ''.join(x[1] for x in residues)!=sequence:
        raise ValueError('PDB RNA residues do not match workbook sequence/numbering.')
    protein_ids={(line[22:26],line[26:27]) for line in protein}
    if len(protein_ids)!=360:raise ValueError('Expected 360 protein residues.')
    (output/'input.pdb').write_text(''.join(rna)+'TER\n'+''.join(protein)+'TER\nEND\n')
    leap=['source leaprc.protein.ff14SB','source leaprc.RNA.OL3','source leaprc.gaff',
          f'loadamberparams {Path(modxna_dir)/"dat/frcmod.modxna"}',
          'loadoff X03.lib','loadoff X05.lib','set default PBRadii bondi',
          'complex = loadpdb input.pdb','saveamberparm complex dry.prmtop dry.inpcrd','quit']
    (output/'leap.in').write_text('\n'.join(leap)+'\n')
    r=subprocess.run(['tleap','-f','leap.in'],cwd=output,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    (output/'leap.log').write_text(r.stdout)
    top=output/'dry.prmtop';crd=output/'dry.inpcrd'
    if r.returncode or not top.is_file() or not crd.is_file() or 'FATAL:' in r.stdout or 'Fatal Error' in r.stdout:
        raise RuntimeError('tleap failed; inspect '+str(output/'leap.log'))
    p=parmed.load_file(str(top),xyz=str(crd))
    # Do not let tleap silently rebuild missing heavy atoms from templates.
    source_heavy=Counter()
    for line in (output/'input.pdb').read_text().splitlines():
        if not line.startswith('ATOM  '):continue
        chain=line[21];num=int(line[22:26]);idx=(num-1 if chain=='A' else 30+num-1)
        source_heavy[(idx,line[12:16].strip())]+=1
    topology_heavy=Counter((a.residue.idx,a.name) for a in p.atoms if a.atomic_number!=1)
    if source_heavy!=topology_heavy:
        missing=list((topology_heavy-source_heavy).elements())[:8]
        extra=list((source_heavy-topology_heavy).elements())[:8]
        raise ValueError(f'Input heavy atom mismatch: missing {missing}; extra {extra}')
    if len(p.residues)!=390:raise ValueError('Topology should have 30 RNA + 360 protein residues, got '+str(len(p.residues)))
    expected=['X05',*list(sequence[1:-1]),'X03']
    if [r.name for r in p.residues[:30]]!=expected:
        raise ValueError('Prepared RNA residue order does not match the input sequence.')
    charge=sum(a.charge for a in p.atoms)
    if abs(charge-round(charge))>0.001:raise ValueError('Nonintegral complex charge: '+str(charge))
    return {'atoms':len(p.atoms),'residues':len(p.residues),'charge':charge}
