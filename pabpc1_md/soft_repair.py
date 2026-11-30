"""Preliminary soft-overlap repair before mixed-solvent MD preparation.

This is a geometry-repair step, not equilibration, dynamics or proof of a pose.
"""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

def check_heavy_bond_deviations(parm,xyz):
    for bond in parm.bonds:
        a,b=bond.atom1,bond.atom2
        if a.atomic_number<=1 or b.atomic_number<=1:continue
        distance=float(np.linalg.norm(xyz[a.idx]-xyz[b.idx]))
        if bond.type is None or not np.isfinite(distance) or abs(distance-bond.type.req)>.30:
            raise ValueError(f'Heavy-atom bond deviation exceeds 0.30 Å after repair: {a.idx+1}-{b.idx+1} ({distance:.2f} Å)')

def soft_repair(prmtop,inpcrd,parent_pdb,case,out_pdb,max_iterations=1500):
    if not isinstance(max_iterations,int) or max_iterations<=0:raise ValueError('Repair iterations must be a positive integer')
    import parmed
    import openmm
    from openmm import app,unit,Platform,VerletIntegrator,CustomExternalForce,CustomNonbondedForce,NonbondedForce
    from .preparation import verify_stereo
    top=app.AmberPrmtopFile(str(prmtop));crd=app.AmberInpcrdFile(str(inpcrd));atoms=list(top.topology.atoms())
    if len(list(top.topology.residues()))!=390:raise ValueError('Expected 30 RNA and 360 protein residues during repair')
    system=top.createSystem(nonbondedMethod=app.NoCutoff,constraints=app.AllBonds)
    indices=[i for i in range(system.getNumForces()) if isinstance(system.getForce(i),NonbondedForce)]
    if len(indices)!=1:raise ValueError('Expected exactly one Amber nonbonded force')
    nb=system.getForce(indices[0]);exceptions={tuple(sorted((nb.getExceptionParameters(i)[0],nb.getExceptionParameters(i)[1]))) for i in range(nb.getNumExceptions())}
    soft=CustomNonbondedForce('0.5*krep*step(0.5*(diam1+diam2)-r)*(r-0.5*(diam1+diam2))^2')
    soft.addGlobalParameter('krep',1000000.0);soft.addPerParticleParameter('diam')
    soft.setNonbondedMethod(CustomNonbondedForce.CutoffNonPeriodic);soft.setCutoffDistance(0.27)
    for atom in atoms:soft.addParticle([0.17 if atom.element.symbol=='H' else 0.27])
    for a,b in exceptions:soft.addExclusion(a,b)
    system.removeForce(indices[0]);system.addForce(soft)
    restraints=CustomExternalForce('0.5*krest*((x-x0)^2+(y-y0)^2+(z-z0)^2)');restraints.addGlobalParameter('krest',41840.0)
    for name in ('x0','y0','z0'):restraints.addPerParticleParameter(name)
    for atom in atoms:
        if 30<=atom.residue.index<390 and atom.name in ('N','CA','C','O'):
            restraints.addParticle(atom.index,crd.positions[atom.index].value_in_unit(unit.nanometer))
    system.addForce(restraints)
    sim=app.Simulation(top.topology,system,VerletIntegrator(0.002*unit.picoseconds),Platform.getPlatformByName('CPU'),{'Threads':'2'})
    sim.context.setPositions(crd.positions);sim.minimizeEnergy(maxIterations=max_iterations)
    state=sim.context.getState(getPositions=True,getEnergy=True);xyz=np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom));before=np.asarray(crd.positions.value_in_unit(unit.angstrom))
    if not np.all(np.isfinite(xyz)) or not np.isfinite(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)):raise ValueError('Non-finite repair result')
    for a,b in top.topology.bonds():
        if a.element.symbol=='H' or b.element.symbol=='H':continue
        d=float(np.linalg.norm(xyz[a.index]-xyz[b.index]))
        if not .9<=d<=2.1:raise ValueError(f'Invalid repaired heavy-atom bond {a.index+1}-{b.index+1}: {d:.2f} Å')
    for i,j in cKDTree(xyz).query_pairs(1.1):
        if (i,j) not in exceptions:raise ValueError(f'Nonbonded overlap under 1.1 Å after repair: {i+1},{j+1}')
    rna=[a.index for a in atoms if a.residue.index<30 and a.element.symbol!='H'];protein=[a.index for a in atoms if 30<=a.residue.index<390 and a.element.symbol!='H']
    if not rna or not protein:raise ValueError('Missing RNA or protein heavy atoms')
    minimum=float(cKDTree(xyz[protein]).query(xyz[rna])[0].min());displacement=float(np.sqrt(np.mean(np.sum((xyz[rna]-before[rna])**2,axis=1))))
    if minimum<2.0:raise ValueError(f'RNA–protein overlap after repair: {minimum:.2f} Å')
    if displacement>5.0:raise ValueError(f'RNA moved {displacement:.2f} Å RMS during repair')
    parm=parmed.load_file(str(prmtop),xyz=str(inpcrd));parm.coordinates=xyz
    check_heavy_bond_deviations(parm,xyz)
    original={}
    for line in Path(parent_pdb).read_text().splitlines():
        if line.startswith('ATOM  ') and line[21]=='A':
            original.setdefault(int(line[22:26]),{})[line[12:16].strip()]=[float(line[i:i+8]) for i in (30,38,46)]
    for position in case.get('positions',[]):
        res=parm.residues[position-1];modified={a.name:xyz[a.idx] for a in res.atoms}
        if position not in original:raise ValueError('Parent is missing modified residue '+str(position))
        verify_stereo(original[position],modified,case['kind'])
    for residue in parm.residues:residue.chain='E' if residue.idx<30 else 'A'
    parm.save(str(out_pdb),overwrite=True)
    return {'method':'OpenMM soft overlap repair; protein backbone restrained; all bonds constrained; CPU',
            'openmm_version':openmm.__version__,'max_iterations':max_iterations,
            'rna_protein_min_A':minimum,'rna_rms_displacement_A':displacement,
            'modified_sites_stereochemistry_checked':len(case.get('positions',[])),
            'limitation':'Geometry screen only; inspect the repaired interface and do not infer binding or convergence.'}
