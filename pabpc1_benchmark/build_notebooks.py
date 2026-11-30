"""Generate three benchmark MD and three trajectory-scoring notebooks."""
import json,re
from pathlib import Path
from pabpc1_md.build_notebooks import _build as _base_build

def build_all(output,revision):
 if not re.fullmatch('[0-9a-f]{40}',revision):raise ValueError('Revision must be a full immutable Git commit SHA')
 output=Path(output);output.mkdir(parents=True,exist_ok=True)
 for mode in ('MD','MMGBSA'):
  for replica in (1,2,3):
   n=_build(mode,replica,revision);p=output/f'PABPC1_benchmark_{mode}_replica_{replica}.ipynb';p.write_text(json.dumps(n,indent=1,ensure_ascii=False)+'\n')

def _replace_once(text,old,new):
 if text.count(old)!=1:raise ValueError('Unexpected notebook template: '+old[:70])
 return text.replace(old,new,1)

def _build(mode,replica,revision):
 n=_base_build(mode,replica,revision);ismd=mode=='MD'
 intro=f'''# PABPC1–RNA benchmark {mode}: replica {replica}

This notebook {'simulates the unmodified benchmark complexes with GROMACS' if ismd else 'scores completed benchmark trajectories with gmx_MMPBSA'}. Your workbook and PDB ZIP are matched by their actual RNA sequences. The input check records each matched PDB file fingerprint and refuses duplicate, missing or unmatched sequences. The workbook assigns A/AU-rich, C/G-rich and all-A control labels; the all-A control is reported separately. It is a synthetic control, not an endogenous UTR.

Upload the benchmark workbook and its PDB ZIP together each time you run the input cell. To resume or score an existing run, upload the exact same two files and keep the same RUN_NAME and settings. These benchmark runs are stored in a separate Drive folder from the modification runs. {'Select a GPU runtime for MD.' if ismd else 'A CPU runtime is sufficient for scoring.'}

The defaults match the modification MD workflow: 100 ns production per complex per replica, in addition to equilibration. Eleven complexes and three replicas would mean 3,300 ns of production, plus equilibration. Start with a short pilot and inspect it before committing substantial compute. Distinct seeds start from the supplied poses and do not establish independent binding modes or convergence.

The workflow performs a preliminary CPU soft-overlap repair before solvation and GROMACS minimization. Inspect the repaired interface and diagnostics; geometry checks do not prove a correct pose. This assay-inspired model uses a PABPC1 fragment, 15-nt UTR and approximate solvent; it does not reproduce every aspect of Müller’s assay. GBn1 MM/GBSA scores are model-dependent estimates, not measured binding affinities. Review the [workflow documentation](https://github.com/JaredSia/mmgbsa_H3/blob/main/pabpc1_benchmark/README.md). The code is pinned to revision `{revision}`.
'''
 n['cells'][0]['source']=intro.splitlines(keepends=True)
 for cell in n['cells']:
  if cell['cell_type']!='code':continue
  s=''.join(cell['source'])
  if 'RUN_NAME =' in s:
   s=_replace_once(s,"RUN_NAME = 'muller_softrepair_v2'","RUN_NAME = 'benchmark_softrepair_v2'")
   s=_replace_once(s,"Path('/content/drive/MyDrive/PABPC1_RNA_MD')","Path('/content/drive/MyDrive/PABPC1_RNA_Benchmark')")
  if "repo = runtime/'repository'" in s:s=_replace_once(s,"repo = runtime/'repository'","repo = runtime/'benchmark_repository'")
  if 'files.upload()' in s:
   s=_replace_once(s,'the scoring workbook (.xlsx) and the ZIP of exactly five unmodified parent PDBs','the benchmark workbook (.xlsx) and the ZIP of matching unmodified PDBs')
   old="""from pabpc1_md.manifest import read_cases, match_inputs
cases=read_cases(os.environ['PABPC1_WORKBOOK'])
parents=match_inputs(cases,os.environ['PABPC1_PDBZIP'])
print('Input validation passed:',len(cases),'cases and',len(parents),'matching parent PDBs.',flush=True)
for case in cases:
    if case['kind']=='unmodified':print(case['gene'],'->',parents[case['id']]['member'],flush=True)"""
   new="""from pabpc1_benchmark.workflow import read_benchmark
cases,parents=read_benchmark(os.environ['PABPC1_WORKBOOK'],os.environ['PABPC1_PDBZIP'])
print('Input validation passed:',len(cases),'benchmark cases and',len(parents),'matching PDBs.',flush=True)
for case in cases:print(case['gene'],case['group'],'->',parents[case['id']]['member'],flush=True)"""
   s=_replace_once(s,old,new)
   s=_replace_once(s,'Upload the exact 30-nt parent PDBs recorded in the workbook','The workbook and PDB ZIP must contain uniquely matching 30-nt RNA sequences and the expected protein')
  if 'from pabpc1_md.batch import run_batch' in s:
   s=_replace_once(s,'from pabpc1_md.batch import run_batch','from pabpc1_benchmark.workflow import run_benchmark')
   s=_replace_once(s,'status = run_batch(','status = run_benchmark(')
  if 'from pabpc1_md.batch import analyze_batch, aggregate_replicas' in s:
   s=_replace_once(s,'from pabpc1_md.batch import analyze_batch, aggregate_replicas','from pabpc1_benchmark.workflow import analyze_benchmark, aggregate_benchmark')
   s=_replace_once(s,'results = analyze_batch(','results = analyze_benchmark(')
   s=_replace_once(s,"results = analyze_benchmark(os.environ['PABPC1_ROOT'])","results = analyze_benchmark(os.environ['PABPC1_ROOT'],os.environ['PABPC1_WORKBOOK'],os.environ['PABPC1_PDBZIP'])")
   s=_replace_once(s,'combined = aggregate_replicas(','combined = aggregate_benchmark(')
   s=_replace_once(s,'see across_replicates.csv','see benchmark_results.xlsx and benchmark_across_replicates.csv')
   s=_replace_once(s,"REPLICA_ROOT/'mmpbsa_summary.csv'","REPLICA_ROOT/'benchmark_mmpbsa_summary.csv'")
  cell['source']=s.splitlines(keepends=True)
 return n

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--revision',required=True);p.add_argument('--output',default=str(Path(__file__).parent/'notebooks'));a=p.parse_args();build_all(a.output,a.revision)
