"""Matched-input benchmark orchestration and absolute per-complex scoring.

This reuses the modification workflow's simulation and GBn1 analysis engines.
Benchmark labels are supplied by the workbook and are not measurements.
"""
import csv, hashlib, json, math, re, statistics, subprocess, tempfile, zipfile
from pathlib import Path, PurePosixPath
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill
from pabpc1_md import batch as core
from pabpc1_md.manifest import _pdb_sequence
from pabpc1_md.simulation import production_steps, verify_restart_identity
from pabpc1_md.analysis import analyze_case, frame_controls, gb_input

_CORE_CODE_SHA = core._code_sha
GROUPS=('A/AU','C/G','all-A control')

def _sha(path):return core._sha(path)

def benchmark_code_sha():
 root=Path(__file__).resolve().parent;h=hashlib.sha256();h.update(_CORE_CODE_SHA().encode())
 for path in sorted(p for p in root.rglob('*.py') if 'tests' not in p.parts):
  h.update(str(path.relative_to(root)).encode());h.update(path.read_bytes())
 return h.hexdigest()

def read_benchmark(workbook,archive):
 w=load_workbook(workbook,data_only=True,read_only=True)
 try:
  if 'Scores' not in w.sheetnames:raise ValueError('Workbook requires a Scores sheet')
  rows=iter(w['Scores'].values);header=next(rows,None)
  if not header or len(set(header))!=len(header) or not {'id','gene','pas','group','sequence'}<=set(header):raise ValueError('Scores sheet requires distinct id, gene, pas, group and sequence headers')
  samples=[];ids=set();sequences=set()
  for row in rows:
   if not any(v is not None for v in row):continue
   d=dict(zip(header,row));cid=d['id'];gene=d['gene'];group=d['group'];seq=d['sequence']
   if not isinstance(cid,str) or not re.fullmatch('[A-Za-z0-9_-]{1,120}',cid) or cid in ids:raise ValueError('Invalid or duplicate sample ID: '+str(cid))
   if not isinstance(gene,str) or not gene.strip() or group not in GROUPS:raise ValueError('Invalid gene or group for '+cid)
   if not isinstance(seq,str) or len(seq)!=30 or set(seq)-set('ACGU') or seq[15:]!='A'*15:raise ValueError('Expected a canonical 15-nt UTR plus A15 for '+cid)
   if group=='all-A control' and seq!='A'*30:raise ValueError('All-A control must have an A30 sequence')
   if group!='all-A control' and seq[14]=='A':raise ValueError('Non-control junction position -1 must be non-A for '+cid)
   if seq in sequences:raise ValueError('Duplicate workbook sequence cannot be matched uniquely: '+cid)
   ids.add(cid);sequences.add(seq)
   samples.append({'id':cid,'parent_id':cid,'gene':gene,'pas':str(d['pas'] or ''),'group':group,'kind':'unmodified','positions':[],'sequence':seq,'tokens':list(seq)})
  if not samples:raise ValueError('No benchmark samples in workbook')
 finally:w.close()
 byseq={c['sequence']:c for c in samples};mapping={}
 with zipfile.ZipFile(archive) as z:
  members=[m for m in z.infolist() if not m.is_dir() and m.filename.lower().endswith('.pdb') and not m.filename.startswith('__MACOSX/')]
  if not members:raise ValueError('ZIP contains no PDB files')
  if len({m.filename for m in members})!=len(members):raise ValueError('Duplicate ZIP paths')
  for m in members:
   p=PurePosixPath(m.filename)
   if p.is_absolute() or '..' in p.parts or '\\' in m.filename:raise ValueError('Unsafe ZIP path')
   if m.file_size>20*1024*1024:raise ValueError('PDB exceeds 20 MiB: '+m.filename)
   raw=z.read(m)
   try:sequence=_pdb_sequence(raw)
   except Exception as e:raise ValueError(f'Invalid PDB {m.filename}: {e}') from e
   if sequence not in byseq:raise ValueError('PDB sequence has no workbook match: '+m.filename)
   sample=byseq[sequence];cid=sample['id']
   if cid in mapping:raise ValueError('More than one PDB matches '+cid)
   digest=hashlib.sha256(raw).hexdigest();sample['pdb_sha256']=digest
   mapping[cid]={'member':m.filename,'sha256':digest}
 missing=[c['id'] for c in samples if c['id'] not in mapping]
 if missing:raise ValueError('No matching PDB for: '+', '.join(missing))
 return samples,mapping

def prepare_benchmark_run(root,workbook,pdb_zip,replica,production_ns=100,gmx='gmx',gpu=True):
 root=Path(root).resolve();root.mkdir(parents=True,exist_ok=True)
 cases,mapping=read_benchmark(workbook,pdb_zip)
 if replica not in (1,2,3):raise ValueError('Replica must be 1, 2 or 3')
 production_steps(production_ns);versions=core._versions(gmx)
 if gpu and 'CUDA' not in versions['gromacs_gpu']:raise ValueError('A CUDA-enabled GROMACS build is required for GPU production')
 config={'workflow':'unmodified-benchmark-v1','replica':replica,'production_ns':float(production_ns),'workbook_sha256':_sha(workbook),'pdb_zip_sha256':_sha(pdb_zip),'code_sha256':benchmark_code_sha(),'temperature_K':310.15,'gpu_required':gpu,'initial_geometry_repair':'OpenMM CPU soft overlap, backbone restraints, all bonds constrained, up to 1500 iterations','software_versions':versions}
 digest=hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest();metadata=root/'run.json'
 if metadata.exists():
  previous=json.loads(metadata.read_text());verify_restart_identity(previous['fingerprint'],digest)
  if previous.get('cases')!=cases or previous.get('input_mapping')!=mapping:raise ValueError('Saved benchmark case metadata differs from the verified inputs')
 else:core._atomic_json(metadata,{'fingerprint':digest,**config,'cases':cases,'input_mapping':mapping})
 return cases,mapping

def run_benchmark(root,workbook,pdb_zip,replica,production_ns=100,gmx='gmx',gpu=True,max_hours=3):
 old=core.prepare_run
 try:
  core.prepare_run=prepare_benchmark_run
  return core.run_batch(root,workbook,pdb_zip,replica,production_ns,gmx,gpu,max_hours)
 finally:core.prepare_run=old

def summarize_group_rows(rows):
 out={}
 for group in GROUPS:
  subset=[r for r in rows if r['group']==group];values=[]
  for r in subset:
   if r['status']=='scored':
    v=float(r['mean_kcal_mol'])
    if not math.isfinite(v):raise ValueError('Nonfinite group score')
    values.append(v)
  out[group]={'n_total':len(subset),'n_scored':len(values),'mean_kcal_mol':statistics.mean(values) if values else None,'median_kcal_mol':statistics.median(values) if values else None}
 return out

def analyze_benchmark(root,workbook,pdb_zip,gmx='gmx',mmpbsa='gmx_MMPBSA'):
 root=Path(root).resolve();meta=json.loads((root/'run.json').read_text())
 if meta.get('workflow')!='unmodified-benchmark-v1' or benchmark_code_sha()!=meta['code_sha256']:raise ValueError('Benchmark code or run type differs from the simulation')
 if _sha(workbook)!=meta.get('workbook_sha256') or _sha(pdb_zip)!=meta.get('pdb_zip_sha256'):raise ValueError('Scoring inputs differ from the benchmark MD run')
 cases,mapping=read_benchmark(workbook,pdb_zip)
 if meta.get('cases')!=cases or meta.get('input_mapping')!=mapping:raise ValueError('Saved benchmark case metadata differs from the verified inputs')
 start,interval=frame_controls(meta['production_ns']);version=subprocess.run([mmpbsa,'--version'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,check=True).stdout.strip()
 protocol={'gb_input':gb_input(start,interval),'mmpbsa_version':version,'analysis_versions':core._versions(gmx),'code_sha256':benchmark_code_sha()};protocol_path=root/'mmpbsa_protocol.json'
 if protocol_path.exists() and json.loads(protocol_path.read_text())!=protocol:raise ValueError('Scoring protocol differs from existing results')
 if not protocol_path.exists():core._atomic_json(protocol_path,protocol)
 if not (root/'run_status.json').is_file():raise ValueError('MD run status is missing')
 statuses={r['id']:r['status'] for r in json.loads((root/'run_status.json').read_text())};reports=[]
 for case in cases:
  try:
   if statuses.get(case['id'])!='complete':raise ValueError('MD case is not marked complete including diagnostics')
   result=analyze_case(root/'cases'/case['id']/'prepared',start,interval,gmx,mmpbsa);reports.append({**case,'status':'scored',**result,'detail':''})
  except Exception as e:
   reports.append({**case,'status':'failed','detail':str(e)});print('FAILED',case['id'],str(e),flush=True)
 fields=['id','gene','pas','group','sequence','pdb_sha256','status','frames','mean_kcal_mol','frame_sd_kcal_mol','block_sem_kcal_mol','detail']
 _write_csv(root/'benchmark_mmpbsa_summary.csv',fields,reports)
 groups=summarize_group_rows(reports);_write_csv(root/'benchmark_group_summary.csv',['group','n_total','n_scored','mean_kcal_mol','median_kcal_mol'],[{'group':g,**v} for g,v in groups.items()])
 return reports

def _write_csv(path,fields,rows):
 path=Path(path)
 with tempfile.NamedTemporaryFile('w',newline='',dir=path.parent,prefix='.benchmark_',suffix='.tmp',delete=False) as f:
  temporary=Path(f.name);writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
 temporary.replace(path)

def combine_benchmark_replicas(replicas):
 grouped={}
 for number,rows in enumerate(replicas,1):
  seen=set()
  for r in rows:
   cid=r['id'];identity=(r['gene'],r['group'])
   if cid in seen:raise ValueError('Duplicate case ID in replica '+str(number))
   seen.add(cid);item=grouped.setdefault(cid,{'identity':identity,'values':{}})
   if item['identity']!=identity:raise ValueError('Case identity differs across replicas: '+cid)
   if r['status']=='scored':
    value=float(r['mean_kcal_mol'])
    if not math.isfinite(value):raise ValueError('Nonfinite replica score')
    item['values'][number]=value
 result=[]
 for cid,item in sorted(grouped.items()):
  values=list(item['values'].values());n=len(values)
  result.append({'id':cid,'gene':item['identity'][0],'group':item['identity'][1],'n_replicates':n,'replica_1':item['values'].get(1),'replica_2':item['values'].get(2),'replica_3':item['values'].get(3),'mean_score_kcal_mol':statistics.mean(values) if n else None,'sd_across_replicates_kcal_mol':statistics.stdev(values) if n>1 else None,'complete_3_replicates':n==3})
 return result

def aggregate_benchmark(run_dir):
 run_dir=Path(run_dir).resolve();replicas=[];reference=None;protocol_reference=None;group_rows=[]
 for number in (1,2,3):
  root=run_dir/f'replica_{number}'
  if not (root/'run.json').exists() or not (root/'benchmark_mmpbsa_summary.csv').exists():replicas.append([]);continue
  meta=json.loads((root/'run.json').read_text())
  if meta.get('replica')!=number or meta.get('workflow')!='unmodified-benchmark-v1':raise ValueError('Replica folder or workflow metadata mismatch')
  identity=tuple(json.dumps(meta[x],sort_keys=True) for x in ('production_ns','workbook_sha256','pdb_zip_sha256','code_sha256','software_versions','gpu_required'))
  if reference is not None and identity!=reference:raise ValueError('Replica inputs or protocols do not match')
  reference=identity;protocol_path=root/'mmpbsa_protocol.json'
  if not protocol_path.is_file():raise ValueError('Missing scoring protocol provenance')
  protocol=json.loads(protocol_path.read_text())
  if protocol_reference is not None and protocol!=protocol_reference:raise ValueError('Replica scoring protocols do not match')
  protocol_reference=protocol
  with (root/'benchmark_mmpbsa_summary.csv').open(newline='') as f:rows=list(csv.DictReader(f))
  replicas.append(rows)
  for group,summary in summarize_group_rows(rows).items():group_rows.append({'replica':number,'group':group,**summary})
 combined=combine_benchmark_replicas(replicas)
 fields=['id','gene','group','n_replicates','replica_1','replica_2','replica_3','mean_score_kcal_mol','sd_across_replicates_kcal_mol','complete_3_replicates']
 _write_csv(run_dir/'benchmark_across_replicates.csv',fields,combined)
 _write_csv(run_dir/'benchmark_groups_by_replica.csv',['replica','group','n_total','n_scored','mean_kcal_mol','median_kcal_mol'],group_rows)
 wb=Workbook();ws=wb.active;ws.title='Across replicas';ws.append(fields)
 for r in combined:ws.append([r.get(f) for f in fields])
 ws=wb.create_sheet('Groups by replica');keys=['replica','group','n_total','n_scored','mean_kcal_mol','median_kcal_mol'];ws.append(keys)
 for r in group_rows:ws.append([r.get(f) for f in keys])
 ws=wb.create_sheet('Notes');ws.append(['Item','Explanation'])
 for x in [('Scores','GBn1 single-trajectory estimates in kcal/mol; no conformational entropy; not measured affinity.'),('Groups','Workbook-assigned groups; group summaries are descriptive and are not tests of statistical significance.'),('Control','The all-A RNA is reported separately.'),('Replicas','Replicates start from the same input pose; three seeds do not prove independent binding modes or convergence.'),('Sampling','Inspect trajectory diagnostics, frame stability, replica agreement and the solvent model before interpretation.')]:ws.append(x)
 for ws in wb:
  ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
  for c in ws[1]:c.font=Font(bold=True,color='FFFFFF');c.fill=PatternFill('solid',fgColor='173650')
  for col in ws.columns:ws.column_dimensions[col[0].column_letter].width=26 if ws.title!='Notes' else 65
 wb.save(run_dir/'benchmark_results.xlsx')
 return combined
