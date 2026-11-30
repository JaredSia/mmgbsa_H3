"""Generate the six thin Colab entry points for an immutable core commit."""
import json
import re
from pathlib import Path


def _cell(kind, source):
    cell = {'cell_type':kind, 'metadata':{}, 'source':source.splitlines(keepends=True)}
    if kind == 'code':
        cell.update({'execution_count':None, 'outputs':[]})
    return cell


def build_all(output, revision):
    if not re.fullmatch('[0-9a-f]{40}', revision):
        raise ValueError('Revision must be a full immutable Git commit SHA')
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    for mode in ('MD','MMGBSA'):
        for replica in (1,2,3):
            notebook = _build(mode, replica, revision)
            path = output/f'PABPC1_{mode}_replica_{replica}.ipynb'
            path.write_text(json.dumps(notebook, indent=1, ensure_ascii=False)+'\n')


def _build(mode, replica, revision):
    is_md = mode == 'MD'
    introduction = f'''# PABPC1–RNA {mode}: replica {replica}

This notebook {'simulates all 25 cases with GROMACS' if is_md else 'scores completed production trajectories with gmx_MMPBSA'}. Each replicate is independent and has a separate Drive directory. Read the [workflow documentation](https://github.com/JaredSia/mmgbsa_H3/blob/main/pabpc1_md/README.md) first. The simulation and analysis code itself stays pinned to revision `{revision}`.

Run all cells in order. {'Select a GPU runtime before starting.' if is_md else 'A CPU runtime is sufficient.'} Upload the scoring workbook and the five-parent PDB ZIP every time you run the input cell. To resume or score an existing run, upload the exact same workbook and ZIP used to start it; the notebook checks their fingerprints and keeps earlier files untouched. The default 100 ns per sample is exploratory and the complete 75-trajectory project requires substantial time and storage. Colab can disconnect. No case should be run simultaneously in two runtimes with the same replica ID.

The workflow includes a preliminary CPU soft-overlap repair before solvation and GROMACS minimization. It records the repaired coordinates, interface movement and checks; a repaired pose still requires review. This is an assay-inspired model; it does not recreate all of Müller’s buffer or establish convergence, binding pose, Kd, or measured affinity. See the README for the actual parameters and validation limits.
'''
    config = f'''from pathlib import Path
import os, re, json, subprocess, sys, hashlib, tarfile, urllib.request
from google.colab import drive
drive.mount('/content/drive')

REPLICA = {replica}
RUN_NAME = 'muller_softrepair_v2'  # Use the same name in all six notebooks; old runs remain separate.
PRODUCTION_NS = 100  # Set before starting a new run; the default is per case, per replicate.
MAX_HOURS_PER_STAGE = 3.0  # The current case pauses safely at its checkpoint.
CORE_REVISION = '{revision}'
NEED_GPU = {str(is_md)}
if not re.fullmatch(r'[A-Za-z0-9_-]{{1,60}}', RUN_NAME):
    raise ValueError('RUN_NAME may use only letters, numbers, underscores and hyphens')
PROJECT = Path('/content/drive/MyDrive/PABPC1_RNA_MD')
INPUTS = PROJECT/'inputs'
RUN = PROJECT/'runs'/RUN_NAME
REPLICA_ROOT = RUN/f'replica_{{REPLICA}}'
INPUTS.mkdir(parents=True, exist_ok=True)
RUN.mkdir(parents=True, exist_ok=True)
print('Replica folder:', REPLICA_ROOT)
'''
    install = '''# Install pinned entry-point versions into separate AmberTools and GROMACS environments.
# First setup downloads a large toolchain and may take several minutes.
runtime = Path('/content/pabpc1_md_runtime'); runtime.mkdir(parents=True, exist_ok=True)
repo = runtime/'repository'
if not repo.exists():
    subprocess.run(['git','clone','--quiet','https://github.com/JaredSia/mmgbsa_H3.git',str(repo)],check=True)
subprocess.run(['git','-C',str(repo),'checkout','--quiet','--detach',CORE_REVISION],check=True)
observed = subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
if observed != CORE_REVISION:
    raise RuntimeError('Unexpected repository revision')
if NEED_GPU:
    subprocess.run(['nvidia-smi','-L'],check=True)

mamba = runtime/'bin'/'micromamba'
if not mamba.exists():
    mamba.parent.mkdir(parents=True,exist_ok=True)
    archive = runtime/'micromamba.tar.bz2'
    urllib.request.urlretrieve('https://micro.mamba.pm/api/micromamba/linux-64/2.10.0',archive)
    if hashlib.sha256(archive.read_bytes()).hexdigest() != '9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b':
        raise ValueError('micromamba archive failed its SHA-256 check')
    with tarfile.open(archive,'r:bz2') as bundle:
        member = bundle.extractfile('bin/micromamba')
        if member is None: raise RuntimeError('micromamba binary missing')
        mamba.write_bytes(member.read())
    mamba.chmod(0o755)
amber = runtime/'amber'; gmxenv = runtime/('gmx_cuda' if NEED_GPU else 'gmx_cpu')
install_env = dict(os.environ, MAMBA_ROOT_PREFIX=str(runtime/'mamba_root'),
                   CONDA_PKGS_DIRS=str(runtime/'packages'), XDG_CACHE_HOME=str(runtime/'cache'))
for target in (amber,gmxenv): (target/'conda-meta').mkdir(parents=True,exist_ok=True)
if not (amber/'install_complete_v2').exists():
    subprocess.run([str(mamba),'install','-y','-p',str(amber),'-c','conda-forge',
                    'python=3.11','ambertools=26','openmm=8.2.0','parmed=4.3','scipy','openpyxl','pip'],
                   env=install_env,check=True)
    subprocess.run([str(amber/'bin/python'),'-m','pip','install',
                    'gmx-MMPBSA==1.7.1','numpy==1.26.4'],env=install_env,check=True)
    (amber/'install_complete_v2').write_text('ok')
if not (gmxenv/'install_complete_v1').exists():
    package = 'gromacs=2024.4=nompi_cuda*' if NEED_GPU else 'gromacs=2024.4=nompi_h5f56185_100'
    subprocess.run([str(mamba),'install','-y','-p',str(gmxenv),'-c','conda-forge',package],
                   env=install_env,check=True)
    (gmxenv/'install_complete_v1').write_text('ok')
worker_env = dict(os.environ)
worker_env['PATH'] = str(amber/'bin')+os.pathsep+str(gmxenv/'bin')+os.pathsep+worker_env.get('PATH','')
worker_env['AMBERHOME'] = str(amber)
worker_env['PYTHONPATH'] = str(repo)
worker_env['XDG_CACHE_HOME'] = str(runtime/'cache')
worker_env.update(PABPC1_ROOT=str(REPLICA_ROOT),PABPC1_RUN=str(RUN),
                  PABPC1_REPLICA=str(REPLICA),PABPC1_NS=str(PRODUCTION_NS),
                  PABPC1_MAX_HOURS=str(MAX_HOURS_PER_STAGE))
version = subprocess.run([str(gmxenv/'bin/gmx'),'--version'],env=worker_env,
                         stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,check=True).stdout
print(version)
if NEED_GPU and not re.search(r'GPU support:\\s+CUDA',version):
    raise RuntimeError('Installed GROMACS is not CUDA-enabled; choose a GPU runtime and restart')
print('Environment ready; source revision:', observed)
'''
    cells = [_cell('markdown',introduction),_cell('markdown','## 1. Drive and settings\n'),
             _cell('code',config),_cell('markdown','## 2. Install the toolchain and checked source\n'),_cell('code',install)]
    upload = '''from google.colab import files
from pathlib import Path
import hashlib, json, os, subprocess, tempfile

print('Upload BOTH the scoring workbook (.xlsx) and the ZIP of exactly five unmodified parent PDBs.')
uploaded = files.upload()
spreadsheets = [(n,b) for n,b in uploaded.items() if n.lower().endswith('.xlsx')]
archives = [(n,b) for n,b in uploaded.items() if n.lower().endswith('.zip')]
if len(uploaded) != 2 or len(spreadsheets) != 1 or len(archives) != 1:
    raise ValueError('Select exactly one .xlsx workbook and one .zip archive together; no earlier input was reused.')

def store_upload(content, suffix):
    digest = hashlib.sha256(content).hexdigest()
    folder = INPUTS/'uploaded_by_sha256'
    folder.mkdir(parents=True,exist_ok=True)
    dest = folder/(digest+suffix)
    if dest.exists():
        if hashlib.sha256(dest.read_bytes()).hexdigest() != digest:
            raise ValueError('Existing content-addressed file failed its checksum: '+str(dest))
    else:
        tmp = None
        try:
            with tempfile.NamedTemporaryFile(dir=folder, prefix='.upload_', delete=False) as out:
                tmp = Path(out.name); out.write(content); out.flush(); os.fsync(out.fileno())
            os.replace(tmp,dest)
        finally:
            if tmp is not None and tmp.exists(): tmp.unlink()
    return dest, digest

workbook, workbook_sha = store_upload(spreadsheets[0][1], '.xlsx')
pdb_zip, zip_sha = store_upload(archives[0][1], '.zip')
run_metadata = REPLICA_ROOT/'run.json'
if not NEED_GPU and not run_metadata.is_file():
    raise FileNotFoundError('No MD run found for this RUN_NAME and replica. Complete the matching MD run first.')
if run_metadata.is_file():
    previous = json.loads(run_metadata.read_text())
    if previous.get('workbook_sha256') != workbook_sha or previous.get('pdb_zip_sha256') != zip_sha:
        raise ValueError('These files differ from this existing MD run. To resume or score, upload the exact original workbook and ZIP; for a new MD run choose a new RUN_NAME.')

input_env = dict(worker_env, PABPC1_WORKBOOK=str(workbook), PABPC1_PDBZIP=str(pdb_zip))
check_program = r"""
import os
from pabpc1_md.manifest import read_cases, match_inputs
cases=read_cases(os.environ['PABPC1_WORKBOOK'])
parents=match_inputs(cases,os.environ['PABPC1_PDBZIP'])
print('Input validation passed:',len(cases),'cases and',len(parents),'matching parent PDBs.',flush=True)
for case in cases:
    if case['kind']=='unmodified':print(case['gene'],'->',parents[case['id']]['member'],flush=True)
"""
result = subprocess.run([str(amber/'bin/python'),'-u','-c',check_program],env=input_env,
                        stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
print(result.stdout)
if result.returncode:
    raise ValueError('Input validation failed. Upload the exact 30-nt parent PDBs recorded in the workbook; inspect the error above.')
worker_env.update(PABPC1_WORKBOOK=str(workbook),PABPC1_PDBZIP=str(pdb_zip))
print('Fresh uploads selected. Workbook SHA-256:',workbook_sha,'ZIP SHA-256:',zip_sha)
'''
    cells += [_cell('markdown','## 3. Upload and validate fresh inputs\n'),_cell('code',upload)]
    if is_md:
        execute = '''# The batch records completed, interrupted and failed cases on Drive.
program = r"""
import os
from pabpc1_md.batch import run_batch
status = run_batch(os.environ['PABPC1_ROOT'],os.environ['PABPC1_WORKBOOK'],
    os.environ['PABPC1_PDBZIP'],int(os.environ['PABPC1_REPLICA']),
    float(os.environ['PABPC1_NS']),gpu=True,max_hours=float(os.environ['PABPC1_MAX_HOURS']))
print('Batch status:',status,flush=True)
"""
subprocess.run([str(amber/'bin/python'),'-u','-c',program],env=worker_env,check=True)
print('Inspect run_status.json and the individual case logs in', REPLICA_ROOT)
'''
        cells += [_cell('markdown','## 4. Run or resume every sample\n'),_cell('code',execute)]
    else:
        execute = '''# Score only verified completed production trajectories in this replica.
if not (REPLICA_ROOT/'run.json').exists():
    raise FileNotFoundError('No MD run found for this RUN_NAME and replica')
program = r"""
import os
from pabpc1_md.batch import analyze_batch, aggregate_replicas
results = analyze_batch(os.environ['PABPC1_ROOT'])
print('Cases scored:',sum(r['status']=='scored' for r in results),'of',len(results),flush=True)
combined = aggregate_replicas(os.environ['PABPC1_RUN'])
print('Across-replicate results:',len(combined),'cases; see across_replicates.csv',flush=True)
"""
subprocess.run([str(amber/'bin/python'),'-u','-c',program],env=worker_env,check=True)
print('Results:',REPLICA_ROOT/'mmpbsa_summary.csv')
'''
        cells += [_cell('markdown','## 4. Score all completed samples\n'),_cell('code',execute)]
    cells.append(_cell('markdown','Review failures, diagnostics, solvent composition and replicate agreement before interpreting any result. The included screening is not proof of a correct binding pose or converged affinity.\n'))
    return {'cells':cells,'metadata':{'colab':{'provenance':[]},
            'kernelspec':{'display_name':'Python 3','name':'python3'},
            'language_info':{'name':'python'}},'nbformat':4,'nbformat_minor':0}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--revision',required=True)
    parser.add_argument('--output',default=str(Path(__file__).parent/'notebooks'))
    args = parser.parse_args()
    build_all(args.output,args.revision)
