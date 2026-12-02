"""Build isolated GROMACS 2025.4 MD and scoring notebooks."""
import json
import re
import tempfile
from pathlib import Path
from pabpc1_progress_notebooks.build_notebooks import build_all as build_base


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError('Expected exactly one notebook fragment: '+old)
    return source.replace(old, new)


def build_all(output,revision):
    if not re.fullmatch('[0-9a-f]{40}', revision):
        raise ValueError('Revision must be a full immutable Git commit SHA')
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        build_base(Path(tmp),revision)
        for path in sorted(Path(tmp).glob('*.ipynb')):
            doc=json.loads(path.read_text())
            for cell in doc['cells']:
                source=''.join(cell['source'])
                source=source.replace('muller_progress_v6','muller_gpu2025_v7')
                if cell['cell_type']=='code' and "repo = runtime/'repository'" in source:
                    source=replace_once(source,"repo = runtime/'repository'","repo = runtime/'repository_2025_4'")
                    source=replace_once(source,"gmxenv = runtime/('gmx_cuda' if NEED_GPU else 'gmx_cpu')",
                        "gmxenv = runtime/('gmx_cuda_2025_4' if NEED_GPU else 'gmx_cpu_2025_4')")
                    source=replace_once(source,"'gromacs=2024.4=nompi_cuda*' if NEED_GPU else 'gromacs=2024.4=nompi_h5f56185_100'",
                        "'gromacs=2025.4=nompi_cuda_h39c90b0_0' if NEED_GPU else 'gromacs=2025.4=nompi_h26635d9_100'")
                    anchor="print('Environment ready; source revision:', observed)"
                    addition='''if NEED_GPU:
    print('Checking this runtime can execute a GROMACS CUDA kernel before starting any case...', flush=True)
    check_program = "import os; from pabpc1_md.gpu_preflight import check_gpu; check_gpu('gmx', os.environ, scratch_parent='/content')"
    subprocess.run([str(amber/'bin/python'),'-u','-c',check_program],env=worker_env,check=True)
print('Environment ready; source revision:', observed)'''
                    source=replace_once(source,anchor,addition)
                cell['source']=source.splitlines(keepends=True)
            intro=('\n\n**GPU compatibility candidate.** This separate version uses GROMACS 2025.4 '
                   'with CUDA 12.9 for MD and the same GROMACS version on CPU for scoring. '
                   'It runs a disposable zero-step GPU preflight before the MD batch. '
                   'This creates a new run and cannot automatically resume the older 2024.4 run. '
                   'Its GPU build has not yet been tested on your allocated Colab hardware. '
                   'A full download can be about 2 GB; allow additional disk space for installation.\n')
            doc['cells'][0]['source']+=intro.splitlines(keepends=True)
            name=path.name.replace('PABPC1_progress_', 'PABPC1_gpu2025_')
            (output/name).write_text(json.dumps(doc,indent=1,ensure_ascii=False)+'\n')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--revision',required=True)
    parser.add_argument('--output',default=str(Path(__file__).parent/'notebooks'))
    args=parser.parse_args();build_all(args.output,args.revision)
