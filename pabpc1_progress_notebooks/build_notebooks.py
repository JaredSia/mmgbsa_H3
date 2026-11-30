"""Build fresh MD and MM/GBSA entry points with live MD stage progress."""
import inspect
import json
import re
from pathlib import Path
from pabpc1_md.build_notebooks import _build, _cell
from pabpc1_resilient_notebooks.driver import run_until_pause


def build_all(output, revision):
    if not re.fullmatch('[0-9a-f]{40}', revision):
        raise ValueError('Revision must be a full immutable Git commit SHA')
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    worker = '''import os
from pabpc1_md.batch import run_batch
\n''' + inspect.getsource(run_until_pause) + '''
\ndef run_one():
    return run_batch(os.environ['PABPC1_ROOT'], os.environ['PABPC1_WORKBOOK'],
        os.environ['PABPC1_PDBZIP'], int(os.environ['PABPC1_REPLICA']),
        float(os.environ['PABPC1_NS']), gpu=True,
        max_hours=float(os.environ['PABPC1_MAX_HOURS']))
\nstatus = run_until_pause(run_one, int(os.environ['PABPC1_MAX_BATCH_CALLS']))
print('Final batch status:', status, flush=True)
'''
    for mode in ('MD','MMGBSA'):
        for replica in (1,2,3):
            doc = _build(mode, replica, revision)
            for cell in doc['cells']:
                if cell['cell_type'] != 'code':continue
                text = ''.join(cell['source'])
                text = text.replace("RUN_NAME = 'muller_nptfix_v4'", "RUN_NAME = 'muller_progress_v6'")
                cell['source'] = text.splitlines(keepends=True)
            explanation = ('\n\nThis version uses the new `muller_progress_v6` run folder. '
                           'All matching MD and scoring replicas must use the same run name and inputs. '
                           'MD prints case and stage progress and periodic GROMACS step updates while available; '
                           'percentages describe the current stage, not the entire batch. '
                           'Colab sessions can stop; rerun the matching MD notebook with the same files '
                           'and settings to resume. Never run the same replica in two runtimes. '
                           'Inspect failures and scientific diagnostics; neither progress nor completion proves convergence.\n')
            doc['cells'][0]['source'] += explanation.splitlines(keepends=True)
            if mode == 'MD':
                execute = '''# Continue scheduled checkpoint pauses; stop after a batch reports any case failure.
MAX_BATCH_CALLS = 4  # Each pass can last hours. Rerun this cell if more passes are needed.
program = ''' + repr(worker) + '''
env = dict(worker_env, PABPC1_MAX_BATCH_CALLS=str(MAX_BATCH_CALLS))
subprocess.run([str(amber/'bin/python'),'-u','-c',program],env=env,check=True)
print('Inspect run_status.json and case logs in', REPLICA_ROOT)
'''
                matches = [i for i,c in enumerate(doc['cells']) if c['cell_type']=='code' and
                           'from pabpc1_md.batch import run_batch' in ''.join(c['source'])]
                if len(matches) != 1:raise RuntimeError('Expected one MD execution cell')
                doc['cells'][matches[0]] = _cell('code',execute)
            p = output/f'PABPC1_progress_{mode}_replica_{replica}.ipynb'
            p.write_text(json.dumps(doc,indent=1,ensure_ascii=False)+'\n')


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--revision',required=True)
    parser.add_argument('--output',default=str(Path(__file__).parent/'notebooks'))
    args=parser.parse_args()
    build_all(args.output,args.revision)
