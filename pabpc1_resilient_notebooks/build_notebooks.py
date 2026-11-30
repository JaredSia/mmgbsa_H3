"""Build a resumable notebook using the exact v4 MD/scoring core."""
import inspect
import json
from pathlib import Path
from pabpc1_md.build_notebooks import _build, _cell
from .driver import run_until_pause

CORE_REVISION = '9a217ccae0b82ec269b00caa9a36472d970262c2'


def build_all(output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    function = inspect.getsource(run_until_pause)
    worker = '''import os
from pabpc1_md.batch import run_batch
\n''' + function + '''
\ndef run_one():
    return run_batch(os.environ['PABPC1_ROOT'], os.environ['PABPC1_WORKBOOK'],
        os.environ['PABPC1_PDBZIP'], int(os.environ['PABPC1_REPLICA']),
        float(os.environ['PABPC1_NS']), gpu=True,
        max_hours=float(os.environ['PABPC1_MAX_HOURS']))
\nstatus = run_until_pause(run_one, int(os.environ['PABPC1_MAX_BATCH_CALLS']))
print('Final batch status:', status, flush=True)
'''
    for replica in (1,2,3):
        doc = _build('MD', replica, CORE_REVISION)
        explanation = ('\n\nThis continuation notebook uses the same pinned core and default '
                       '`muller_nptfix_v4` run name as the existing MD and scoring notebooks. '
                       'It automatically continues a checkpoint-limited batch up to four passes '
                       'per cell execution, and stops after a batch reports a failure. The underlying '
                       'batch can continue to another case after one case fails. If Colab disconnects, '
                       'rerun with the same files and settings. Never run one replica in two runtimes. '
                       'It cannot guarantee Colab availability, validate the pose, or turn an interrupted case into a completed one.\n')
        doc['cells'][0]['source'] += explanation.splitlines(keepends=True)
        execute = '''# Continue scheduled checkpoint pauses; stop for any recorded error.
MAX_BATCH_CALLS = 4  # Each pass can last several hours; rerun if more are needed.
program = ''' + repr(worker) + '''
env = dict(worker_env, PABPC1_MAX_BATCH_CALLS=str(MAX_BATCH_CALLS))
subprocess.run([str(amber/'bin/python'),'-u','-c',program],env=env,check=True)
print('Inspect run_status.json and case logs in', REPLICA_ROOT)
'''
        matches = [i for i,c in enumerate(doc['cells']) if c['cell_type']=='code' and
                   'from pabpc1_md.batch import run_batch' in ''.join(c['source'])]
        if len(matches) != 1:
            raise RuntimeError('Expected one MD batch cell')
        doc['cells'][matches[0]] = _cell('code',execute)
        p = output / f'PABPC1_MD_continuation_replica_{replica}.ipynb'
        p.write_text(json.dumps(doc,indent=1,ensure_ascii=False)+'\n')


if __name__ == '__main__':
    build_all(Path(__file__).parent/'notebooks')
