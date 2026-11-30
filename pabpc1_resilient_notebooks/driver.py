"""Repeat checkpoint-limited batches without changing the pinned MD core."""


def run_until_pause(run, max_calls=4):
    if not isinstance(max_calls, int) or not 1 <= max_calls <= 25:
        raise ValueError('max_calls must be an integer from 1 to 25')
    for attempt in range(1, max_calls + 1):
        print(f'\nBatch pass {attempt}/{max_calls}', flush=True)
        result = run()
        if not isinstance(result, list) or not result:
            raise ValueError('The MD batch returned an empty or invalid status')
        allowed = {'complete', 'failed', 'interrupted', 'not_started'}
        if any(not isinstance(x, dict) or x.get('status') not in allowed for x in result):
            raise ValueError('The MD batch returned an invalid case status')
        counts = {key: sum(x['status'] == key for x in result) for key in sorted(allowed)}
        print('Batch counts:', counts, flush=True)
        failed = [x for x in result if x['status'] == 'failed']
        if failed:
            for item in failed:
                print('FAILED:', item.get('id'), item.get('detail'), flush=True)
            print('Stopped for inspection. Completed work and checkpoints remain on Drive.', flush=True)
            return result
        if all(x['status'] == 'complete' for x in result):
            print('All cases completed MD and trajectory diagnostics.', flush=True)
            return result
        if not any(x['status'] == 'interrupted' for x in result):
            raise ValueError('Batch ended without completion or a resumable interruption')
        if attempt < max_calls:
            print('A time-limited stage paused; resuming from its checkpoint.', flush=True)
        else:
            print('Pass limit reached; rerun this cell to continue from checkpoints.', flush=True)
    return result
