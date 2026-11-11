"""Bounded check of the three aligned clock words after one reflection.

This does not test all phases, alignments, compressed descriptions, or
lengths. Losing these words is not a complexity or nonintegrability result.
"""

from pathlib import Path
import hashlib
import json

from native_reflection import NativeReflection, D, W
from scalar_counter import _advance


def run():
    length, stop = 120, 2040
    reflection = NativeReflection(length)
    state = list(reflection.initial().materialize())
    patterns = (D, W, (5, 5, 5, 5, 0, 4))
    rows = []
    visits, peak = 0, max(state)
    for time in range(stop+1):
        assert state[-1] == 0
        if time == 6*length:
            assert tuple(state) == reflection.endpoint().materialize()
        if time >= 6*length and time % 120 == 0:
            blocks = [tuple(state[i:i+6]) for i in range(4, length+4, 6)]
            best = (0, 0, 0)
            for phase, pattern in enumerate(patterns):
                start = 0
                while start < len(blocks):
                    if blocks[start] != pattern:
                        start += 1
                        continue
                    end = start+1
                    while end < len(blocks) and blocks[end] == pattern:
                        end += 1
                    if end-start > best[0]:
                        best = (end-start, start, phase)
                    start = end
            rows.append({'time': time, 'longest_run_blocks': best[0],
                         'run_start_block': best[1] if best[0] else None,
                         'pattern_index': best[2] if best[0] else None,
                         'state_sha256': hashlib.sha256(bytes(state)).hexdigest()})
        if time == stop:
            break
        visits += state[-1]
        _advance(state)
        peak = max(peak, max(state))
    assert rows[0]['longest_run_blocks'] == 19
    assert rows[-1]['longest_run_blocks'] == 0
    result = {'delay_length': length, 'width': reflection.width, 'patterns': patterns,
              'tested_block_starts': list(range(4, length+4, 6)), 'samples': rows,
              'terminal_one_visits': visits, 'maximum_observed_occupancy': peak,
              'scalar_sweeps': stop, 'scalar_gates': stop*(len(state)-1),
              'scope': 'One bounded aligned-clock diagnostic; no general closure obstruction'}
    sources = ('native_reflection.py', 'native_reflection_continuation.py',
               'native_delay_line.py', 'scalar_counter.py')
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in sources}
    Path('results/native-reflection-continuation.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    result = run()
    print([(row['time'], row['longest_run_blocks']) for row in result['samples']])
