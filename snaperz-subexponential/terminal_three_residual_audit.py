"""Capped literal continuation of the witness's explicitly isolated residuals."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from erasure_block_transforms import BLOCKS, TAIL_BLOCK, TAIL_PREFIX
from scalar_counter import _advance
from terminal_three_barrier import sharp_witnesses


def step(current, work):
    work['sweeps'] += 1
    work['gates'] += len(current) - 1
    _advance(current)


def erase(source, cap, work):
    current, events, elapsed = list(source), [], 0
    while current and elapsed < cap:
        step(current, work)
        elapsed += 1
        if current[-1]:
            current.pop()
            events.append((elapsed, len(current)))
    return dict(status='complete' if not current else 'sweep_cap', elapsed=elapsed,
                endpoint=tuple(current), deletions=events)


def power(source, time, work):
    current = list(source)
    for _ in range(time):
        step(current, work)
    return tuple(current)


def orbit(source, cap, work):
    current, visits, first = list(source), 0, None
    root_time = None
    for elapsed in range(1, cap + 1):
        step(current, work)
        visits += current[-1]
        if current[-1] and first is None:
            first = elapsed
        if current[0] == len(current):
            root_time = elapsed
        if tuple(current) == tuple(source):
            return dict(period=elapsed, terminal_visits=visits, first_terminal=first,
                        root_time=root_time)
    raise RuntimeError('ordinary reference orbit cap exhausted')


def audit():
    erasure_work, ordinary_work, construction = Counter(), Counter(), Counter()
    prefix_clock = erase(TAIL_PREFIX, 300000, erasure_work)
    tail_clock = erase(TAIL_BLOCK, 10000, erasure_work)
    assert prefix_clock['status'] == tail_clock['status'] == 'complete'
    assert prefix_clock['elapsed'] == 237197 and tail_clock['elapsed'] == 2555
    assert prefix_clock['deletions'][0][0] == 227259
    assert prefix_clock['deletions'][11] == (227294, 24)
    at_twelve = erase(TAIL_PREFIX, 227294, erasure_work)['endpoint']
    assert at_twelve == power(BLOCKS[-1], 4, ordinary_work)

    merged = erase(TAIL_PREFIX + TAIL_BLOCK, 2555, erasure_work)['endpoint']
    assert merged == power(TAIL_PREFIX, 2555, ordinary_work)
    residual = erase(TAIL_BLOCK * 2, 6324, erasure_work)['endpoint']
    assert residual == erase(TAIL_BLOCK * 3, 6324, erasure_work)['endpoint']
    assert len(residual) == 36
    phase = power(TAIL_PREFIX, 6324, ordinary_work)
    common = phase + residual
    for copies in (2, 3):
        assert erase(TAIL_PREFIX + TAIL_BLOCK * copies, 6324, erasure_work)['endpoint'] == common
    quiet_control = erase(residual, 1000000, erasure_work)
    assert quiet_control['status'] == 'sweep_cap' and not quiet_control['deletions']

    prefix32 = TAIL_PREFIX[:32]
    assert sum(prefix32) == 32 and TAIL_PREFIX[32:] == (2, 2, 0, 0)
    smaller_orbit = orbit(prefix32, 500000, ordinary_work)
    assert smaller_orbit == dict(period=409369, terminal_visits=2980,
                                 first_terminal=227250, root_time=None)
    silent_orbit = orbit(TAIL_PREFIX[32:], 10, ordinary_work)
    assert silent_orbit['period'] == 3 and silent_orbit['terminal_visits'] == 0
    tail_orbit = orbit(TAIL_BLOCK, 100000, ordinary_work)
    assert tail_orbit['period'] == 36592 and tail_orbit['root_time'] is None
    canonical36 = orbit((36,) + (0,) * 35, 100000, ordinary_work)
    assert canonical36['period'] == 37586 < prefix_clock['deletions'][0][0]

    controls = []
    for n, source in enumerate(sharp_witnesses(286, construction), 1):
        if n in (95, 190):
            result = erase(source, 250000, erasure_work)
            assert result['status'] == 'complete' and result['elapsed'] == n + 247185
            controls.append(dict(width=n, **result))
        if n in (191, 286):
            result = erase(source, n + 16312, erasure_work)
            assert result['endpoint'] == common
            controls.append(dict(width=n, **result))

    return dict(status='verified', prefix_clock=prefix_clock, tail_clock=tail_clock,
                prefix_after_twelve_deletions=at_twelve, one_tail_merge_time=2555,
                two_three_tail_merge_time=6324, tail_residual=residual,
                common_72_cell_residual=common, tail_residual_quiet_control=quiet_control,
                prefix32_orbit=smaller_orbit, silent_four_cell_orbit=silent_orbit,
                tail_orbit=tail_orbit, canonical36_orbit=canonical36,
                literal_witness_controls=controls, erasure_work=dict(erasure_work),
                ordinary_work=dict(ordinary_work), construction_work=dict(construction),
                limitations=['residual clocks were computed literally, not accelerated',
                             'a million quiet steps do not prove a silent cycle',
                             'the 72-cell residual clock is not computed',
                             'noncanonical at its own width does not exclude a canonical auxiliary entrance',
                             'no such canonical entrance is established here',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result = audit()
    here = Path(__file__).resolve().parent
    files = ('terminal_three_residual_audit.py', 'test_terminal_three_residual.py',
             'erasure_block_transforms.py', 'terminal_three_barrier.py', 'scalar_counter.py',
             'results/terminal-three-erasure.json')
    result['sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in files}
    (here / 'results/terminal-three-residual.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'erasure_work', 'ordinary_work',
                                                  'construction_work')}, indent=2))
