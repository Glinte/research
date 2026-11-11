"""Complete paid controls and independent replay of the largest skipped block."""

import hashlib
import json
from pathlib import Path

from quiet_suffix_counter import QuietSuffixCounter
from scalar_counter import streaming_count
from snaperz import sweep


def control(n):
    constructor = QuietSuffixCounter(quiet_width=8, prefix_budget=200000, query_budget=4096)
    result = constructor.count(n, iteration_budget=1000000)
    reference = streaming_count(n)
    assert result['status'] == 'exact' and reference['status'] == 'verified'
    assert all(result[k] == reference[k] for k in ('period', 'epsilon', 'pulses'))
    assert result['period'] == result['literal_sweeps'] + result['skipped_sweeps']
    construction = result['work']['prefix_sweeps']
    assert all(block.steps <= construction for block in constructor.cache.values())
    assert result['period'] <= (construction + 1) * result['iterations']
    certificate = result['largest_jump_certificate']
    replay_steps = 0
    if certificate:
        current = tuple(certificate['source'])
        root = (n,) + (0,) * (n - 1)
        for _ in range(certificate['steps']):
            assert current[-1] == 0 and current != root
            current = sweep(current)
            replay_steps += 1
        assert current == tuple(certificate['endpoint']) and current != root
    return dict(counter=result, independent_reference=reference,
                direct_parity_counter_gate_baseline=result['period'] * (n - 1),
                largest_jump_replay_sweeps=replay_steps,
                largest_jump_replay_gates=replay_steps * (n - 1))


def canonical_order_reuse():
    n, phases = 30, (1867, 2813)
    current, examples = (n,) + (0,) * (n - 1), {}
    for t in range(phases[-1] + 1):
        if t in phases:
            examples[t] = current
        if t != phases[-1]:
            current = sweep(current)
    a, b = (examples[t] for t in phases)
    assert a[:18] == b[:18]
    assert a[18:24] == b[24:] and a[24:] == b[18:24]
    constructor = QuietSuffixCounter(quiet_width=8)
    # Verify this explicitly supplied cut. The complete counter's longest-
    # suffix heuristic can choose a different, less useful cut here.
    first = constructor.safe_prefix(a[:18])
    first_endpoint = first.endpoint + constructor.advance_suffix((a[18:24], a[24:]), first.steps)
    before = constructor.work['prefix_sweeps']
    second = constructor.safe_prefix(b[:18])
    second_endpoint = second.endpoint + constructor.advance_suffix((b[18:24], b[24:]), second.steps)
    assert first.steps == second.steps == 33
    assert constructor.work['prefix_sweeps'] == before
    x, y = a, b
    for t in range(34):
        assert sorted(x) == sorted(y)
        if t == 33:
            assert x == first_endpoint and y == second_endpoint
        x, y = sweep(x), sweep(y)
    assert sorted(x) != sorted(y)
    return dict(width=n, phases=phases, sources=(a, b), prefix_width=18,
                quiet_block_widths=(6, 6), safe_duration=33,
                split_selection='explicit supplied cut at coordinate 18; not selected by the default heuristic',
                first_prefix_construction_sweeps=before, second_prefix_construction_sweeps=0,
                root_discovery_sweeps=phases[-1], root_discovery_gates=phases[-1] * (n - 1),
                history_and_endpoint_replay_sweeps=68,
                history_and_endpoint_replay_gates=68 * (n - 1),
                constructor_work=constructor.work)


def main():
    here = Path(__file__).resolve().parent
    result = dict(
        scope='Exact temporal transformation; literal-prefix constructor is not subexponential when the period is exponential.',
        controls=[control(n) for n in (16, 21, 24, 30, 31, 35, 50)],
        canonical_order_reuse=canonical_order_reuse(),
        parameters=dict(quiet_width=8, prefix_budget=200000, query_budget=4096,
                        iteration_budget=1000000),
    )
    sources = ('quiet_suffix_counter.py', 'quiet_suffix_audit.py', 'test_quiet_suffix_counter.py',
               'quiet-suffix-excursions.md', 'snaperz.py', 'scalar_counter.py')
    result['source_sha256'] = {name: hashlib.sha256((here / name).read_bytes()).hexdigest()
                               for name in sources}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
