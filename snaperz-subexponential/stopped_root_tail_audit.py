"""Charged audit of the stopped root-tail reduction and canonical entrances."""

import hashlib
import json
from pathlib import Path

from mass_prefix import partial_sweep
from queue_arrival_obstruction import queue_run
from snaperz import states
from stopped_root_tail import (
    erase_step, first_event_from_terminal_oracle, longest_terminal_run,
    pack, replay_stopped_to_root, unpack,
)


def compare(prefix, extra=1):
    start = pack(prefix, len(prefix) + extra)
    erasure = queue_run(prefix)
    stopped = replay_stopped_to_root(start)
    assert erasure['status'] == 'complete' and stopped['status'] == 'root'
    assert stopped['events'] == erasure['departures']
    assert stopped['absorption_time'] == erasure['elapsed_ticks']
    assert stopped['gates'] == erasure['work']['local_gates'] + stopped['sweeps']
    return dict(start=start, prefix=prefix, erasure=erasure, stopped=stopped)


def oracle_control(prefix):
    work = dict(sweeps=0, gates=0)

    def literal_oracle(start, horizon):
        current = start
        for _ in range(horizon):
            if current[0] == len(current):
                break
            work['gates'] += max(i for i, value in enumerate(current) if value)
            current = partial_sweep(current)
            work['sweeps'] += 1
        return current[-1]

    result = first_event_from_terminal_oracle(prefix, literal_oracle)
    reference = queue_run(prefix)
    assert reference['status'] == 'complete'
    assert result['first_event'] == reference['departures'][0]
    assert result['oracle_calls'] <= 2 * len(prefix) + 1
    return dict(prefix=prefix, query_reduction=result, literal_oracle_work=work,
                erasure_reference=reference,
                scope='The literal oracle pays for every represented sweep until its root; no fast power routine is supplied.')


def main():
    local = dict(max_prefix_width=9, prefixes=0, cases=0, source_sweeps=0,
                 stopped_sweeps=0, gate_evaluations=0)
    for m in range(local['max_prefix_width'] + 1):
        for prefix in states(m):
            local['prefixes'] += 1
            following = erase_step(prefix)
            local['source_sweeps'] += int(m > 0)
            local['gate_evaluations'] += max(m - 1, 0)
            for extra in (1, 2, 5):
                start = pack(prefix, m + extra)
                assert unpack(start) == prefix
                assert partial_sweep(start) == pack(following, m + extra)
                local['cases'] += 1
                local['stopped_sweeps'] += 1
                local['gate_evaluations'] += m

    small = dict(max_prefix_width=8, inputs=0, erodible=0, nonerodible=0,
                 classification_sweeps=0, classification_gates=0,
                 stopped_sweeps=0, stopped_gates=0)
    for m in range(1, small['max_prefix_width'] + 1):
        for prefix in states(m):
            reference = queue_run(prefix, detect_cycle=True)
            small['inputs'] += 1
            small['classification_sweeps'] += reference['work']['sweep_ticks']
            small['classification_gates'] += reference['work']['local_gates']
            if reference['status'] == 'complete':
                small['erodible'] += 1
                stopped = replay_stopped_to_root(pack(prefix, m + 1))
                assert stopped['events'] == reference['departures']
                assert stopped['gates'] == reference['work']['local_gates'] + stopped['sweeps']
                small['stopped_sweeps'] += stopped['sweeps']
                small['stopped_gates'] += stopped['gates']
            else:
                assert reference['status'] == 'silent_cycle'
                small['nonerodible'] += 1

    canonical = []
    for n in (17, 35, 69):
        discovery = longest_terminal_run(n)
        assert discovery['status'] == 'returned'
        comparison = compare(discovery['source'][:-1])
        assert comparison['start'] == discovery['source']
        assert comparison['stopped']['first_event'] == discovery['longest_run']
        canonical.append(dict(discovery=discovery, comparison=comparison))

    ones = [dict(outer_width=n, comparison=compare((1,) * (n - 1)))
            for n in (33, 65)]
    oracles = [oracle_control((1,) * m) for m in (1, 4, 8, 16)]
    here = Path(__file__).resolve().parent
    sources = ('stopped_root_tail.py', 'stopped_root_tail_audit.py',
               'test_stopped_root_tail.py', 'stopped-root-basin.md',
               'mass_prefix.py', 'queue_arrival_obstruction.py',
               'snaperz.py', 'scalar_counter.py', 'stopped_embedding.py')
    result = dict(
        scope='Exact root-basin representation and oracle reduction. All implemented power queries and controls remain literal.',
        local_identity=local, small_root_basin_checks=small,
        canonical_section_controls=canonical, canonical_ones_controls=ones,
        terminal_oracle_controls=oracles,
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest()
                       for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
