"""Charged checks of the arbitrary-prefix timer and its canonical coverage."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from bounded_four_wave import wave_state
from bounded_three import shield_block
from inverse_defect_timer import (evaluate, normalize, pair_run_clock,
                                  pair_run_return, recognize, source)
from scalar_counter import _advance
from snaperz import states, sweep


def digest(state):
    return sha256(repr(state).encode()).hexdigest()


def inverse_flux(state, work):
    """Independent simultaneous conservation rule, using only old occupancies."""
    flux = [0] + [state[i] * (state[i + 1] == 0) - (state[i] > 0)
                  for i in range(len(state) - 1)] + [0]
    work['inverse_sweeps'] += 1
    work['flux_edges'] += max(len(state) - 1, 0)
    work['coordinate_updates'] += len(state)
    return tuple(a + flux[i] - flux[i + 1] for i, a in enumerate(state))


def canonical(width, sweep_cap=1000000):
    x, time, last_time, last_state = [width] + [0] * (width - 1), 0, None, None
    reference, constructor, counts, largest = Counter(), Counter(), Counter(), {}
    pending, examples = [], []

    def check(state, parsed, phase, gap, endpoint):
        delta = parsed['certificate']['deficit']
        counts[str(delta)] += 1
        largest[str(delta)] = max(largest.get(str(delta), 0), gap)
        result = evaluate(parsed['prefix'], parsed['m'], parsed['length'], constructor)
        if delta:
            assert gap >= result['clock_lower_bound']
            assert 'endpoint' not in result and 'clock' not in result
        else:
            assert result['clock'] == gap and result['endpoint'] == endpoint
        row = dict(phase=phase, prefix_width=len(parsed['prefix']),
                   prefix_terminal=parsed['prefix'][-1] if parsed['prefix'] else 0,
                   m=parsed['m'], length=parsed['length'], deficit=delta,
                   actual_clock=gap, certificate=parsed['certificate'],
                   source_sha256=digest(state), endpoint_sha256=digest(endpoint))
        if delta or len(examples) < 5:
            row['source'] = state
            examples.append(row)

    while time < sweep_cap:
        reference['recognizer_coordinates'] += width
        if x[-1]:
            last_time, last_state = time, tuple(x)
        parsed = recognize(x)
        if parsed:
            state = tuple(x)
            if last_time is None:
                pending.append((state, parsed, time))
            else:
                check(state, parsed, time, time - last_time, last_state)
        _advance(x)
        time += 1
        reference['forward_sweeps'] += 1
        reference['forward_gates'] += width - 1
        if x[0] == width:
            break
    else:
        raise RuntimeError('canonical lap cap exhausted')
    assert last_time is not None
    for state, parsed, phase in pending:
        check(state, parsed, phase, phase + time - last_time, last_state)
    examples.sort(key=lambda row: row['actual_clock'], reverse=True)
    return dict(width=width, period=time, recognized_by_deficit=dict(counts),
                largest_actual_clock_by_deficit=largest, examples=examples[:5],
                reference_work=dict(reference), endpoint_constructor_work=dict(constructor),
                scope='interior-query counts, not disjoint period coverage or a complete counter')


def audit():
    normal_work, event_work, reference, counts = Counter(), Counter(), Counter(), Counter()
    for a in range(7):
        for prefix in states(a):
            for m in range(9):
                for length in range(3, 11):
                    x = source(prefix, m, length)
                    parsed = recognize(x)
                    assert (parsed['prefix'], parsed['m'], parsed['length']) == (prefix, m, length)
                    normalized = normalize(prefix, m, length, normal_work)
                    result = evaluate(prefix, m, length, event_work)
                    first = None
                    for t in range(1, m + length + 1):
                        x = inverse_flux(x, reference)
                        if t == m + 1:
                            assert x == normalized['endpoint']
                        if x[-1] and first is None:
                            first = t
                    if result['deficit']:
                        assert first is None
                    else:
                        assert first == result['clock'] and x == result['endpoint']
                    counts[str(result['deficit'])] += 1

    pair_constructor, pair_reference, pair_rows = Counter(), Counter(), []
    for k in range(1, 65):
        for length in (3, 4, 7, 17, 64):
            n = 2 * k + length
            x = (2, 0) * k + (1,) * length
            result = pair_run_return(k, length, pair_constructor)
            for t in range(1, result['clock'] + 1):
                x = inverse_flux(x, pair_reference)
                assert bool(x[-1]) == (t == result['clock'])
                if t < length:
                    expected = (t,) + (1,) * (2 * k - 1) + (2,) + (1,) * (length - 1 - t) + (0,) * t
                    assert x == expected
                elif t <= n - 1:
                    j = t - length
                    expected = (length + j,) + (1,) * (2 * k - 1 - j) + (0,) * (j + 1) + (1,) + (0,) * (length - 2)
                    assert x == expected
            assert result['endpoint'] == x
            pair_rows.append(dict(pairs=k, ones=length, width=n, clock=result['clock'],
                                  endpoint_sha256=digest(x)))
    symbolic_k, symbolic_l = 10 ** 100, 10 ** 90 + 3
    symbolic_clock = pair_run_clock(symbolic_k, symbolic_l)
    assert symbolic_clock == 4 * symbolic_k + 2 * symbolic_l - 1

    seed, x, cycle, cuts = (1, 1, 3, 1, 0, 0), (1, 1, 3, 1, 0, 0), [], set(range(1, 6))
    while not cycle or x != seed:
        cycle.append(x)
        assert max(x) <= 4 and x[-1] == 0
        cuts &= {j for j in range(1, 6) if sum(x[:j]) == j}
        x = sweep(x)
    assert len(cycle) == 6 and not cuts
    assert shield_block(6) not in cycle and wave_state(6) not in cycle

    canonical_rows = [canonical(n) for n in (16, 21, 35, 50)]
    old_path = Path('results/scalar-fibre-audit.json')
    old_records = json.loads(old_path.read_text())['normalized_canonical_exceptions']['records']
    fifty = next(row for row in canonical_rows if row['width'] == 50)
    linked, link_work, link_constructor = [], Counter(), Counter()
    for row in fifty['examples']:
        if not row['deficit']:
            continue
        target = tuple(row['source'])
        normalized = normalize(target[:row['prefix_width']], row['m'], row['length'], link_constructor)
        matches = [old for old in old_records if tuple(old['collapsed_state']) == normalized['endpoint']]
        assert len(matches) == 1
        old = matches[0]
        x = tuple(old['target'])
        for _ in range(8):
            x = inverse_flux(x, link_work)
        assert x == target
        x = inverse_flux(x, link_work)
        assert x == normalized['endpoint']
        assert old['remaining_reference_clock'] == row['actual_clock'] - 1 == 1393
        linked.append(dict(phase=row['phase'], old_clock=old['reference_clock'],
                           old_remaining_clock=old['remaining_reference_clock'],
                           normalized_sha256=digest(x)))
    files = ['inverse_defect_timer.py', 'test_inverse_defect_timer.py',
             'inverse-defect-timers.md', 'inverse_defect_timer_audit.py',
             'arithmetic_return_family.py', 'scalar_counter.py', 'snaperz.py', str(old_path)]
    return dict(arbitrary_prefix_cases=dict(counts_by_deficit=dict(counts),
                    normalization_work=dict(normal_work), endpoint_work=dict(event_work),
                    independent_flux_work=dict(reference)),
                pair_runs=pair_rows, pair_constructor_work=dict(pair_constructor),
                pair_independent_flux_work=dict(pair_reference),
                binary_parameter_control=dict(pairs=symbolic_k, ones=symbolic_l, clock=symbolic_clock),
                cap_four_screen=dict(cycle=cycle, primitive_period=len(cycle), occupancy_cap=4,
                    permanent_proper_balanced_cuts=sorted(cuts), reference_sweeps=6, reference_gates=30,
                    conclusion='known shields and single waves do not classify the full cap-four domain'),
                canonical_cases=canonical_rows,
                old_exception_link=dict(records=linked, independent_flux_work=dict(link_work),
                                        normalization_work=dict(link_constructor),
                                        conclusion='the two deficit-one outputs are the existing 1393-sweep normalized jobs'),
                source_sha256={name: sha256(Path(name).read_bytes()).hexdigest() for name in files},
                limitations=['timer clocks are linear in explicit width',
                             'endpoint construction remains quadratic in the worst case',
                             'deficit-one branches have no computed clock or endpoint',
                             'canonical coverage is of individual interior queries, not disjoint time intervals'])


if __name__ == '__main__':
    result = audit()
    path = Path('results/inverse-defect-timers.json')
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(artifact=str(path), prefix_cases=result['arbitrary_prefix_cases'],
                         pair_constructor=result['pair_constructor_work'],
                         pair_reference=result['pair_independent_flux_work'],
                         canonical=[dict(width=r['width'], counts=r['recognized_by_deficit'],
                                         largest=r['largest_actual_clock_by_deficit'])
                                    for r in result['canonical_cases']]), sort_keys=True))
