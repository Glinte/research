"""Independent finite controls for uniform exceptional return sampling."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import random

from arithmetic_return_family import inverse_sweep
from exceptional_return_sampling import bound_report, bounds, classify, density_interval, sample_exception
from section_return_sampling import rotate_bridge
from snaperz import catalan_number, states, sweep


def digest(value):
    return sha256(repr(value).encode()).hexdigest()


def audit():
    density = density_interval(10)
    polynomials = {row['horizon']: row['polynomial'] for row in density['rows']}
    reference, filter_work, domains, hard_sets = Counter(), Counter(), [], {}
    for n in range(1, 12):
        seen, hard, clock_sum, histogram = set(), set(), 0, Counter()
        for source in states(n):
            reference['generated_states'] += 1
            reference['generated_coordinates'] += n
            if source in seen:
                continue
            x, cycle = source, []
            while x not in seen:
                seen.add(x)
                cycle.append(x)
                x = sweep(x)
                reference['sweeps'] += 1
                reference['gates'] += n - 1
            visits = [j for j, x in enumerate(cycle) if x[-1]]
            for j, index in enumerate(visits):
                previous = visits[j - 1]
                clock = (index - previous) % len(cycle) or len(cycle)
                source = cycle[index]
                certificate = classify(source, filter_work)
                assert certificate['exceptional'] == (clock > certificate['minimum_clock'])
                if certificate['exceptional']:
                    hard.add(source)
                    clock_sum += clock
                    histogram[clock] += 1
        if n >= 2:
            easy_long = sum(sum(c * catalan_number(n - k - 1 - j)
                               for j, c in enumerate(polynomials[k]) if j <= n - k - 1)
                            for k in range(1, n))
            assert len(hard) == catalan_number(n - 2) - easy_long
        if n >= 5:
            assert len(hard) >= catalan_number(n - 5)
            assert Fraction(clock_sum, len(hard)) <= bounds(n)['expected_clock_upper_bound']
        else:
            assert not hard
        hard_sets[n] = hard
        domains.append(dict(width=n, section_size=catalan_number(n - 1), exceptions=len(hard),
                            exception_clock_sum=clock_sum, histogram=dict(sorted(histogram.items()))))

    bridges, bridge_work, bridge_filter = [], Counter(), Counter()
    for n in range(5, 12):
        m, outputs = n - 3, Counter()
        for chosen in combinations(range(2 * m + 1), m):
            bridge = [0] * (2 * m + 1)
            for j in chosen:
                bridge[j] = 1
            source = rotate_bridge(bridge, bridge_work) + (1, 1, 1)
            bridge_work['bridges'] += 1
            if classify(source, bridge_filter)['exceptional']:
                outputs[source] += 1
        assert set(outputs) == hard_sets[n]
        assert set(outputs.values()) == {2 * m + 1}
        bridges.append(dict(width=n, accepted_sources=len(outputs),
                            accepted_bridges=sum(outputs.values()), multiplicity=2 * m + 1))

    random_rows, constructor, replay = [], Counter(), Counter()
    for n, samples in ((16, 100), (50, 100), (128, 100), (512, 100), (4096, 32)):
        seed = 20261110 + 100 * n + 31
        rng, work, status, histogram, hardest = random.Random(seed), Counter(), Counter(), Counter(), []
        run_hash = sha256()
        for index in range(samples):
            record = sample_exception(n, rng, proposal_cap=256, sweep_cap=5000, work=work)
            status[record['status']] += 1
            run_hash.update(repr(record).encode())
            if record['status'] == 'selection_limit':
                continue
            source, certificate = record['source'], record['filter_certificate']
            assert certificate['exceptional']
            x = source
            duration = record.get('clock', record.get('elapsed'))
            for t in range(1, duration + 1):
                x = inverse_sweep(x)
                replay['sweeps'] += 1
                replay['gates'] += n - 1
                assert bool(x[-1]) == (record['status'] == 'complete' and t == duration)
            if record['status'] == 'complete':
                assert x == record['endpoint']
                assert duration > certificate['minimum_clock']
                histogram[duration] += 1
            else:
                assert x == record['current_state']
                assert record['clock_lower_bound'] >= max(duration + 1, certificate['minimum_clock'] + 1)
                assert 'endpoint' not in record and 'clock' not in record
            example = dict(index=index, status=record['status'], elapsed=duration,
                           certificate=certificate, source_sha256=digest(source), endpoint_sha256=digest(x))
            if n <= 128:
                example['source'] = source
                example['final_state'] = x
            hardest.append(example)
        hardest.sort(key=lambda r: r['elapsed'], reverse=True)
        constructor.update(work)
        random_rows.append(dict(width=n, samples=samples, seed=seed, statuses=dict(status),
                                histogram=dict(sorted(histogram.items())), hard_examples=hardest[:3],
                                record_sha256=run_hash.hexdigest(), work=dict(work),
                                bounds=bound_report(n, 256, 5000)))

    source_path = Path('results/inverse-silence-counting.json')
    saved = next(row for row in json.loads(source_path.read_text())['scalar_fibre_coverage'] if row['width'] == 50)
    canonical_filter, canonical_cases = Counter(), []
    for case in saved['largest_exceptions']:
        certificate = classify(case['target'], canonical_filter)
        assert certificate['exceptional']
        canonical_cases.append(dict(saved_clock=case['clock'], phase_from_ones=case['phase_from_ones'],
                                    certificate=certificate, target_sha256=digest(tuple(case['target']))))

    targets = [tuple(case['target']) for case in saved['largest_exceptions'][1:]]
    assert targets[0][24:] == targets[1][24:]
    suffix = targets[0][24:]
    block_work, full_work = Counter(), Counter()
    x, suffix_clock = suffix, 0
    while True:
        x = inverse_sweep(x)
        suffix_clock += 1
        block_work['sweeps'] += 1
        block_work['gates'] += len(suffix) - 1
        if x[-1]:
            break
    assert suffix_clock == 1402
    suffix_endpoint, prefixes = x, []
    for target in targets:
        x, time, projected = target[:24], 0, None
        assert sum(x) == len(x) and x[-1] == 0
        while True:
            x = inverse_sweep(x)
            time += 1
            block_work['sweeps'] += 1
            block_work['gates'] += 23
            if time == suffix_clock:
                projected = x
            if x[-1]:
                break
        assert time > suffix_clock
        expected = projected + suffix_endpoint
        x = target
        for t in range(1, suffix_clock + 1):
            x = inverse_sweep(x)
            full_work['sweeps'] += 1
            full_work['gates'] += 49
            assert bool(x[-1]) == (t == suffix_clock)
        assert x == expected
        prefixes.append(dict(width=24, first_event=time, prefix_sha256=digest(target[:24]),
                             endpoint_sha256=digest(expected)))

    control_work = Counter()
    censored = sample_exception(5, random.Random(17), sweep_cap=0, work=control_work)
    assert censored['status'] == 'censored' and censored['clock_lower_bound'] == 5
    assert 'clock' not in censored and 'endpoint' not in censored
    no_source = sample_exception(5, random.Random(17), proposal_cap=0, work=control_work)
    assert no_source == dict(status='selection_limit', proposals=0)

    paths = ['exceptional_return_sampling.py', 'test_exceptional_return_sampling.py',
             'exceptional-return-sampling.md', 'exceptional_return_sampling_audit.py',
             'section_return_sampling.py', 'inverse_silence_counting.py', 'terminal_boltzmann.py',
             'arithmetic_return_family.py', 'snaperz.py', str(source_path)]
    return dict(density=density, exhaustive_domains=domains, reference_work=dict(reference),
                filter_work=dict(filter_work), conditional_bridge_multiplicities=bridges,
                bridge_work=dict(bridge_work), bridge_filter_work=dict(bridge_filter),
                random_samples=random_rows, sample_constructor_work=dict(constructor),
                independent_replay_work=dict(replay), canonical_filter_cases=canonical_cases,
                canonical_filter_work=dict(canonical_filter),
                shared_canonical_suffix=dict(suffix=suffix, clock=suffix_clock, prefixes=prefixes,
                    constructor_work=dict(block_work), independent_full_work=dict(full_work),
                    scope='existing independent-prefix rule; no new temporal shortcut'),
                capped_controls=dict(censored=censored, no_source=no_source, work=dict(control_work)),
                source_sha256={p: sha256(Path(p).read_bytes()).hexdigest() for p in paths},
                limitations=['uniform on all nonminimal targets, not on canonical phases',
                             'censored labels must be retained; completed-only export is biased',
                             'no subexponential canonical counter or new long-time transformation'])


if __name__ == '__main__':
    result = audit()
    path = Path('results/exceptional-return-sampling.json')
    path.write_text(json.dumps(result, indent=2, sort_keys=True, default=str) + '\n')
    print(json.dumps(dict(artifact=str(path), density={k: str(result['density'][k]) for k in ('lower', 'upper')},
                          constructor=result['sample_constructor_work'], replay=result['independent_replay_work']), sort_keys=True))
