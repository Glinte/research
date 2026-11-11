"""Pointed-state, untruncated sampling, and hard canonical power controls."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import random

from arithmetic_return_family import inverse_sweep
from bulk_power import (expected_weighted_sweeps_bound, query_pointed,
                        sample_query, uniform_weighted_sweeps_bound)
from snaperz import states, sweep


def forward_cycle(source, work):
    x, orbit = tuple(source), []
    while not orbit or x != source:
        orbit.append(x)
        x = sweep(x)
        work['reference_forward_sweeps'] += 1
        work['reference_forward_gates'] += max(0, len(x) - 1)
    return orbit


def complete_pointed_sources():
    constructor, independent, checks, sums = Counter(), Counter(), Counter(), Counter()
    digest = sha256()
    for n in range(9):
        for source in states(n):
            forward = forward_cycle(source, independent)
            inverse = forward[:1] + forward[:0:-1]
            p = len(inverse)
            for j in range(n + 1):
                values = [x[j] if j < n else 0 for x in inverse]
                prefix = [0]
                for value in values:
                    prefix.append(prefix[-1] + (value == 1))
                independent['reference_observations'] += len(values)
                for t in sorted({0, 1, p, p + 1, 16, 1000, 10 ** 60 + 73}):
                    local = Counter()
                    answer = query_pointed(source, j, t, local)
                    q, r = divmod(t, p)
                    assert (answer['value'], answer['one_visits']) == (values[r], q * prefix[-1] + prefix[r])
                    count = local['discovery_sweeps'] + local['replay_sweeps']
                    assert count <= 2 * min(t, p)
                    assert local['inverse_gates'] == max(0, n - 1) * count
                    if j < n and t >= p:
                        assert answer['block_period'] == p
                    if t in (1, 16, 1000):
                        for power in (0, 1, 2):
                            sums[n, t, power] += n ** power * count
                    constructor.update(local)
                    checks['exact_queries'] += 1
                    checks[answer['method']] += 1
                    digest.update(repr((source, j, t, answer)).encode())
                checks['pointed_sources'] += 1
            checks['Catalan_blocks_including_empty'] += 1
    ensemble = []
    for q in (Fraction(1, 20), Fraction(1, 8), Fraction(1, 4), Fraction(2, 5)):
        for t in (1, 16, 1000):
            for power in (0, 1, 2):
                actual = sum((1 - 2 * q) * (q * (1 - q)) ** n * sums[n, t, power] for n in range(9))
                bound = expected_weighted_sweeps_bound(q, t, power)
                assert actual <= bound
                ensemble.append(dict(q=str(q), time=t, power=power,
                                     exact_partial_expectation=str(actual), full_expectation_upper_bound=str(bound)))
    return dict(checks=dict(checks), constructor_work=dict(constructor), independent_work=dict(independent),
                certificate_sha256=digest.hexdigest(), partial_ensemble_checks=ensemble,
                ensemble_scope='Exact contributions through width eight, not renormalized; upper bounds include all widths.')


def sampled_queries():
    rng, rows = random.Random(73104), []
    for q, count, time in ((Fraction(0), 10, 10 ** 120),
                          (Fraction(1, 20), 1000, 10 ** 120 + 173),
                          (Fraction(1, 8), 500, 10 ** 120 + 173),
                          (Fraction(1, 4), 300, 4096),
                          (Fraction(2, 5), 100, 128),
                          (Fraction(49, 100), 20, 16)):
        work, independent, methods, digest = Counter(), Counter(), Counter(), sha256()
        maximum = 0
        for _ in range(count):
            record = sample_query(q, time, rng, work)
            source, j = record['sample']['state'], record['sample']['offset']
            maximum = max(maximum, len(source))
            if j == len(source):
                value = visits = 0
            elif time <= 4096:
                x, visits = source, 0
                for _ in range(time):
                    visits += x[j] == 1
                    x = inverse_sweep(x)
                    independent['literal_inverse_gates'] += len(x) - 1
                value = x[j]
            else:
                forward = forward_cycle(source, independent)
                inverse = forward[:1] + forward[:0:-1]
                quotient, remainder = divmod(time, len(inverse))
                value = inverse[remainder][j]
                visits = quotient * sum(x[j] == 1 for x in inverse)
                visits += sum(x[j] == 1 for x in inverse[:remainder])
            assert (record['result']['value'], record['result']['one_visits']) == (value, visits)
            methods[record['result']['method']] += 1
            digest.update(repr(record).encode())
        rows.append(dict(q=str(q), time=time, uncapped_samples=count, largest_width=maximum,
                         methods=dict(methods), sampler_and_query_work=dict(work),
                         independent_work=dict(independent), certificate_sha256=digest.hexdigest()))
    return rows


def bounds():
    rows = []
    for q in (Fraction(0), Fraction(1, 20), Fraction(1, 16), Fraction(1, 8),
              Fraction(1, 4), Fraction(2, 5), Fraction(49, 100)):
        for time in (0, 1, 16, 10 ** 6, 10 ** 120):
            for power in (0, 1, 2):
                bound = expected_weighted_sweeps_bound(q, time, power)
                uniform = uniform_weighted_sweeps_bound(q, power)
                if uniform is not None:
                    assert bound <= uniform
                rows.append(dict(q=str(q), time=time, weight_power=power,
                                 rounded_up_bound=-(-bound.numerator // bound.denominator),
                                 uniform_bound=None if uniform is None else str(uniform),
                                 numerator_bits=bound.numerator.bit_length(),
                                 denominator_bits=bound.denominator.bit_length(),
                                 exact_bound_sha256=sha256(str(bound).encode()).hexdigest()))
    return rows


def canonical_control():
    n, root = 50, (50,) + (0,) * 49
    x, history = root, bytearray()
    while True:
        history.append(x[-1])
        x = sweep(x)
        if x == root:
            break
        assert len(history) < 1000000, 'explicit verification cap exhausted'
    p, v = len(history), sum(history)
    assert (p, v) == (439822, 71672)
    time = 10 ** 120 + 317
    quotient, remainder = divmod(time, p)
    expected_visits = quotient * v + sum(history[(-s) % p] for s in range(remainder))
    work = Counter()
    answer = query_pointed(root, n - 1, time, work)
    assert answer['value'] == history[(-remainder) % p]
    assert answer['one_visits'] == expected_visits and answer['block_period'] == p
    assert work['discovery_sweeps'] == p
    return dict(width=n, time=time, answer=answer, constructor_work=dict(work),
                independent_forward_gates=p * (n - 1), stored_reference_terminal_bytes=p,
                scope='Cold query discovers the full period literally; sparse average-case theorem does not accelerate this input.')


def main():
    result = dict(complete=complete_pointed_sources(), samples=sampled_queries(),
                  bounds=bounds(), canonical=canonical_control())
    directory = Path(__file__).parent
    names = ('bulk_power.py', 'bulk_power_audit.py', 'test_bulk_power.py', 'bulk_renewal.py',
             'bulk_stationary.py', 'arithmetic_return_family.py', 'snaperz.py',
             'inverse_defect_timer.py', 'section_return_sampling.py')
    result['source_sha256'] = {name: sha256((directory / name).read_bytes()).hexdigest() for name in names}
    destination = directory / 'results' / 'bulk-power.json'
    destination.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(dict(output=str(destination), complete=result['complete']['checks'],
                         uncapped_samples=sum(row['uncapped_samples'] for row in result['samples']),
                         sampled_widths=[(row['q'], row['largest_width']) for row in result['samples']],
                         rational_bounds=len(result['bounds']), canonical_work=result['canonical']['constructor_work']), indent=2))


if __name__ == '__main__':
    main()
