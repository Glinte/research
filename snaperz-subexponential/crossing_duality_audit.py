"""Independent crossing clocks, complete cycles, and canonical particle laws."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from controlled_peak import positions
from crossing_duality import (advance_clocks, clock_coordinates,
    crossings_from_supplied_dual_state, next_crossings, retiming, transpose_interval)
from snaperz import states, sweep
from test_crossing_duality import literal_crossings


def all_crossings():
    constructor, independent, checks = Counter(), Counter(), Counter()
    digest = sha256()
    for n in range(1, 10):
        for x in states(n):
            d = retiming(x, constructor)['dual']
            assert retiming(d, constructor)['dual'] == x
            y = inverse_sweep(x)
            assert retiming(y, constructor)['dual'] == sweep(d)
            independent['algebra_comparison_gates'] += 2 * (n - 1)
            assert advance_clocks(clock_coordinates(x, 7), 7) == clock_coordinates(y, 8)
            observed = literal_crossings(x, 2 * n + 1, independent)
            state = d
            for k, times in enumerate(observed, 1):
                predicted = crossings_from_supplied_dual_state(state, k)
                assert predicted == times
                if k < len(observed):
                    assert next_crossings(times, k) == observed[k]
                    checks['level_recurrences'] += 1
                checks['first_passage_coordinates'] += n
                state = sweep(state)
                independent['dual_forward_sweeps'] += 1
                independent['dual_forward_gates'] += n - 1
            digest.update(repr((x, d, observed)).encode())
            checks['catalan_sources'] += 1
    return dict(checks=dict(checks), constructor_work=dict(constructor),
                independent_work=dict(independent), certificate_sha256=digest.hexdigest())


def interval_audit():
    constructor, independent, checks = Counter(), Counter(), Counter()
    corrections = Counter()
    digest = sha256()
    for n in range(1, 9):
        for x in states(n):
            z, count = x, 0
            for t in range(2 * n + 1):
                if t in {0, 1, 3, n + 3, 2 * n}:
                    record = transpose_interval(x, z, t, count, constructor)
                    y, observed = record['source'], 0
                    for _ in range(t):
                        observed += y[-1]
                        y = sweep(y)
                        independent['forward_gates'] += n - 1
                    assert (y, observed) == (record['target'], record['visits'])
                    assert record['elapsed'] == t and record['parity'] == observed % 2
                    corrections[record['boundary_correction']] += 1
                    checks['supplied_intervals'] += 1
                    checks['nonzero_corrections'] += record['boundary_correction'] != 0
                    digest.update(repr((x, z, t, count, record)).encode())
                if t < 2 * n:
                    count += z[-1]
                    z = inverse_sweep(z)
                    independent['inverse_gates'] += n - 1
    return dict(checks=dict(checks), boundary_correction_histogram=dict(sorted(corrections.items())),
                constructor_work=dict(constructor), independent_work=dict(independent),
                certificate_sha256=digest.hexdigest())


def full_cycles():
    rows, constructor, independent = [], Counter(), Counter()
    for n in range(1, 11):
        labels, cycles = {}, []
        for x in states(n):
            if x in labels:
                continue
            y, orbit = x, []
            while y not in labels:
                labels[y] = len(cycles)
                orbit.append(y)
                y = sweep(y)
                independent['cycle_construction_gates'] += n - 1
            assert y == x
            cycles.append(orbit)
        marginal_profiles = []
        for orbit in cycles:
            particle_states = [positions(x) for x in orbit]
            marginal_profiles.append(tuple(Counter(row[m] for row in particle_states) for m in range(n)))
            independent['marginal_particle_values'] += len(orbit) * n
        paired = 0
        for index, orbit in enumerate(cycles):
            d = retiming(orbit[0], constructor)['dual']
            other = labels[d]
            assert len(cycles[other]) == len(orbit)
            assert marginal_profiles[index] == marginal_profiles[other]
            paired += index < other
        rows.append(dict(width=n, states=len(labels), cycles=len(cycles), exchanged_cycle_pairs=paired))
    return dict(rows=rows, constructor_work=dict(constructor), independent_work=dict(independent))


def canonical_reflections():
    rows = []
    for n in (1, 2, 3, 4, 8, 16, 21, 35, 50):
        root = (n,) + (0,) * (n - 1)
        x, history, visits = root, bytearray(), 0
        while True:
            history.extend(positions(x))
            visits += x[-1]
            x = sweep(x)
            if x == root:
                break
            assert len(history) // n < 1000000, 'explicit verification cap exhausted'
        period = len(history) // n
        for t in range(period):
            for m in range(1, n + 1):
                reflected = (n - m - t) % period
                assert history[t * n + m - 1] == history[reflected * n + m - 1]
        rows.append(dict(width=n, period=period, terminal_one_visits=visits,
                         literal_forward_gates=period * (n - 1),
                         particle_reflection_checks=period * n, stored_history_bytes=len(history),
                         history_sha256=sha256(history).hexdigest(),
                         scope='Complete literal canonical verification; no accelerated period claim.'))
    return rows


def large_level():
    # Three silent phases make a proved product cycle at arbitrary width.
    n, source = 1000, (1, 2, 1, 0) * 250
    inverse_states, y = [], source
    for _ in range(3):
        inverse_states.append(y)
        y = inverse_sweep(y)
    assert y == source and len(set(inverse_states)) == 3
    prefixes = []
    for x in inverse_states:
        row, total = [], 0
        for a in x:
            total += a
            row.append(total)
        prefixes.append(row)
    work = Counter()
    d = retiming(source, work)['dual']
    forward_states, y = [], d
    for _ in range(3):
        forward_states.append(y)
        y = sweep(y)
    assert y == d and len(set(forward_states)) == 3
    level = 10 ** 120 + 173
    supplied = forward_states[(level - 1) % 3]
    times = crossings_from_supplied_dual_state(supplied, level)
    for i, t in enumerate(times):
        assert t + 1 - prefixes[t % 3][i] >= level
        assert t - prefixes[(t - 1) % 3][i] < level
        assert level + i <= t <= level + n - 1
    return dict(width=n, certified_period=3, level=level,
                first_crossing=times[0], last_crossing=times[-1], verified_minimal_crossings=n,
                constructor_work=dict(work), period_verification_gates=6 * (n - 1),
                times_sha256=sha256(repr(times).encode()).hexdigest(),
                scope='Noncanonical silent product with a proved three-cycle; not a canonical counter.')


def main():
    result = dict(all_crossings=all_crossings(), intervals=interval_audit(),
                  cycles=full_cycles(), canonical=canonical_reflections(), large_level=large_level())
    directory = Path(__file__).parent
    names = ('crossing_duality.py', 'crossing_duality_audit.py', 'test_crossing_duality.py',
             'arithmetic_return_family.py', 'snaperz.py', 'controlled_peak.py')
    result['source_sha256'] = {name: sha256((directory / name).read_bytes()).hexdigest() for name in names}
    destination = directory / 'results' / 'crossing-duality.json'
    destination.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(dict(output=str(destination), all_crossings=result['all_crossings']['checks'],
        intervals=result['intervals']['checks'],
        complete_cycle_states=sum(row['states'] for row in result['cycles']['rows']),
        exchanged_cycle_pairs=sum(row['exchanged_cycle_pairs'] for row in result['cycles']['rows']),
        canonical_sweeps=sum(row['period'] for row in result['canonical']),
        particle_reflections=sum(row['particle_reflection_checks'] for row in result['canonical']),
        large_level_minimal_crossings=result['large_level']['verified_minimal_crossings']), indent=2))


if __name__ == '__main__':
    main()
