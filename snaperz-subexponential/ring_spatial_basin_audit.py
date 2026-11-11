"""Independent spatial-period, basin-power, quiet-cut, and suffix audits."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from ring_dynamics import predecessors
from ring_spatial_basin import (compile_basin, dyadic_part, initial_terminal_clock,
                                least_rotation, primitive_word, query_repeated)
from snaperz import states, sweep
from test_bulk_stationary import compositions


B = (2, 1, 1, 0, 2, 1, 1, 0, 2, 0, 2, 1, 1, 1, 1, 0)


def ring_reference(x, work):
    n = len(x)
    work['padded_inverse_sweeps'] += 1
    work['padded_inverse_gates'] += 3 * n - 1
    return inverse_sweep(x * 3)[n:2 * n]


def period_audit():
    work, checks = Counter(), Counter()
    for n in range(1, 10):
        for mass in range(n + 3):
            for x in compositions(mass, n):
                y = ring_reference(x, work)
                p = len(primitive_word(x))
                q = next(d for d in range(1, n + 1)
                         if n % d == 0 and y[:d] * (n // d) == y)
                assert p in (q, 2 * q)
                assert p // dyadic_part(p) == q // dyadic_part(q)
                checks['input_states'] += 1
                checks['halvings' if p == 2 * q else 'preservations'] += 1
    return dict(checks=dict(checks), independent_work=dict(work))


def catalogue_audit(n):
    basin = compile_basin(n)
    independent, query_work, checks, digest = Counter(), Counter(), Counter(), sha256()
    leaves, quiet_depths = [], Counter()
    for record in basin.records:
        x, p, d = record['state'], record['period'], record['depth']
        digest.update(repr(record).encode())
        incoming = predecessors(x, independent)
        assert len(incoming) == record['predecessor_count']
        for y in incoming:
            assert least_rotation(y)[0] in basin.index
            assert ring_reference(y, independent) == x
            checks['closed_predecessor_edges'] += 1
        if not incoming:
            leaves.append(dict(state=x, depth=d, quiet_mask=record['quiet_mask']))
        quiet_depths[d] += record['quiet_mask'].bit_count() * p // n
        current, counts, quiet = x, [0] * n, (1 << n) - 1
        for t in range(d + 2):
            assert (current == (1,) * n) == (t >= d)
            if t < d:
                quiet &= sum(1 << i for i, a in enumerate(current) if a == 0)
            if t == 0 or t & (t - 1) == 0 or t in (d, d + 1):
                for shift in range(p):
                    source = x[shift:] + x[:shift]
                    copies = 1 + shift % 3
                    result = query_repeated(source, copies, basin, time=t, work=query_work)
                    expected = current[shift:] + current[:shift]
                    assert result['endpoint_block'] * result['repetitions'] == expected * copies
                    assert result['collapse_clock'] == d
                    assert result['observed_one_visits'] == counts[(n - 1 + shift) % n]
                    assert result['parity'] == result['observed_one_visits'] % 2
                    checks['power_phase_queries'] += 1
            if t <= d:
                current = ring_reference(current, independent)
                counts = [v + (a == 1) for v, a in zip(counts, current)]
                independent['observation_coordinate_updates'] += n
        assert quiet == record['quiet_mask']
        checks['quiet_mask_certificates'] += 1
    quiet_depths = {d: count for d, count in quiet_depths.items() if count}
    clock = initial_terminal_clock(n, basin)
    assert clock['status'] == 'complete'
    assert quiet_depths == {d: 1 for d in range(clock['clock'])}
    result = dict(**basin.summary(), initial_terminal_clock=clock['clock'], leaves=leaves,
                  catalogue_sha256=digest.hexdigest(), checks=dict(checks),
                  query_work=dict(query_work), independent_work=dict(independent))
    return basin, result


def suffix_audit(basin):
    independent, constructor, checks = Counter(), Counter(), Counter()
    base = [B]
    for _ in range(303):
        base.append(inverse_sweep(base[-1]))
        independent['base_inverse_gates'] += 15
    assert all(x[-1] == 0 for x in base[:-1]) and base[-1] == (1,) * 16
    for q in (1, 2, 3, 7):
        for n in range(6):
            for suffix in states(n):
                x, v, observed = B * q + suffix, suffix, 0
                result = query_repeated(B, q, basin, time=303, work=constructor)
                for t in range(1, 304):
                    # Simultaneous finite flux with closed boundaries, separate
                    # from both the ring compiler and right-to-left gate code.
                    f = [0] + [x[i] * (x[i + 1] == 0) - (x[i] > 0)
                               for i in range(len(x) - 1)] + [0]
                    x = tuple(a + f[i] - f[i + 1] for i, a in enumerate(x))
                    independent['finite_flux_edges'] += len(x) - 1
                    independent['finite_coordinate_updates'] += len(x)
                    independent['full_sweeps'] += 1
                    v = inverse_sweep(v)
                    constructor['suffix_inverse_gates'] += max(n - 1, 0)
                    observed += x[-1] == 1
                    assert x == base[t] * q + v
                prefix = result['endpoint_block'] * result['repetitions']
                assert x == prefix + v
                if not suffix:
                    assert observed == result['observed_one_visits'] == 1
                checks['arbitrary_suffix_intervals'] += 1
    huge = query_repeated(B, 10 ** 100, basin, time=10 ** 120, work=constructor)
    assert huge['endpoint_block'] == (1,) and huge['repetitions'] == 16 * 10 ** 100
    assert huge['observed_one_visits'] == 10 ** 120 - 302
    return dict(checks=dict(checks), binary_query=huge,
                constructor_work=dict(constructor), independent_work=dict(independent))


def initial_clocks(basin):
    work = Counter()
    for n in range(1, 97):
        expected = initial_terminal_clock(n, basin)
        assert expected['status'] == 'complete'
        x = (1,) * n
        for t in range(1, 437):
            x = sweep(x)
            work['forward_sweeps'] += 1
            work['forward_gates'] += n - 1
            if x[-1]:
                assert t == expected['clock']
                break
        else:
            raise AssertionError('proved initial clock not reached')
    return dict(widths=96, independent_work=dict(work),
                binary_width_query=initial_terminal_clock(2 ** 100, basin))


def capped_control():
    basin = compile_basin(32, node_cap=10000)
    assert not basin.complete
    record = max(basin.records, key=lambda r: r['depth'])
    independent, x, visits = Counter(), record['state'], 0
    for _ in range(record['depth']):
        x = ring_reference(x, independent)
        visits += x[-1] == 1
    assert x == (1,) * 32
    result = query_repeated(record['state'], 3, basin, time=10 ** 80)
    assert result['collapse_clock'] == record['depth']
    assert result['observed_one_visits'] == visits + 10 ** 80 - record['depth']
    return dict(**basin.summary(), verified_member=result,
                independent_work=dict(independent),
                scope='partial positive catalogue; no complete width-32 basin or maximum clock claimed')


if __name__ == '__main__':
    result = dict(period_audit=period_audit(), catalogues=[])
    for n in (1, 2, 4, 8, 16):
        basin, row = catalogue_audit(n)
        result['catalogues'].append(row)
    result['suffix_intervals'] = suffix_audit(basin)
    result['initial_clocks'] = initial_clocks(basin)
    result['capped_width32'] = capped_control()
    paths = ('ring_spatial_basin.py', 'ring_spatial_basin_audit.py',
             'test_ring_spatial_basin.py', 'ring_dynamics.py', 'bulk_stationary.py',
             'arithmetic_return_family.py', 'snaperz.py', 'test_bulk_stationary.py')
    result['source_sha256'] = {p: sha256(Path(p).read_bytes()).hexdigest() for p in paths}
    path = Path('results/ring-spatial-basin.json')
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(path=str(path), period_checks=result['period_audit']['checks'],
                          catalogues=[{k: r[k] for k in ('width', 'rotation_classes',
                                                        'represented_states', 'maximum_depth')}
                                      for r in result['catalogues']],
                          capped={k: result['capped_width32'][k] for k in
                                  ('status', 'rotation_classes', 'pending_classes',
                                   'maximum_recorded_depth')}), sort_keys=True))
