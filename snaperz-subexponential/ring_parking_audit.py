"""Parking firings, full ring graphs, and canonical pinned-current audits."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import random

from arithmetic_return_family import inverse_sweep
from bulk_stationary import flux
from ring_dynamics import critical_first_return
from ring_parking import (critical_from_height, critical_height_step,
                          current_from_endpoints, parking, pinned_height_step,
                          uniform_critical_current)
from ring_spatial_basin import compile_basin
from snaperz import states
from test_bulk_stationary import compositions


def reference(x, work):
    n = len(x)
    work['padded_inverse_sweeps'] += 1
    work['padded_inverse_gates'] += 3 * n - 1
    return inverse_sweep(x * 3)[n:2 * n]


def fire_to_stability(x, rng, work):
    y, fired = list(x), [0] * len(x)
    while True:
        ready = [i for i, a in enumerate(y) if a >= 2]
        work['parking_readiness_coordinates'] += len(x)
        if not ready:
            return dict(stable=tuple(y), odometer=tuple(fired))
        i = ready[0] if rng is None else rng.choice(ready)
        y[i] -= 1
        y[(i + 1) % len(y)] += 1
        fired[i] += 1
        work['legal_parking_firings'] += 1


def shells():
    work, independent, checks = Counter(), Counter(), Counter()
    digest, rng = sha256(), random.Random(1197)
    for n in range(1, 11):
        for mass in range(n + 1):
            for x in compositions(mass, n):
                a = parking(x, work)
                if n <= 8:
                    for order in (None, rng):
                        assert fire_to_stability(x, order, independent) == a
                        checks['legal_parking_schedules'] += 1
                assert max(a['odometer']) <= max(0, mass - 1)
                assert sum(a['odometer']) <= mass * (mass - 1) // 2
                y = reference(x, independent)
                b = parking(y, work)
                f = tuple(flux(v, x[(i + 1) % n]) for i, v in enumerate(x))
                independent['flux_edges'] += n
                correction = int(x == (1,) * n)
                assert a['stable'] == b['stable']
                assert b['odometer'] == tuple(u - v - correction for u, v in zip(a['odometer'], f))
                if mass == n:
                    result = critical_height_step(a['odometer'], work)
                    assert result['height'] == b['odometer']
                    assert critical_from_height(result['height']) == y
                    checks['critical_height_steps'] += 1
                checks['input_states'] += 1
                digest.update(repr((x, a, f, b)).encode())
            checks['complete_mass_shells'] += 1
    return dict(checks=dict(checks), constructor_work=dict(work),
                independent_work=dict(independent), certificate_sha256=digest.hexdigest())


def critical_graphs(basin):
    independent, rows = Counter(), []
    for n in range(1, 11):
        outcomes, cycle_count, nontrivial = {}, 0, 0
        for x in compositions(n, n):
            if x in outcomes:
                continue
            path, indices, y = [], {}, x
            while y not in outcomes and y not in indices:
                indices[y] = len(path)
                path.append(y)
                y = reference(y, independent)
            if y in indices:
                cycle = path[indices[y]:]
                all_ones = cycle == [(1,) * n]
                currents = tuple(sum(flux(z[i], z[(i + 1) % n]) for z in cycle) for i in range(n))
                assert currents == ((-1,) * n if all_ones else (0,) * n)
                independent['cycle_flux_edges'] += len(cycle) * n
                cycle_count += 1
                nontrivial += not all_ones
                result = all_ones
            else:
                result = outcomes[y]
            for z in path:
                outcomes[z] = result
        actual_basin = sum(outcomes.values())
        predicted = uniform_critical_current(n, basin)
        assert actual_basin == predicted['basin_size']
        assert len(outcomes) == predicted['total_states']
        rows.append(dict(width=n, states=len(outcomes), cycles=cycle_count,
                         zero_current_cycles=nontrivial, all_one_basin=actual_basin,
                         uniform_initial_mean_current=str(predicted['mean_current'])))
    return dict(rows=rows, independent_work=dict(independent))


def canonical():
    rows = []
    for n in (1, 2, 3, 4, 16, 21, 35, 50):
        root = (n,) + (0,) * (n - 1)
        x, period, visits, current = root, 0, 0, [0] * n
        constructor, independent = Counter(), Counter()
        h = parking(x, constructor)['odometer']
        while True:
            visits += x[-1]
            current = [q + flux(a, x[(i + 1) % n]) for i, (q, a) in enumerate(zip(current, x))]
            independent['closing_ring_flux_edges'] += n
            expected = inverse_sweep(x)
            independent['ordinary_inverse_gates'] += n - 1
            result = pinned_height_step(h, constructor)
            assert result['terminal_one'] == x[-1]
            h = result['height']
            x = critical_from_height(h)
            assert x == expected
            period += 1
            if x == root:
                break
            assert period < 1000000
        assert current == [0] * (n - 1) + [-visits]
        if n == 50:
            assert (period, visits) == (439822, 71672)
        rows.append(dict(width=n, period=period, terminal_one_visits=visits,
                         terminal_parity=visits % 2, closing_current=current[-1],
                         constructor_work=dict(constructor), independent_work=dict(independent),
                         scope='literal complete orbit; no acceleration claimed'))
    return rows


def ensemble(basin):
    rows, work = [], Counter()
    for n in range(1, 97):
        if n % 32 == 0:
            continue
        result = uniform_critical_current(n, basin, work)
        rows.append(dict(**{k: v for k, v in result.items() if k != 'mean_current'},
                         mean_current=str(result['mean_current'])))
    return dict(catalogue=basin.summary(), queries=rows, query_work=dict(work))


def failed_linear_section_control():
    x = (2, 1, 0, 1)
    result = critical_first_return(x, sweep_cap=3)
    assert result['status'] == 'complete' and result['clock'] == 3 and result['endpoint'] == x
    h = parking(x)['odometer']
    proposed = tuple(1 ^ h[i] ^ h[i - 1] for i in range(len(x)))
    prediction = tuple(1 + proposed[i] - proposed[i - 1] for i in range(len(x)))
    assert prediction == (0, 2, 0, 2) and prediction != x
    return dict(source=x, first_return=result, failed_xor_prediction=prediction,
                scope='rejects this specified binary first-return formula only')


if __name__ == '__main__':
    basin = compile_basin(16)
    assert basin.complete
    result = dict(shells=shells(), critical_graphs=critical_graphs(basin),
                  canonical=canonical(), ensemble=ensemble(basin),
                  failed_linear_section_control=failed_linear_section_control())
    paths = ('ring_parking.py', 'ring_parking_audit.py', 'test_ring_parking.py',
             'ring_spatial_basin.py', 'ring_dynamics.py', 'bulk_stationary.py',
             'arithmetic_return_family.py', 'snaperz.py', 'test_bulk_stationary.py')
    result['source_sha256'] = {p: sha256(Path(p).read_bytes()).hexdigest() for p in paths}
    path = Path('results/ring-parking.json')
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(path=str(path), shell_checks=result['shells']['checks'],
                          graph_cycles=sum(r['cycles'] for r in result['critical_graphs']['rows']),
                          canonical_sweeps=sum(r['period'] for r in result['canonical']),
                          ensemble_widths=len(result['ensemble']['queries'])), sort_keys=True))
