"""Independent periodic-gate checks, shell counts, and exact section clocks."""

from collections import Counter
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from ring_dynamics import (critical_certificate, critical_first_return,
                           critical_section_states, decompose_subcritical,
                           preimage_count, predecessors, ring_inverse,
                           shell_preimage_counts)
from test_bulk_stationary import compositions


def reference(state, work):
    n = len(state)
    work['padded_inverse_sweeps'] += 1
    work['padded_inverse_gates'] += 3 * n - 1
    return inverse_sweep(state * 3)[n:2 * n]


def shells():
    checks, work, independent = Counter(), Counter(), Counter()
    for n in range(1, 10):
        for mass in range(n + 3):
            incoming = Counter()
            for x in compositions(mass, n):
                y = reference(x, independent)
                assert ring_inverse(x, work) == y
                incoming[y] += 1
                checks['graph_states'] += 1
            observed = Counter()
            for x in compositions(mass, n):
                outputs = predecessors(x, work)
                assert len(outputs) == len(set(outputs)) == incoming[x]
                assert preimage_count(x, work) == len(outputs)
                for y in outputs:
                    assert reference(y, independent) == x
                    checks['constructed_predecessors'] += 1
                observed[len(outputs)] += 1
                if mass == n:
                    assert critical_certificate(x)['preimages'] == len(outputs)
                    checks['critical_height_certificates'] += 1
                if mass < n:
                    blocks = decompose_subcritical(x, work)
                    result = list(x)
                    for block in blocks:
                        y = inverse_sweep(block['state'])
                        independent['component_inverse_gates'] += max(len(y) - 1, 0)
                        for j, a in enumerate(y):
                            result[(block['start'] + j) % n] = a
                    assert tuple(result) == ring_inverse(x, work)
                    before = {b['separator'] for b in blocks}
                    after = {b['separator'] for b in decompose_subcritical(result, work)}
                    assert before == after
                    checks['forest_certificates'] += 1
            expected = shell_preimage_counts(n, mass)
            assert all(observed[k] == expected[k] for k in range(4))
            checks['complete_mass_shells'] += 1
    return dict(checks=dict(checks), constructor_work=dict(work),
                independent_work=dict(independent))


def sections():
    rows = []
    lucas_previous, lucas = 2, 1
    for n in range(1, 13):
        work, independent, gaps = Counter(), Counter(), Counter()
        covered = set(critical_section_states(n))
        section_size, largest, total_visits = len(covered), None, 0
        for source in critical_section_states(n):
            result = critical_first_return(source, sweep_cap=None, work=work)
            assert result['status'] == 'complete'
            clock, state, visits = result['clock'], source, 0
            for t in range(1, clock + 1):
                state = reference(state, independent)
                visits += state[-1] == 1
                in_section = critical_certificate(state)['height_span'] <= 1
                assert in_section == (t == clock)
                if t < clock:
                    assert state not in covered
                    covered.add(state)
            assert state == result['endpoint']
            assert visits == result['observed_one_visits']
            assert visits % 2 == result['parity']
            gaps[clock] += 1
            total_visits += visits
            if largest is None or clock > largest['clock']:
                largest = dict(source=source, **result)
        assert len(covered) == sum(gap * count for gap, count in gaps.items())
        assert section_size == 2 ** n - 1 and gaps[1] == lucas
        total_domain = comb(2 * n - 1, n - 1)
        rows.append(dict(width=n, section_size=section_size, covered_states=len(covered),
                         total_domain=total_domain,
                         states_on_disjoint_unvisited_cycles=total_domain - len(covered),
                         gap_histogram=dict(sorted(gaps.items())), largest=largest,
                         total_observed_one_visits=total_visits,
                         constructor_work=dict(work), independent_work=dict(independent)))
        lucas_previous, lucas = lucas, lucas_previous + lucas
    return rows


def root_control(n, cap=100000):
    root = (n,) + (0,) * (n - 1)
    seen, x, elapsed = {}, root, 0
    work, independent = Counter(), Counter()
    while x not in seen and elapsed < cap:
        seen[x] = elapsed
        y = ring_inverse(x, work)
        assert y == reference(x, independent)
        x, elapsed = y, elapsed + 1
    if x in seen:
        result = dict(status='complete', transient=seen[x], period=elapsed - seen[x],
                      distinct_states=len(seen), elapsed=elapsed)
    else:
        result = dict(status='censored', elapsed=elapsed, distinct_states=len(seen) + 1,
                      current_state=x, detail='no repeated state through the stated horizon')
    # Original canonical computation, with its one-vacancy ring embedding.
    x, period, visits = root, 0, 0
    while True:
        x = inverse_sweep(x)
        independent['canonical_inverse_gates'] += n - 1
        period += 1
        visits += x[-1] == 1
        if x == root:
            break
    return dict(width=n, critical_ring=result, canonical_period=period,
                canonical_terminal_visits=visits, constructor_work=dict(work),
                independent_work=dict(independent),
                scope='different mass/boundary problems; no period identity asserted')


def audit():
    result = dict(shells=shells(), sections=sections(),
                  root_controls=[root_control(n) for n in (3, 4, 5, 16, 19)])
    paths = ('ring_dynamics.py', 'ring_dynamics_audit.py', 'test_ring_dynamics.py',
             'test_bulk_stationary.py', 'bulk_stationary.py',
             'arithmetic_return_family.py', 'snaperz.py')
    result['source_sha256'] = {p: sha256(Path(p).read_bytes()).hexdigest() for p in paths}
    return result


if __name__ == '__main__':
    result = audit()
    path = Path('results/ring-dynamics.json')
    path.write_text(json.dumps(result, sort_keys=True, indent=2) + '\n')
    print(json.dumps(dict(path=str(path), shells=result['shells']['checks'],
                          sections=[dict(width=r['width'], covered=r['covered_states'],
                                         section=r['section_size'], max_gap=r['largest']['clock'])
                                    for r in result['sections']],
                          root_controls=[{k: r[k] for k in ('width', 'critical_ring', 'canonical_period')}
                                         for r in result['root_controls']]), sort_keys=True))
