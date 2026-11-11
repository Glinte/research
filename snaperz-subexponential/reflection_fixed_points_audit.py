"""Independent fixed-set/cycle census and supplied-rank construction audits."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from crossing_duality import retiming_word
from exploratory_leads import signed_family_step
from family_reversal import family_reflection, half_lap_count
from reflection_fixed_points import (ReflectionTable, algebraic_counts,
                                     family_algebraic_counts, forest_blocks)
from snaperz import states, sweep
from arithmetic_return_family import inverse_sweep
from test_family_reversal import compositions


def phase_map(x, phase, work):
    y = retiming_word(x, work)
    action = sweep if phase >= 0 else inverse_sweep
    for _ in range(abs(phase)):
        y = action(y)
    work['literal_phase_gates'] += abs(phase) * max(len(x) - 1, 0)
    return y


def fixed_sets():
    construction, independent, checks = Counter(), Counter(), Counter()
    table = ReflectionTable(10, construction)
    digest = sha256()
    for n in range(11):
        for phase in (-2, -1, 0, 1, 3):
            expected = set()
            for x in states(n):
                fixed = phase_map(x, phase, independent) == x
                try:
                    rank = table.rank(x, phase)
                except ValueError:
                    assert not fixed
                    checks['nonfixed_rejections'] += 1
                else:
                    assert fixed and table.unrank(n, phase, rank) == x
                    expected.add(x)
                    checks['fixed_members'] += 1
                checks['state_phase_cases'] += 1
            generated = [table.unrank(n, phase, r) for r in range(table.count(n, phase))]
            assert len(set(generated)) == len(generated) and set(generated) == expected
            assert [table.rank(x, phase) for x in generated] == list(range(len(generated)))
            digest.update(repr((n, phase, generated)).encode())
    return dict(checks=dict(checks), constructor_work=dict(construction),
                independent_work=dict(independent), certificate_sha256=digest.hexdigest())


def forests():
    construction, independent, checks = Counter(), Counter(), Counter()
    table = ReflectionTable(8, construction)
    for width in range(9):
        for mass in range(width + 1):
            domain = []
            for x in compositions(width, mass):
                # Independent parked-domain test uses suffix sums.
                parked = all(sum(x[i:]) <= width - i for i in range(width))
                try:
                    forest_blocks(x)
                except ValueError:
                    assert not parked
                else:
                    assert parked
                    domain.append(x)
                checks['domain_sources'] += 1
            for phase in (-1, 0, 1, 4):
                expected = {x for x in domain if phase_map(x, phase, independent) == x}
                count = table.forest_count(mass, width - mass, phase)
                actual = [table.unrank_forest(mass, width - mass, phase, r) for r in range(count)]
                assert set(actual) == expected and len(set(actual)) == count
                assert [table.rank_forest(x, phase) for x in actual] == list(range(count))
                checks['fixed_forest_ranks'] += count
                checks['parked_state_phase_cases'] += len(domain)
    return dict(checks=dict(checks), constructor_work=dict(construction), independent_work=dict(independent))


def family_cycles():
    construction, independent, reflection = Counter(), Counter(), Counter()
    table, rows = ReflectionTable(9, construction), []
    for n in range(1, 10):
        domain = tuple(states(n))
        for d, q in ((0, 0), (0, 1), (1, 0), (1, 1), (-2, 3), (3, -2), (7, 5), (31, 435)):
            f = {x: signed_family_step(x, d, q, independent) for x in domain}
            c = {x: family_reflection(x, d, reflection) for x in domain}
            labels, reps = {}, []
            for x in domain:
                if x in labels:
                    continue
                reps.append(x)
                y = x
                while y not in labels:
                    labels[y] = len(reps) - 1
                    y = f[y]
                assert y == x
            preserved = sum(labels[c[x]] == labels[x] for x in reps)
            fixed_vertices = {x for x in domain if c[x] == x}
            fixed_edges = {x for x in domain if f[c[x]] == x}
            assert preserved == table.reversible_cycles(n, d, q)
            assert (len(reps) - preserved) % 2 == 0
            vertex_list = [table.unrank_family(n, d, r) for r in range(table.family_count(n, d))]
            edge_list = [table.unrank_edge(n, d, q, r) for r in range(table.count(n, q))]
            assert set(vertex_list) == fixed_vertices and set(edge_list) == fixed_edges
            assert [table.rank_family(x, d) for x in vertex_list] == list(range(len(vertex_list)))
            assert [table.rank_edge(x, d, q) for x in edge_list] == list(range(len(edge_list)))
            rows.append(dict(width=n, d=d, q=q, explicit_states=len(domain),
                             total_cycles=len(reps), preserved_cycles=preserved,
                             exchanged_cycle_pairs=(len(reps) - preserved) // 2,
                             fixed_vertices=len(fixed_vertices), fixed_edges=len(fixed_edges)))
    return dict(rows=rows, constructor_work=dict(construction),
                explicit_permutation_work=dict(independent), reflection_work=dict(reflection))


def large_counts_and_ranks():
    construction = Counter()
    table = ReflectionTable(200, construction)
    f, h = algebraic_counts(1000)
    c0, c1 = family_algebraic_counts(1000)
    assert table.fixed == [f[:201], h[:201]]
    for n in range(1, 201):
        assert (table.family_count(n, 0), table.family_count(n, 1)) == (c0[n], c1[n])
    catalan, count_rows = 1, []
    for n in range(1, 1001):
        catalan = catalan * (4 * n - 2) // (n + 1)
        assert all(0 <= value <= catalan for value in (f[n], h[n], c0[n], c1[n]))
        assert all((c + b) % 2 == 0 for c in (c0[n], c1[n]) for b in (f[n], h[n]))
        if n in (10, 20, 34, 50, 53, 100, 200, 500, 1000):
            count_rows.append(dict(width=n, D_fixed=f[n], H_fixed=h[n],
                                   C_even_fixed=c0[n], C_odd_fixed=c1[n],
                                   odd_odd_preserved_cycles=(c1[n] + h[n]) // 2))
    table_work, construction = dict(construction), Counter()
    table.work = construction
    independent, rows, digest = Counter(), [], sha256()
    for n in (64, 100, 200):
        for kind in ('phase', 'vertex', 'edge'):
            count = table.count(n, 31) if kind == 'phase' else (
                table.family_count(n, 31) if kind == 'vertex' else table.count(n, 435))
            for rank in (0, count // 3, count // 2, count - 1):
                if kind == 'phase':
                    x = table.unrank(n, 31, rank)
                    assert table.rank(x, 31) == rank and phase_map(x, 31, independent) == x
                elif kind == 'vertex':
                    x = table.unrank_family(n, 31, rank)
                    assert table.rank_family(x, 31) == rank and family_reflection(x, 31, independent) == x
                else:
                    x = table.unrank_edge(n, 31, 435, rank)
                    assert table.rank_edge(x, 31, 435) == rank
                    assert signed_family_step(family_reflection(x, 31, independent), 31, 435, independent) == x
                digest.update(repr((kind, n, rank, x)).encode())
                rows.append(dict(width=n, kind=kind, rank=rank, total=count,
                                 head=x[0], state_sha256=sha256(repr(x).encode()).hexdigest()))
    return dict(count_rows=count_rows, verified_DP_width=200, algebraic_count_width=1000,
                count_sequence_sha256=sha256(repr((f, h, c0, c1)).encode()).hexdigest(),
                table_work=table_work, supplied_rank_rows=rows, constructor_work=dict(construction),
                independent_work=dict(independent), certificate_sha256=digest.hexdigest(),
                scope='Supplied fixed-set ranks only; no canonical membership or clock is inferred.')


def canonical_endpoints():
    construction, rows = Counter(), []
    table = ReflectionTable(53, construction)
    for width in (17, 18, 21, 35, 50, 69):
        known = half_lap_count(width, 16)
        n, x = width - 16, known['endpoint']
        if known['meeting'] == 'fixed_vertex':
            rank = table.rank_family(x, 31)
            assert table.unrank_family(n, 31, rank) == x
            candidates = table.family_count(n, 31)
        else:
            rank = table.rank_edge(x, 31, 435)
            assert table.unrank_edge(n, 31, 435, rank) == x
            candidates = table.count(n, 435)
        rows.append(dict(width=width, residual_width=n, meeting=known['meeting'],
                         rank=rank, candidate_count=candidates,
                         family_period=known['family_period'], physical_period=known['period'],
                         endpoint=known['endpoint'], discovery_gates=known['total_gate_evaluations'],
                         scope='Endpoint and rank obtained after charged half-lap discovery.'))
    return dict(rows=rows, rank_construction_work=dict(construction))


def main():
    result = dict(fixed_sets=fixed_sets(), forests=forests(), family_cycles=family_cycles(),
                  large=large_counts_and_ranks(), canonical=canonical_endpoints())
    directory = Path(__file__).parent
    sources = ('reflection_fixed_points.py', 'reflection_fixed_points_audit.py',
               'test_reflection_fixed_points.py', 'test_family_reversal.py',
               'family_reversal.py', 'crossing_duality.py', 'exploratory_leads.py',
               'arithmetic_return_family.py', 'snaperz.py')
    result['source_sha256'] = {f: sha256((directory / f).read_bytes()).hexdigest() for f in sources}
    path = directory / 'results/reflection-fixed-points.json'
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(path=str(path), fixed_sets=result['fixed_sets']['checks'],
                         forests=result['forests']['checks'], family_instances=len(result['family_cycles']['rows']),
                         explicit_family_states=sum(r['explicit_states'] for r in result['family_cycles']['rows']),
                         large_rank_queries=len(result['large']['supplied_rank_rows']),
                         canonical_endpoints=len(result['canonical']['rows']))))


if __name__ == '__main__':
    main()
