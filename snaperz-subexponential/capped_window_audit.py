"""Independent finite checks for the canonical capped-window theorem."""

from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

from capped_window_bounds import color_dag, first_cap_exit, window_certificate
from scalar_counter import _advance
from snaperz import states


def reference_step(state, work):
    out = list(state)
    _advance(out)
    work['reference_sweeps'] += 1
    work['reference_gates'] += len(state)-1
    return tuple(out)


def verify_color_graph(record, work):
    width, joint = record['width'], record['joint']
    assert width == (4 if joint else 6)
    expected = []
    for x in product(range(4), repeat=width):
        a, b, c = x[:3]
        color = ((b >= 2 and c > 0) if a == 1 else
                 (a >= 3 and c > 0) if b == 0 else b >= 2)
        eta = not ((c == 1 and b > 0) or (x[3] == 0 and (b == 0 or c == 0)))
        if not color and (not joint or not eta) and all(sum(x[:j]) >= j for j in range(1, width+1)):
            expected.append(x)
    assert tuple(expected) == record['vertices']
    lookup = {x: i for i, x in enumerate(expected)}
    rank, rows = record['rank'], record['rows']
    assert len(rank) == len(rows) == len(expected)
    assert all(type(value) is int and 1 <= value <= record['bound'] for value in rank)
    for source, x in enumerate(expected):
        targets = set()
        for neighbour in range(4):
            y = reference_step(x+(neighbour,), work)[:-1]
            if y in lookup:
                targets.add(lookup[y])
        assert rows[source] == tuple(sorted(targets))
        assert all(rank[source] > rank[target] for target in targets)
        assert rank[source] == 1+max((rank[target] for target in targets), default=0)
    assert record['bound'] == max(rank)
    digest = hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()
    return dict(width=width, joint=joint, vertices=len(expected), edges=sum(map(len, rows)),
                bound=record['bound'], graph_and_rank_sha256=digest)


def local_witnesses(work):
    records = []
    for root, expected in (((3,1,0,1,1,0), 15), ((3,1,0,0), 5)):
        path, state = [], root
        for _ in range(expected):
            assert max(state) <= 3
            path.append(state)
            state = reference_step(state, work)
        assert max(state) > 3
        records.append(dict(root=root, capped_states=path, first_uncapped=state, exit_time=expected))
    return records


def sharp_cycle_checks(certificate, work, query_work):
    root, path, state = (17,)+(0,)*16, [], (17,)+(0,)*16
    for _ in range(468):
        path.append(state)
        state = reference_step(state, work)
        if state == root:
            break
    assert state == root and len(path) == 467
    records = []
    for row in certificate['bounds']:
        cap = row['cap']
        bad = [i for i, x in enumerate(path) if max(x) > cap]
        assert bad and bad[0] == 0
        gaps = [(bad[(i+1) % len(bad)]-start-1) % len(path) for i, start in enumerate(bad)]
        best = max(gaps)
        assert row['bound'] == best
        assert len(bad)*(best+1) >= len(path)
        phase = (bad[gaps.index(best)]+1) % len(path)
        for start, x in enumerate(path):
            offset = next(t for t in range(len(path)) if max(path[(start+t) % len(path)]) > cap)
            visits = sum(path[(start+t) % len(path)][-1] for t in range(offset))
            result = first_cap_exit(x, cap, query_work)
            assert result['elapsed'] == offset
            assert result['endpoint'] == path[(start+offset) % len(path)]
            assert result['terminal_visits'] == visits and result['terminal_parity'] == visits % 2
        records.append(dict(cap=cap, bound=best, above_cap_states=len(bad), sharp_start_phase=phase,
                            sharp_start=path[phase], literal_query_controls=len(path)))
    return records


def suffix_checks(certificate, work, query_work):
    cases, queries = 0, 0
    for width in range(1, 6):
        for tail in states(width):
            root = (1,)*16+tail
            path, state, payload = [], root, None
            for time in range(452):
                path.append(state)
                if time <= 435:
                    assert state[:16] == certificate['autonomous'][time]
                    if time == 435:
                        payload = state[16]
                        assert payload >= 1
                else:
                    response = certificate['affine'][time-436]
                    assert state[:16] == tuple(k*payload+b for k, b in response)
                    assert state[16] == 0
                if time < 451:
                    state = reference_step(state, work)
            assert state[:17] == (payload+16,)+(0,)*16
            for cap in range(1, 17):
                time = next(t for t, x in enumerate(path) if max(x) > cap)
                result = first_cap_exit(root, cap, query_work)
                visits = sum(x[-1] for x in path[:time])
                assert result['elapsed'] == time and result['endpoint'] == path[time]
                assert result['terminal_visits'] == visits
                queries += 1
            cases += 1
    return dict(catalan_tails=cases, max_tail_width=5, complete_prefix_responses=cases,
                literal_query_controls=queries)


def audit():
    certificate = window_certificate()
    work, query_work = Counter(), Counter()
    graphs = [verify_color_graph(color_dag(joint=joint), work) for joint in (False, True)]
    witnesses = local_witnesses(work)
    sharp = sharp_cycle_checks(certificate, work, query_work)
    suffix = suffix_checks(certificate, work, query_work)
    # This verifies the all-parameter comparison premise, not just a sample
    # of numeric payloads. The dependency certificate proves these affine
    # rows are the actual physical responses for every positive payload.
    assert all(k >= 0 for row in certificate['affine'] for k, _ in row)
    here = Path(__file__).parent
    sources = ('capped_window_bounds.py', 'capped_window_audit.py', 'test_capped_window_bounds.py',
               'capped-window-bounds.md', 'sixteen_section.py', 'section_prefix_recognizer.py',
               'bounded_three.py', 'cubic_boolean_invariants.py', 'snaperz.py', 'scalar_counter.py')
    return dict(scope='Sharp capped-window bounds on I_16 and canonical widths >=17; no subexponential counter',
                local_graph_certificates=graphs, local_sharp_witnesses=witnesses,
                sharp_width_seventeen_controls=sharp, independent_tail_controls=suffix,
                fresh_reference_work=dict(work), first_exit_evaluation_work=dict(query_work),
                fixed_table_construction={k: v for k, v in certificate.items() if k.startswith('construction_') or k.startswith('dependency_')},
                recognition_cost='First-exit queries additionally initialize the existing fixed I_16 recognizer tables once; that separate fixed certificate cost is not in the literal query sweep counters.',
                exploration='Complete canonical low-cap scans at widths 6,7,8,16,21,31,35,39,50,69 and small prefix graphs informed the theorem. Their costs are outside these fresh checks.',
                source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in sources})


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).parent/'results'/'capped-window-bounds.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(bounds=[r['bound'] for r in result['sharp_width_seventeen_controls']],
                          local_graphs=result['local_graph_certificates'],
                          tail_controls=result['independent_tail_controls'],
                          reference_work=result['fresh_reference_work'],
                          first_exit_work=result['first_exit_evaluation_work']), indent=2))
