"""Independently verify every finite graph used in the cap-four theorem."""

from collections import Counter, deque
import hashlib
import json
from pathlib import Path
import struct

from capped_erodible import advance_capped_erodible, extend_prefixes, terminal_cycles
from capped_erodible_catalogue import CYCLES
from scalar_counter import _advance
from snaperz import states


def verify_prefix(certificate, previous, work):
    """Check edge completeness, SCC certificates, and every contact test.

    No SCC-finding routine or production sweep is called here. Strong
    connectivity is checked in both directions; the quotient must be a DAG.
    """
    cap, width = certificate.cap, certificate.width
    vertices, rows, components = certificate.vertices, certificate.rows, certificate.components
    assert previous and all(len(x) == width-1 for x in previous)
    expected = tuple(sorted(x+(a,) for x in previous for a in range(cap+1)
                            if sum(x)+a >= width))
    assert vertices == expected and len(rows) == len(vertices)
    lookup = {x: i for i, x in enumerate(vertices)}
    for index, x in enumerate(vertices):
        # Evaluate the known internal gates once. The final gate is then
        # handled directly for every possible old right neighbour.
        y = list(x)
        for j in range(width-1):
            left, right = y[j:j+2]
            if left == 1:
                y[j:j+2] = (right+1, 0)
            elif left > 1:
                y[j:j+2] = (left-1, right+1)
            work['verifier_internal_gates'] += 1
        targets = set()
        for b in range(cap+1):
            last = 0 if y[-1] == 0 else b+1 if y[-1] == 1 else y[-1]-1
            candidate = tuple(y[:-1])+(last,)
            if candidate in lookup:
                targets.add(lookup[candidate])
            work['verifier_boundary_trials'] += 1
        assert rows[index] == tuple(sorted(targets))

    owner = [-1]*len(vertices)
    for number, component in enumerate(components):
        assert component
        for node in component:
            assert 0 <= node < len(vertices) and owner[node] == -1
            owner[node] = number
    assert all(number >= 0 for number in owner)
    reverse = [[] for _ in rows]
    quotient = [set() for _ in components]
    for source, row in enumerate(rows):
        for target in row:
            reverse[target].append(source)
            if owner[source] != owner[target]:
                quotient[owner[source]].add(owner[target])
    for number, component in enumerate(components):
        for graph in (rows, reverse):
            reached, pending = {component[0]}, [component[0]]
            for node in pending:
                for target in graph[node]:
                    work['verifier_connectivity_edges'] += 1
                    if owner[target] == number and target not in reached:
                        reached.add(target)
                        pending.append(target)
            assert len(reached) == len(component)
    indegree = [0]*len(components)
    for row in quotient:
        for target in row:
            indegree[target] += 1
    queue = deque(i for i, degree in enumerate(indegree) if degree == 0)
    visited = 0
    while queue:
        number = queue.popleft()
        visited += 1
        for target in quotient[number]:
            indegree[target] -= 1
            if indegree[target] == 0:
                queue.append(target)
    assert visited == len(components)

    retained, cyclic, accepted, summaries = set(), 0, 0, []
    for component in components:
        if len(component) == 1 and component[0] not in rows[component[0]]:
            continue
        cyclic += 1
        contacts = {j for node in component for j in range(1, width+1)
                    if sum(vertices[node][:j]) == j}
        work['verifier_contact_tests'] += len(component)*width
        summaries.append(dict(vertices=len(component), missing_contacts=sorted(set(range(1, width+1))-contacts)))
        if len(contacts) == width:
            accepted += 1
            retained.update(vertices[node] for node in component)
    assert retained == certificate.retained
    graph_hash, kept_hash = hashlib.sha256(), hashlib.sha256()
    for x, row in zip(vertices, rows):
        graph_hash.update(bytes(x))
        graph_hash.update(struct.pack('>I', len(row)))
        for target in row:
            graph_hash.update(struct.pack('>I', target))
    for x in sorted(retained):
        kept_hash.update(bytes(x))
    return dict(width=width, vertices=len(vertices), edges=sum(map(len, rows)),
                components=len(components), cyclic_components=cyclic,
                contact_components=accepted, retained_prefixes=len(retained),
                recurrent_components=summaries,
                graph_sha256=graph_hash.hexdigest(), retained_sha256=kept_hash.hexdigest())


def independent_cycle(root, work):
    state, path, seen = list(root), [], set()
    while tuple(state) not in seen:
        seen.add(tuple(state))
        path.append(tuple(state))
        _advance(state)
        work['reference_sweeps'] += 1
        work['reference_gates'] += len(root)-1
    assert tuple(state) == root
    return tuple(path)


def erases(root, work):
    state, seen = list(root), set()
    while state and tuple(state) not in seen:
        seen.add(tuple(state))
        work['erasure_sweeps'] += 1
        work['erasure_gates'] += len(state)-1
        _advance(state)
        if state[-1] == 1:
            state.pop()
    return not state


def build_verified(cap, last_width):
    previous, levels, catalogue, work = frozenset({()}), [], [], Counter()
    for width in range(1, last_width+1):
        certificate = extend_prefixes(previous, cap, work=work)
        record = verify_prefix(certificate, previous, work)
        previous = certificate.retained
        orbits = terminal_cycles(previous, work)
        histogram = Counter()
        for orbit in orbits:
            root = min(orbit)
            reference = independent_cycle(root, work)
            assert reference == orbit and all(max(x) <= cap for x in reference)
            assert erases(root, work)
            histogram[len(orbit)] += 1
            catalogue.append(dict(width=width, period=len(orbit), root=root,
                                  terminal_visits=sum(x[-1] for x in orbit)))
        record['cycle_histogram'] = dict(sorted(histogram.items()))
        levels.append(record)
        if not previous:
            break
    assert not previous, 'no extinction certificate within the supplied depth'
    return dict(cap=cap, levels=levels, cycles=catalogue, work=dict(work))


def independent_catalogue(max_width, expected):
    work, records = Counter(), []
    for width in range(1, max_width+1):
        seen, actual = set(), []
        for root in states(width):
            if root in seen:
                continue
            orbit = independent_cycle(root, work)
            seen.update(orbit)
            if all(max(x) <= 4 for x in orbit) and erases(root, work):
                actual.append((len(orbit), min(orbit)))
        wanted = [(row['period'], tuple(row['root'])) for row in expected if row['width'] == width]
        assert sorted(actual) == sorted(wanted)
        records.append(dict(width=width, full_states=len(seen), erodible_capped_cycles=len(actual)))
    return dict(records=records, work=dict(work))


def audit():
    cap_three = build_verified(3, 6)
    assert [(r['width'], r['period']) for r in cap_three['cycles']] == [(1, 1), (2, 2), (3, 5), (4, 5), (5, 5)]
    cap_four = build_verified(4, 25)
    assert max(row['width'] for row in cap_four['cycles']) == 20
    assert max(row['period'] for row in cap_four['cycles']) == 53
    assert tuple((r['width'], r['period'], r['root'], r['terminal_visits'])
                 for r in cap_four['cycles']) == CYCLES
    small = independent_catalogue(12, cap_four['cycles'])
    power_work, power_controls = Counter(), 0
    for _, _, root, _ in CYCLES:
        orbit = independent_cycle(root, power_work)
        period, visits = len(orbit), sum(x[-1] for x in orbit)
        for phase, state in enumerate(orbit):
            duration = 10**80+phase
            laps, remainder = divmod(duration, period)
            expected = laps*visits+sum(orbit[(phase+t) % period][-1] for t in range(remainder))
            result = advance_capped_erodible(state, duration)
            assert result['endpoint'] == orbit[(phase+duration) % period]
            assert result['terminal_visits'] == expected and result['terminal_parity'] == expected % 2
            assert result['primitive_period'] == period
            power_controls += 1
    here = Path(__file__).parent
    sources = ('capped_erodible.py', 'capped_erodible_audit.py', 'capped_erodible_catalogue.py',
               'test_capped_erodible.py', 'capped-erodible-four.md',
               'sector_four_certificate.py', 'snaperz.py', 'scalar_counter.py')
    return dict(scope='All-width classification of erodible cycles with persistent occupancy cap four; no canonical speedup',
                cap_three_control=cap_three, cap_four=cap_four, independent_small_catalogue=small,
                long_power_controls=dict(states=power_controls, duration='10**80+phase',
                                         fixed_index_sweeps=715, reference_work=dict(power_work)),
                source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in sources},
                exploration='Preliminary complete cycle scans through width fourteen, an interrupted capped erasure-path scan after width fourteen, and exploratory prefix graphs informed this certificate. Their costs are not included in the fresh counters.')


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).parent/'results'/'capped-erodible-four.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    four = result['cap_four']
    print(json.dumps(dict(cycles=len(four['cycles']), states=sum(r['period'] for r in four['cycles']),
                          max_width=max(r['width'] for r in four['cycles']),
                          max_period=max(r['period'] for r in four['cycles']),
                          extinction=four['levels'][-1], work=four['work']), indent=2))
