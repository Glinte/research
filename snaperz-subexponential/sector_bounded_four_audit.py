"""Independent local-certificate verification and capped-sector census.

The verifier uses flux equations, bitset reachability and mass balances.
It does not call the generator's graph, SCC or outgoing-profile routines.
"""

from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

from local_score_obstruction import sector
from scalar_counter import _advance
from sector_bounded_four import recognize, advance, dyck_background
from sector_four_certificate import build_certificate


def reference_pair(left, right):
    return (left == 0 and right in (0, 2, 4)) or (left in (1, 3) and right in (1, 3))


def reference_graph(width, flux, masks, offset, head, work):
    period = len(flux)
    vertices = []
    for phase in range(period):
        for word in product(range(5), repeat=width):
            if not masks[phase] & (1 << word[0]):
                continue
            if head:
                if word[0] not in ((1, 3) if phase % 2 == 0 else (2, 4)):
                    continue
                if any(sum(word[:j]) < j for j in range(1, width+1)):
                    continue
            if any(not reference_pair(word[j], word[j+1]) for j in range(width-1)
                   if (offset+j+phase) % 2 == 0):
                continue
            vertices.append((phase, word))
    lookup = {vertex: i for i, vertex in enumerate(vertices)}
    rows = []
    for phase, word in vertices:
        targets = set()
        for neighbour in range(5):
            work['neighbour_trials'] += 1
            if ((offset+width-1+phase) % 2 == 0
                    and not reference_pair(word[-1], neighbour)):
                continue
            incoming, output = flux[phase], []
            for j in range(width):
                work['flux_gate_checks'] += 1
                effective = word[j]+incoming
                if effective < 0:
                    break
                right = word[j+1] if j+1 < width else neighbour
                outgoing = 0 if effective == 0 else -right if effective == 1 else 1
                output.append(effective-outgoing)
                incoming = outgoing
            if len(output) == width:
                target = lookup.get(((phase+1) % period, tuple(output)))
                if target is not None:
                    targets.add(target)
        rows.append(tuple(sorted(targets)))
    return tuple(vertices), tuple(rows)


def bit_indices(bits):
    while bits:
        lowest = bits & -bits
        yield lowest.bit_length()-1
        bits ^= lowest


def reference_traces(vertices, rows, output_width, work):
    size = len(vertices)
    direct = [sum(1 << target for target in row) for row in rows]
    reachable = [row | (1 << node) for node, row in enumerate(direct)]
    for pivot in range(size):
        bit, continuation = 1 << pivot, reachable[pivot]
        for node in range(size):
            work['reachability_row_tests'] += 1
            if reachable[node] & bit:
                reachable[node] |= continuation
                work['reachability_row_unions'] += 1
    remaining, components = (1 << size)-1, []
    while remaining:
        root = (remaining & -remaining).bit_length()-1
        component = sum(1 << node for node in bit_indices(reachable[root] & remaining)
                        if reachable[node] & (1 << root))
        remaining &= ~component
        if component.bit_count() > 1 or direct[root] & (1 << root):
            components.append(component)
    traces, checks = set(), 0
    for component in components:
        internal = [row & component for row in direct]
        for start in bit_indices(component):
            first = vertices[start][1][:output_width]
            labels, frontier = [first], 1 << start
            for offset in range(1, 13):
                following = 0
                for node in bit_indices(frontier):
                    following |= internal[node]
                    work['path_relation_unions'] += 1
                frontier = following
                possible = {vertices[node][1][:output_width] for node in bit_indices(frontier)}
                assert len(possible) == 1
                label = possible.pop()
                checks += 1
                if offset < 12:
                    labels.append(label)
                else:
                    assert label == first
            if vertices[start][0] == 0:
                traces.add(tuple(labels))
    stats = dict(vertices=size, edges=sum(map(len, rows)), cyclic_components=len(components),
                 recurrent_vertices=sum(c.bit_count() for c in components),
                 path_label_checks=checks, phase_zero_traces=len(traces))
    return traces, stats


def reference_profile(trace, incoming, spatial_offset):
    flux, masks = [], []
    width = len(trace[0])
    for phase in range(12):
        before, after = trace[phase], trace[(phase+1) % 12]
        outgoing = incoming[phase]+sum(before)-sum(after)
        into_last = incoming[phase]+sum(before[:-1])-sum(after[:-1])
        effective = before[-1]+into_last
        assert effective >= 0
        assert (effective == 0 and outgoing == 0 or effective == 1 and -4 <= outgoing <= 0
                or effective >= 2 and outgoing == 1)
        values = set(range(5))
        if (spatial_offset+width-1+phase) % 2 == 0:
            values = {value for value in values if reference_pair(before[-1], value)}
        if effective == 1:
            values &= {-outgoing}
        assert values
        flux.append(outgoing)
        masks.append(sum(1 << value for value in values))
    return tuple(flux), tuple(masks), (spatial_offset+width) % 2


def verify_certificate(certificate):
    assert (certificate['period'], certificate['cap'], certificate['head_lookahead'],
            certificate['spatial_lookahead']) == (12, 4, 4, 3)
    profiles = tuple((tuple(f), tuple(m), o) for f, m, o in certificate['profiles'])
    assert len(set(profiles)) == len(profiles)
    lookup = {profile: i for i, profile in enumerate(profiles)}
    work = Counter()
    vertices, rows = reference_graph(4, (0, 0), (31, 31), 0, True, work)
    head_traces, stats = reference_traces(vertices, rows, 3, work)
    assert stats == certificate['head_stats']
    declared_head = {tuple(tuple(cell) for cell in trace) for trace in certificate['head_traces']}
    assert head_traces == declared_head
    initial = {lookup[reference_profile(trace, (0,)*12, 0)] for trace in head_traces}
    assert initial == set(certificate['initial_profiles'])
    checked, edges, totals = set(), {}, Counter(stats)
    for record in certificate['records']:
        index = record['profile']
        assert index not in checked
        checked.add(index)
        flux, masks, offset = profiles[index]
        assert len(flux) == len(masks) == 12 and offset in (0, 1)
        assert all(-4 <= value <= 1 for value in flux) and all(0 < mask <= 31 for mask in masks)
        vertices, rows = reference_graph(3, flux, masks, offset, False, work)
        traces, stats = reference_traces(vertices, rows, 1, work)
        assert stats == {key: record[key] for key in stats}
        declared = {tuple((value,) for value in edge['trace']) for edge in record['transitions']}
        assert traces == declared and len(traces) == len(record['transitions'])
        edges[index] = []
        for edge in record['transitions']:
            trace = tuple((value,) for value in edge['trace'])
            target = lookup[reference_profile(trace, flux, offset)]
            assert target == edge['target']
            edges[index].append(target)
        totals.update(stats)
    assert checked == set(range(len(profiles)))
    reachable, pending = set(initial), list(initial)
    while pending:
        for target in edges[pending.pop()]:
            if target not in reachable:
                reachable.add(target)
                pending.append(target)
    assert reachable == checked
    return dict(status='verified', profiles=len(profiles), graph_totals=dict(totals),
                independent_verifier_work=dict(work))


def capped_aligned(width):
    pairs = ((0, 0), (0, 2), (0, 4), (1, 1), (1, 3), (3, 1), (3, 3))
    def visit(word, mass):
        if len(word) == width:
            if mass == width:
                yield word
            return
        for a, b in pairs:
            total = mass+a+b
            if mass+a >= len(word)+1 and len(word)+2 <= total <= width:
                yield from visit(word+(a, b), total)
    yield from visit((), 0)


def capped_census(width):
    domain = set(capped_aligned(width))
    following, work = {}, Counter()
    for root in domain:
        assert sector(root) == 0
        source = list(root)
        for _ in range(2):
            _advance(source)
            work['reference_sweeps'] += 1
            work['reference_gates'] += width-1
            if max(source) > 4:
                following[root] = None
                break
        else:
            target = tuple(source)
            assert target in domain
            following[root] = target
    periods, histogram = {}, Counter()
    for root in domain:
        if root in periods:
            continue
        path, positions, current = [], {}, root
        while current is not None and current not in periods and current not in positions:
            positions[current] = len(path)
            path.append(current)
            current = following[current]
        if current in positions:
            assert positions[current] == 0  # Injectivity of the partial A^2 map.
            period = 2*len(path)
            histogram[period] += 1
        else:
            period = periods.get(current, 0)
            assert period == 0
        periods.update({state: period for state in path})
    recognizer_work, accepted = {}, 0
    for root in domain:
        form = recognize(root, recognizer_work)
        assert (form is not None) == bool(periods[root])
        if form is not None:
            accepted += 1
            assert form.period == periods[root]
    assert accepted == sum(p//2*number for p, number in histogram.items())
    return dict(width=width, capped_aligned_inputs=len(domain), accepted_aligned_states=accepted,
                primitive_cycle_counts=dict(sorted(histogram.items())),
                partial_graph_work=dict(work), recognizer_work=recognizer_work)


def dyck_paths(size):
    def visit(path, up, down):
        if down == size:
            yield path
            return
        if up < size:
            yield from visit(path+(1,), up+1, down)
        if down < up:
            yield from visit(path+(-1,), up, down+1)
    yield from visit((), 0, 0)


def background_controls():
    from math import comb
    totals = Counter()
    for size in range(1, 8):
        words = set()
        for path in dyck_paths(size):
            root = dyck_background(path)
            assert len(root) == 12*size and sector(root) == 0
            assert root not in words
            words.add(root)
            source, heads = list(root), []
            for phase in range(4):
                heads.append(source[0])
                assert max(source) <= 4 and source[-1] == 0
                assert sector(source) == phase % 2
                _advance(source)
                totals['source_sweeps'] += 1
                totals['source_gates'] += len(source)-1
            assert tuple(source) == root and heads == [1, 4, 3, 2]
        assert len(words) == comb(2*size, size)//(size+1)
        totals['distinct_four_cycles'] += len(words)
    root = dyck_background((1,)*1000+(-1,)*1000)
    duration = 10**100+7
    result = advance(root, duration)
    reference = list(root)
    for _ in range(duration % 4):
        _advance(reference)
    assert result['endpoint'] == tuple(reference) and result['terminal_visits'] == 0
    assert result['primitive_period'] == 4
    return dict(small_dyck_family=dict(totals), large_width=len(root), duration=duration,
                large_construction=result['construction'], large_validation_sweeps=duration % 4,
                large_validation_gates=(duration % 4)*(len(root)-1))


def cap_five_controls():
    result = []
    for root in ((1, 1, 3, 1, 0, 2, 0, 2, 0, 0),
                 (1, 1, 3, 1, 0, 2, 0, 2, 1, 1, 0, 0)):
        source, orbit, first_five = list(root), [], None
        while not orbit or tuple(source) != root:
            assert sector(source) == len(orbit) % 2
            if max(source) == 5 and first_five is None:
                first_five = len(orbit)
            orbit.append(tuple(source))
            _advance(source)
        assert max(map(max, orbit)) == 5 and len(orbit) in (30, 60)
        work = {}
        assert recognize(root, work) is None
        result.append(dict(initial=root, period=len(orbit), first_occupancy_five=first_five,
                           source_sweeps=len(orbit), source_gates=len(orbit)*(len(root)-1),
                           recognizer_work=work))
    return result


def main():
    here = Path(__file__).parent
    certificate = build_certificate()
    # Round-trip through its saved interchange format before verification.
    data = json.dumps(certificate, indent=2)+'\n'
    certificate = json.loads(data)
    verification = verify_certificate(certificate)
    census = [capped_census(width) for width in range(2, 19, 2)]
    sources = ('sector_four_certificate.py', 'sector_bounded_four.py',
               'sector_bounded_four_audit.py', 'test_sector_bounded_four.py',
               'sector-bounded-four.md', 'local_score_obstruction.py',
               'sixteen_section.py', 'snaperz.py', 'scalar_counter.py')
    result = dict(scope='All-width computer-assisted cap-four sector theorem; not a canonical counter',
                  certificate_verification=verification, finite_census=census,
                  background_controls=background_controls(), cap_five_controls=cap_five_controls(),
                  preliminary_work='Exploratory sector censuses through width 22 and local-graph probes preceded this fresh audit; those costs are not included below.',
                  certificate_sha256=hashlib.sha256(data.encode()).hexdigest(),
                  source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                                 for name in sources})
    (here/'results'/'sector-four-certificate.json').write_text(data)
    (here/'results'/'sector-bounded-four.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(verification=verification,
                         census_inputs=sum(row['capped_aligned_inputs'] for row in census),
                         accepted_inputs=sum(row['accepted_aligned_states'] for row in census),
                         largest_census=census[-1], backgrounds=result['background_controls'],
                         cap_five=result['cap_five_controls']), indent=2))


if __name__ == '__main__':
    main()
