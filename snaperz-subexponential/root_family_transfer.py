"""Exact unary transfers for filtered sector root compositions.

One transfer step adds two physical cells. Counts and growth concern
O_4-prefixed root compositions, not the entire canonical orbit.
"""

from collections import Counter, deque

from balanced_block_filters import DeterministicAutomaton
from joint_sector_filters import PREFIX


def build_transfer(automaton, accepted, *, max_states=50000, max_edges=1000000):
    accepted = sorted(set(accepted))
    if any(type(s) is not int or not 0 <= s < automaton.size for s in accepted):
        raise ValueError('accepting states must be valid state indices')
    if any(type(v) is not int or v < 1 for v in (max_states, max_edges)):
        raise ValueError('positive graph caps required')
    zero, one, q = automaton.zero, automaton.one, automaton.size
    reverse_zero2 = [[] for _ in range(q)]
    for b in range(q):
        reverse_zero2[zero[zero[b]]].append(b)
    initial = ('M', automaton.read(PREFIX))
    vertices, ids, rows = [initial], {initial: 0}, []
    edge_count = 0
    for vertex in vertices:
        following = Counter()
        if vertex[0] == 'M':
            a = one[zero[one[vertex[1]]]]
            choices = [(b, zero[b]) for b in range(q)]
        else:
            _, old_a, old_b, t = vertex
            a = one[one[old_a]]
            choices = [(b, t) for b in reverse_zero2[old_b]]
        for b, t in choices:
            following[('P', a, b, t)] += 1
            if a == b:
                following[('M', t)] += 1
        row = []
        for after, weight in sorted(following.items()):
            if after not in ids:
                if len(vertices) >= max_states:
                    return {'status': 'budget', 'reason': 'transfer state cap',
                            'states_constructed': len(vertices), 'edges_constructed': edge_count}
                ids[after] = len(vertices)
                vertices.append(after)
            if edge_count >= max_edges:
                return {'status': 'budget', 'reason': 'transfer edge cap',
                        'states_constructed': len(vertices), 'edges_constructed': edge_count}
            row.append([ids[after], weight])
            edge_count += 1
        rows.append(sorted(row))
    assert len(vertices) <= q+q**3 and edge_count <= len(vertices)*(q+1)
    return {'status': 'complete', 'automaton': {'zero': list(zero), 'one': list(one), 'start': automaton.start},
            'domain': 'O_4-prefixed aligned-sector root compositions',
            'accepted': accepted, 'vertices': [list(v) for v in vertices], 'rows': rows,
            'initial': 0, 'accepting': [i for i, v in enumerate(vertices) if v[0] == 'M' and v[1] in accepted],
            'base_width': 4, 'width_per_step': 2,
            'work': {'states_constructed': len(vertices), 'edges_constructed': edge_count,
                     'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0, 'blocks_enumerated': 0}}


def _rows(record):
    if record['status'] != 'complete':
        raise ValueError('a complete transfer graph is required')
    return [dict(row) for row in record['rows']]


def verify_transfer(record):
    _rows(record)
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    rebuilt = build_transfer(automaton, record['accepted'], max_states=len(record['vertices'])+1,
                             max_edges=sum(len(row) for row in record['rows'])+1)
    for key in ('status', 'domain', 'vertices', 'rows', 'initial', 'accepting', 'base_width', 'width_per_step'):
        if rebuilt[key] != record[key]:
            raise ValueError('incorrect transfer field: '+key)
    return rebuilt['work']


def _reach(start, rows, allowed=None):
    seen, pending = {start}, deque([start])
    while pending:
        before = pending.popleft()
        for after in rows[before]:
            if after not in seen and (allowed is None or after in allowed):
                seen.add(after)
                pending.append(after)
    return seen


def _productive(record, rows):
    reverse = [[] for _ in rows]
    for s, row in enumerate(rows):
        for t in row:
            reverse[t].append(s)
    reached, pending = set(record['accepting']), deque(record['accepting'])
    while pending:
        target = pending.popleft()
        for source in reverse[target]:
            if source not in reached:
                reached.add(source)
                pending.append(source)
    return reached & _reach(record['initial'], rows)


def _components(rows, active):
    reverse = [[] for _ in rows]
    for s in active:
        for t in rows[s]:
            if t in active:
                reverse[t].append(s)
    seen, order = set(), []
    for root in sorted(active):
        if root in seen:
            continue
        seen.add(root)
        stack = [(root, iter(rows[root]))]
        while stack:
            vertex, following = stack[-1]
            after = next(following, None)
            if after is None:
                stack.pop()
                order.append(vertex)
            elif after in active and after not in seen:
                seen.add(after)
                stack.append((after, iter(rows[after])))
    components, seen = [], set()
    for root in reversed(order):
        if root not in seen:
            component = _reach(root, reverse, active-seen)
            seen |= component
            components.append(component)
    return components


def _walk(rows, start, ends, allowed=None):
    if start in ends:
        return []
    previous, pending = {start: None}, deque([start])
    while pending:
        before = pending.popleft()
        for after in sorted(rows[before]):
            if after in previous or (allowed is not None and after not in allowed):
                continue
            previous[after] = before
            if after in ends:
                path = []
                while previous[after] is not None:
                    before = previous[after]
                    path.append([before, after, 0])
                    after = before
                return list(reversed(path))
            pending.append(after)
    return None


def _polynomial_result(record, rows, active, components):
    membership = {v: i for i, component in enumerate(components) for v in component}
    cyclic = [len(c) > 1 or any(v in rows[v] for v in c) for c in components]
    outgoing, indegree = [set() for _ in components], [0]*len(components)
    for s in active:
        for t in rows[s]:
            if t in active and membership[s] != membership[t]:
                outgoing[membership[s]].add(membership[t])
    for row in outgoing:
        for t in row:
            indegree[t] += 1
    pending = deque(i for i, degree in enumerate(indegree) if degree == 0)
    best = [-1]*len(components)
    best[membership[record['initial']]] = int(cyclic[membership[record['initial']]])
    ordered = []
    while pending:
        s = pending.popleft()
        ordered.append(s)
        for t in outgoing[s]:
            if best[s] >= 0:
                best[t] = max(best[t], best[s]+int(cyclic[t]))
            indegree[t] -= 1
            if indegree[t] == 0:
                pending.append(t)
    assert len(ordered) == len(components)
    maximum = max(best[membership[v]] for v in record['accepting'] if v in active)
    if maximum:
        return {'classification': 'polynomial', 'polynomial_degree': maximum-1,
                'maximum_cyclic_components': maximum}
    lengths = {record['initial']: 0}
    for component in ordered:
        s = next(iter(components[component]))
        if s in lengths:
            for t in rows[s]:
                if t in active:
                    lengths[t] = max(lengths.get(t, -1), lengths[s]+1)
    return {'classification': 'finite_support',
            'maximum_halfwidth': max(lengths[v] for v in record['accepting'] if v in active)}


def analyze_growth(record):
    rows = _rows(record)
    active = _productive(record, rows)
    base = {'productive_vertices': sorted(active), 'canonical_membership': 'not_determined'}
    if record['initial'] not in active:
        return {**base, 'classification': 'zero'}
    components = _components(rows, active)
    base['components'] = [sorted(c) for c in components]
    for component in components:
        for vertex in sorted(component):
            choices = [(t, copy) for t in sorted(rows[vertex]) if t in component
                       for copy in range(rows[vertex][t])]
            if len(choices) < 2:
                continue
            loops = []
            for target, copy in choices[:2]:
                back = _walk(rows, target, {vertex}, component)
                assert back is not None
                loops.append([[vertex, target, copy]]+back)
            entrance = _walk(rows, record['initial'], {vertex}, active)
            exit_path = _walk(rows, vertex, set(record['accepting']), active)
            assert entrance is not None and exit_path is not None
            base_halfwidth = len(entrance)+len(exit_path)
            step = len(loops[0])*len(loops[1])
            return {**base, 'classification': 'exponential', 'entrance': entrance,
                    'closed_walks': loops, 'exit': exit_path,
                    'equalized_repetitions': [len(loops[1]), len(loops[0])],
                    'base_halfwidth': base_halfwidth, 'repeat_halfwidth': step,
                    'physical_width_progression': [4+2*base_halfwidth, 2*step],
                    'survivor_bound': 'at least 2^r at progression index r>=0'}
    return {**base, **_polynomial_result(record, rows, active, components)}


def _check_walk(rows, start, walk):
    current = start
    for source, target, copy in walk:
        if source != current or target not in rows[source] or type(copy) is not int or not 0 <= copy < rows[source][target]:
            raise ValueError('invalid weighted walk edge')
        current = target
    return current


def verify_growth(record, report):
    verify_transfer(record)
    rows = _rows(record)
    active = _productive(record, rows)
    if report['productive_vertices'] != sorted(active) or report['canonical_membership'] != 'not_determined':
        raise ValueError('incorrect productive set or membership claim')
    if report['classification'] == 'exponential':
        vertex = _check_walk(rows, record['initial'], report['entrance'])
        loops = report['closed_walks']
        if len(loops) != 2 or any(not loop or _check_walk(rows, vertex, loop) != vertex for loop in loops):
            raise ValueError('two nonempty closed walks required')
        if loops[0][0] == loops[1][0]:
            raise ValueError('closed walks must have distinct first edges')
        if _check_walk(rows, vertex, report['exit']) not in record['accepting']:
            raise ValueError('exit does not accept')
        halfwidth = len(report['entrance'])+len(report['exit'])
        step = len(loops[0])*len(loops[1])
        if (report['equalized_repetitions'], report['base_halfwidth'], report['repeat_halfwidth'],
                report['physical_width_progression']) != (
                [len(loops[1]), len(loops[0])], halfwidth, step, [4+2*halfwidth, 2*step]):
            raise ValueError('incorrect equalization or width progression')
        return {'classification': 'exponential', 'physical_width_progression': [4+2*halfwidth, 2*step]}
    expected = analyze_growth(record)
    if report != expected:
        raise ValueError('incorrect nonexponential component certificate')
    return {k: report[k] for k in ('classification', 'polynomial_degree', 'maximum_halfwidth') if k in report}


def construct_growth_survivor(record, report, choices):
    verify_growth(record, report)
    if report['classification'] != 'exponential':
        raise ValueError('an exponential-family certificate is required')
    choices = list(choices)
    if any(type(bit) is not int or bit not in (0, 1) for bit in choices):
        raise ValueError('binary loop choices required')
    walk = list(report['entrance'])
    for bit in choices:
        walk += report['closed_walks'][bit]*report['equalized_repetitions'][bit]
    walk += report['exit']
    assert _check_walk(_rows(record), record['initial'], walk) in record['accepting']
    parts, length = [], 0
    for _, target, _ in walk:
        length += 1
        if record['vertices'][target][0] == 'M':
            parts.append(length)
            length = 0
    assert not length
    physical = PREFIX+tuple(x for j in parts for x in (1, 2*j-1)+(0,)*(2*j-2))
    expected = report['physical_width_progression'][0]+len(choices)*report['physical_width_progression'][1]
    assert len(physical) == expected
    return {'source': physical, 'parts': parts, 'width': expected,
            'canonical_membership': 'not_determined'}


def count_sequence(record, maximum_halfwidth, *, max_updates=2000000):
    if type(maximum_halfwidth) is not int or maximum_halfwidth < 0 or type(max_updates) is not int or max_updates < 1:
        raise ValueError('nonnegative half-width and positive update cap required')
    rows = _rows(record)
    active, accepting = _productive(record, rows), set(record['accepting'])
    current = {record['initial']: 1} if record['initial'] in active else {}
    counts = [int(record['initial'] in accepting)]
    terminal = list(counts)
    updates = 0
    for m in range(1, maximum_halfwidth+1):
        following, last_one = Counter(), 0
        for s, number in current.items():
            for t, weight in rows[s].items():
                if t not in active:
                    continue
                updates += 1
                if updates > max_updates:
                    return {'status': 'budget', 'completed_halfwidth': m-1,
                            'counts': counts, 'terminal_one_counts': terminal, 'integer_updates': updates}
                value = number*weight
                following[t] += value
                if record['vertices'][s][0] == 'M' and t in accepting:
                    last_one += value
        current = following
        counts.append(sum(current.get(v, 0) for v in accepting))
        terminal.append(last_one)
    return {'status': 'complete', 'counts': counts, 'terminal_one_counts': terminal, 'integer_updates': updates}


def powered_count(record, halfwidth, *, max_products=2000000):
    if type(halfwidth) is not int or halfwidth < 0 or type(max_products) is not int or max_products < 1:
        raise ValueError('nonnegative half-width and positive product cap required')
    rows = _rows(record)
    scope = {'physical_width': 4+2*halfwidth, 'canonical_membership': 'not_determined'}
    active, accepting = _productive(record, rows), set(record['accepting'])
    if record['initial'] not in active:
        return {**scope, 'status': 'complete', 'count': 0, 'terminal_one_count': 0, 'integer_products': 0}
    if not halfwidth:
        value = int(record['initial'] in accepting)
        return {**scope, 'status': 'complete', 'count': value, 'terminal_one_count': value, 'integer_products': 0}
    matrix = {s: {t: w for t, w in rows[s].items() if t in active} for s in active}
    vector, exponent, products = {record['initial']: 1}, halfwidth-1, 0

    def multiply_vector(vector, matrix):
        nonlocal products
        result = Counter()
        for s, a in vector.items():
            for t, b in matrix[s].items():
                products += 1
                if products > max_products:
                    raise OverflowError
                result[t] += a*b
        return dict(result)

    try:
        while exponent:
            if exponent & 1:
                vector = multiply_vector(vector, matrix)
            exponent //= 2
            if exponent:
                matrix = {s: multiply_vector(row, matrix) for s, row in matrix.items()}
        count = terminal = 0
        for s, number in vector.items():
            for t, weight in rows[s].items():
                if t in accepting:
                    products += 1
                    if products > max_products:
                        raise OverflowError
                    count += number*weight
                    if record['vertices'][s][0] == 'M':
                        terminal += number*weight
    except OverflowError:
        return {**scope, 'status': 'budget', 'reason': 'integer multiplication cap', 'integer_products': products}
    return {**scope, 'status': 'complete', 'count': count, 'terminal_one_count': terminal, 'integer_products': products}


def two_anchor_only_filter():
    """A DFA for (10)* union 10 1* 0*, not a sound canonical classifier."""
    # First factor recognizes 10 1* 0*: prefix states 0,1; one-run 2;
    # zero-run 3; rejecting sink 4. Second recognizes (10)*.
    factor_zero, factor_one = (4, 2, 3, 3, 4), (1, 4, 2, 4, 4)
    alternating_zero, alternating_one = (2, 0, 2), (1, 2, 2)
    pairs, ids, zero, one = [(0, 0)], {(0, 0): 0}, [], []
    for a, b in pairs:
        for table, first, second in ((zero, factor_zero, alternating_zero),
                                     (one, factor_one, alternating_one)):
            after = first[a], second[b]
            if after not in ids:
                ids[after] = len(pairs)
                pairs.append(after)
            table.append(ids[after])
    accepted = {i for i, (a, b) in enumerate(pairs) if a in (2, 3) or b == 0}
    return DeterministicAutomaton(tuple(zero), tuple(one)), accepted
