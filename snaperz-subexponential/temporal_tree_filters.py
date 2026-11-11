"""Joint inverse histories of hierarchical masses and boundary words.

Context-conditioned subtree counts use initial light cones, not independent
space-time guesses. Root-seeded closure has exp(O((b+h+1) log(n+1))) bit
cost. Projection adds the cost of reading supplied tables. Canonical
representability is unproved.
"""

from collections import defaultdict
from arithmetic_return_family import inverse_sweep
from hierarchical_mass_filters import _flux, _join, _node_feature, features, interval_tree, validate_tree


class TemporalTreeLimit(Exception):
    def __init__(self, work):
        self.work = dict(work)
        super().__init__('temporal-tree work cap reached; projection incomplete')


def history_features(state, tree, boundary, horizon):
    if type(horizon) is not int or horizon < 0:
        raise ValueError('nonnegative history horizon required')
    rows = []
    state = tuple(state)
    for t in range(horizon+1):
        rows.append(features(state, tree, boundary))
        if t < horizon:
            state = inverse_sweep(state)
    return [tuple(word) for word in zip(*rows)]


def cone_history(tree, index, boundary, steps, left, right, outside_left, outside_right, charge=None):
    """Features at inverse times 0..steps from masses and initial cut cones.

    Child summaries keep at least b+steps cells at each end. For a leaf,
    left is its own summary and right is None. Outside words have length
    min(steps, distance to the physical boundary).
    """
    node, width = tree[index], tree[-1].hi
    if (len(outside_left) != min(steps, node.lo)
            or len(outside_right) != min(steps, width-node.hi)):
        raise ValueError('outside words must cover the prescribed cone')
    known = {}

    def put(position, value):
        if position in known:
            assert known[position] == value
        known[position] = value

    def add_summary(summary, block):
        for j, value in enumerate(summary[2]):
            put(block.lo+j, value)
        for j, value in enumerate(summary[3]):
            put(block.hi-len(summary[3])+j, value)

    for j, value in enumerate(outside_left, node.lo-len(outside_left)):
        put(j, value)
    for j, value in enumerate(outside_right, node.hi):
        put(j, value)
    if right is None:
        add_summary(left, node)
        masses = [left[0]]
    else:
        add_summary(left, tree[node.left])
        add_summary(right, tree[node.right])
        masses = [left[0], right[0]]

    def edge_flux(cut):
        if charge is not None:
            charge('cone_flux_evaluations')
        if cut == 0 or cut == width:
            return 0
        return _flux(known[cut-1], known[cut])

    result = []
    for t in range(steps+1):
        if right is None:
            result.append((known[node.lo],))
        else:
            b = min(boundary, node.length)
            result.append((masses[0], masses[1],
                           tuple(known[j] for j in range(node.lo, node.lo+b)),
                           tuple(known[j] for j in range(node.hi-b, node.hi))))
        if t == steps:
            break
        if right is not None:
            incoming, middle, outgoing = (edge_flux(c) for c in
                                           (node.lo, tree[node.left].hi, node.hi))
            masses = [masses[0]+incoming-middle, masses[1]+middle-outgoing]
        # A known cell survives one more layer only when its entire
        # radius-one neighborhood is known, or ends at a physical wall.
        following = {}
        for j, value in known.items():
            if (j == 0 or j-1 in known) and (j == width-1 or j+1 in known):
                following[j] = value+edge_flux(j)-edge_flux(j+1)
        known = following
    return tuple(result)


def temporal_projection(tree, boundary, horizon, tables, work_cap=None):
    width = validate_tree(tree)
    if (any(type(v) is not int or v < 0 for v in (boundary, horizon))
            or len(tables) != len(tree)
            or work_cap is not None and (type(work_cap) is not int or work_cap < 1)):
        raise ValueError('valid boundary, horizon, tables, and optional positive cap required')
    domains = [set() for _ in range(width)]
    for node, table in zip(tree, tables):
        for word in table:
            if len(word) != horizon+1:
                raise ValueError('invalid temporal feature length')
            for row in word:
                if node.length == 1:
                    if len(row) != 1 or type(row[0]) is not int or not 0 <= row[0] <= width:
                        raise ValueError('invalid leaf history')
                elif (len(row) != 4 or any(type(v) is not int or not 0 <= v <= width for v in row[:2])
                      or any(len(part) != min(boundary, node.length)
                             or any(type(v) is not int or not 0 <= v <= width for v in part)
                             for part in row[2:])):
                    raise ValueError('invalid internal history')
            if node.length == 1:
                domains[node.lo].add(word[0][0])
    domains = [tuple(sorted(values)) for values in domains]
    initial_allowed = [{word[0] for word in table} for table in tables]
    reach = horizon+1
    keep = boundary+reach
    memo, edges, leaf_images = {}, {}, {}
    prefix_index, suffix_index = {}, {}
    work = {'static_support_candidates': 0, 'static_support_edges': 0,
            'context_calls': 0, 'interface_guesses': 0, 'candidate_tests': 0,
            'boundary_index_entries': 0,
            'cone_flux_evaluations': 0, 'live_edges': 0,
            'mass_context_rejections': 0}

    def charge(kind):
        work[kind] += 1
        if work_cap is not None and sum(work.values()) > work_cap:
            raise TemporalTreeLimit(work)

    # Obtain necessary static support first, including global Catalan
    # completion. This is counted work, not a supplied positive dataset.
    # Interface guesses then use compatible boundary words from actual
    # static subtree pairs, rather than independent leaf-value products.
    support, support_edges = [], []
    for index, node in enumerate(tree):
        current, combinations = set(), defaultdict(list)
        if node.length == 1:
            for value in domains[node.lo]:
                charge('static_support_candidates')
                current.add((value, max(0, 1-value), (value,), (value,)))
        else:
            for left in support[node.left]:
                for right in support[node.right]:
                    charge('static_support_candidates')
                    if left[0]+right[0] > width:
                        continue
                    combined = _join(left, right, tree[node.left].length, keep)
                    if _node_feature(node, combined, left[0], boundary) not in initial_allowed[index]:
                        continue
                    current.add(combined)
                    combinations[combined].append((left, right))
        support.append(current)
        support_edges.append(dict(combinations))
    live_support = [set() for _ in tree]
    live_support[-1] = {s for s in support[-1] if s[0] == width and s[1] == 0}
    interfaces = [set() for _ in tree]
    for index in range(len(tree)-1, -1, -1):
        node = tree[index]
        if node.length == 1:
            domains[node.lo] = tuple(sorted(s[0] for s in live_support[index]))
            continue
        left_size = min(reach, tree[node.left].length)
        right_size = min(reach, tree[node.right].length)
        for combined in live_support[index]:
            for left, right in support_edges[index][combined]:
                charge('static_support_edges')
                live_support[node.left].add(left)
                live_support[node.right].add(right)
                interfaces[index].add((left[3][-left_size:], right[2][:right_size]))

    def solve(index, outside_left, outside_right):
        key = (index, outside_left, outside_right)
        if key in memo:
            return key, memo[key]
        charge('context_calls')
        # Ancestor interfaces can otherwise assemble a context from many
        # individually realizable strips whose combined mass exceeds n.
        # Such a context belongs to no full state. Reject it before any
        # further recursive assembly, keeping every candidate context's
        # mass at most 2n and every expanded context's mass at most n.
        if sum(outside_left)+sum(outside_right) > width:
            charge('mass_context_rejections')
            for mapping in (memo, edges, leaf_images, prefix_index, suffix_index):
                mapping[key] = {}
            return key, memo[key]
        node = tree[index]
        counts, choices, leaf_tags = defaultdict(int), defaultdict(list), {}
        if node.length == 1:
            for value in domains[node.lo]:
                charge('candidate_tests')
                summary = (value, max(0, 1-value), (value,), (value,))
                word = cone_history(tree, index, boundary, reach, summary, None,
                                    outside_left, outside_right, charge)
                if word[:-1] in tables[index]:
                    counts[summary] = 1
                    leaf_tags[summary] = word[1:]
        else:
            left_node = tree[node.left]
            for left_end, right_start in sorted(interfaces[index]):
                charge('interface_guesses')
                left_right = (right_start+outside_right)[:reach]
                right_left = (outside_left+left_end)[-reach:]
                left_key, _ = solve(node.left, outside_left, left_right)
                right_key, _ = solve(node.right, right_left, outside_right)
                for left, left_count in suffix_index[left_key].get(left_end, ()):
                    for right, right_count in prefix_index[right_key].get(right_start, ()):
                        charge('candidate_tests')
                        if left[0]+right[0] > width:
                            continue
                        summary = _join(left, right, left_node.length, keep)
                        if summary not in live_support[index]:
                            continue
                        if _node_feature(node, summary, left[0], boundary) not in initial_allowed[index]:
                            continue
                        word = cone_history(tree, index, boundary, reach, left, right,
                                            outside_left, outside_right, charge)
                        if word[:-1] not in tables[index]:
                            continue
                        counts[summary] += left_count*right_count
                        choices[summary].append((left_key, left, right_key, right, word[1:]))
        memo[key] = dict(counts)
        edges[key] = dict(choices)
        leaf_images[key] = leaf_tags
        prefixes, suffixes = defaultdict(list), defaultdict(list)
        size = min(reach, node.length)
        for summary, count in counts.items():
            charge('boundary_index_entries')
            prefixes[summary[2][:size]].append((summary, count))
            suffixes[summary[3][-size:]].append((summary, count))
        prefix_index[key], suffix_index[key] = dict(prefixes), dict(suffixes)
        return key, memo[key]

    root_key, root_counts = solve(len(tree)-1, (), ())
    valid = {summary: count for summary, count in root_counts.items()
             if summary[0] == width and summary[1] == 0}
    image = [set() for _ in tree]
    stack = [(root_key, summary) for summary in valid]
    seen = set()
    while stack:
        key, summary = stack.pop()
        if (key, summary) in seen:
            continue
        seen.add((key, summary))
        index = key[0]
        if tree[index].length == 1:
            charge('live_edges')
            image[index].add(leaf_images[key][summary])
            continue
        for left_key, left, right_key, right, tag in edges[key][summary]:
            charge('live_edges')
            image[index].add(tag)
            stack.extend(((left_key, left), (right_key, right)))
    return {'states': sum(valid.values()),
            'terminal_states': sum(c for s, c in valid.items() if s[3][-1] == 1),
            'image_tables': image, 'summary_nodes': sum(len(c) for c in memo.values()),
            'summary_edges': sum(len(rows) for mapping in edges.values() for rows in mapping.values()),
            'coaccessible_nodes': len(seen), **work, 'work_units': sum(work.values())}


def temporal_closure(width, boundary=0, horizon=0, shape='balanced',
                     work_cap=None, round_cap=None, stop_above=None):
    tree = interval_tree(width, shape)
    if any(type(v) is not int or v < 0 for v in (boundary, horizon)):
        raise ValueError('nonnegative boundary and history horizon required')
    for cap in (work_cap, round_cap, stop_above):
        if cap is not None and (type(cap) is not int or cap < 1):
            raise ValueError('positive optional caps required')
    root = (width,)+(0,)*(width-1)
    tables = [{word} for word in history_features(root, tree, boundary, horizon)]
    common = {'width': width, 'boundary': boundary, 'horizon': horizon, 'shape': shape,
              'seed_inverse_sweeps': horizon, 'seed_gate_evaluations': horizon*(width-1)}
    rounds, work = [], 0
    while round_cap is None or len(rounds) < round_cap:
        remaining = None if work_cap is None else work_cap-work
        if remaining is not None and remaining < 1:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap',
                    'rounds': rounds, 'attempted_work_units': work}
        try:
            result = temporal_projection(tree, boundary, horizon, tables, remaining)
        except TemporalTreeLimit as error:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap', 'rounds': rounds,
                    'attempted_work_units': work+sum(error.work.values())}
        work += result['work_units']
        added = sum(len(new-old) for old, new in zip(tables, result['image_tables']))
        rounds.append({k: v for k, v in result.items() if k != 'image_tables'})
        rounds[-1].update(new_entries=added, table_entries=sum(map(len, tables)))
        summary = {**common, 'states': result['states'], 'terminal_states': result['terminal_states'],
                   'rounds': rounds, 'total_work_units': work}
        if stop_above is not None and result['states'] > stop_above:
            return {**summary, 'status': 'domain_threshold', 'threshold': stop_above,
                    'domain_is_closed': added == 0}
        if added == 0:
            return {**summary, 'status': 'complete', 'tables': tables,
                    'canonical_exactness': 'requires_temporal_tree_representation_promise'}
        for table, projected in zip(tables, result['image_tables']):
            table.update(projected)
    return {**common, 'status': 'incomplete', 'reason': 'round_cap',
            'rounds': rounds, 'attempted_work_units': work}
