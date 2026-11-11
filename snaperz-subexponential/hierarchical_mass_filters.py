"""Exact counts and inverse-image projections for hierarchical mass filters.

Each node of an ordered interval tree records its two child masses and
optional boundary words. The inverse sweep is a local flux rule, so
summary composition and boundary contexts suffice for exact projection.
Root-seeded closure needs no precomputed orbit. Its completed counts are
canonical only under the stated representation promise.
"""

from collections import defaultdict
from dataclasses import dataclass


@dataclass(frozen=True)
class Node:
    lo: int
    hi: int
    left: int | None = None
    right: int | None = None

    @property
    def length(self):
        return self.hi-self.lo


class TreeProjectionLimit(Exception):
    def __init__(self, candidates, contexts, fluxes):
        self.candidates, self.contexts, self.fluxes = candidates, contexts, fluxes
        super().__init__('hierarchical-filter work cap reached; projection incomplete')


def interval_tree(width, shape='balanced'):
    if type(width) is not int or width < 1 or shape not in ('balanced', 'left', 'right'):
        raise ValueError('positive width and balanced, left, or right shape required')
    nodes = []

    def build(lo, hi):
        if hi-lo == 1:
            node = Node(lo, hi)
        else:
            mid = ((lo+hi)//2 if shape == 'balanced' else hi-1 if shape == 'left' else lo+1)
            left, right = build(lo, mid), build(mid, hi)
            node = Node(lo, hi, left, right)
        nodes.append(node)
        return len(nodes)-1

    build(0, width)
    return tuple(nodes)


def validate_tree(tree):
    if not tree:
        raise ValueError('nonempty interval tree required')
    width = tree[-1].hi
    if tree[-1].lo != 0 or width < 1 or len(tree) != 2*width-1:
        raise ValueError('tree must cover every position exactly once')
    parents = [0]*len(tree)
    for i, node in enumerate(tree):
        if not 0 <= node.lo < node.hi <= width:
            raise ValueError('invalid node interval')
        if node.length == 1:
            if node.left is not None or node.right is not None:
                raise ValueError('leaf has children')
            continue
        if any(type(j) is not int or not 0 <= j < i for j in (node.left, node.right)):
            raise ValueError('children must precede their parent')
        left, right = tree[node.left], tree[node.right]
        if (left.lo, left.hi, right.hi) != (node.lo, right.lo, node.hi):
            raise ValueError('children must partition the parent interval')
        parents[node.left] += 1
        parents[node.right] += 1
    if parents != [1]*(len(tree)-1)+[0]:
        raise ValueError('every nonroot node must have exactly one parent')
    return width


def features(state, tree, boundary=0):
    width = validate_tree(tree)
    if (len(state) != width or type(boundary) is not int or boundary < 0
            or any(type(v) is not int or not 0 <= v <= width for v in state)):
        raise ValueError('valid state width, occupancies, and boundary span required')
    result = []
    for node in tree:
        if node.length == 1:
            result.append((state[node.lo],))
        else:
            mid = tree[node.left].hi
            b = min(boundary, node.length)
            result.append((sum(state[node.lo:mid]), sum(state[mid:node.hi]),
                           tuple(state[node.lo:node.lo+b]), tuple(state[node.hi-b:node.hi])))
    return result


def _join(left, right, left_length, keep):
    mass_l, deficit_l, prefix_l, suffix_l = left
    mass_r, deficit_r, prefix_r, suffix_r = right
    return (mass_l+mass_r, max(deficit_l, left_length-mass_l+deficit_r),
            (prefix_l+prefix_r)[:keep], (suffix_l+suffix_r)[-keep:])


def _node_feature(node, summary, left_mass, boundary):
    if node.length == 1:
        return (summary[0],)
    return (left_mass, summary[0]-left_mass,
            summary[2][:boundary], summary[3][-boundary:] if boundary else ())


def _flux(left, right):
    if left is None or right is None:
        return 0
    return left*int(right == 0)-int(left > 0)


def tree_projection(tree, boundary, tables, work_cap=None):
    """Count the accepted Catalan states and project their inverse images.

    Summaries retain mass, maximum prefix deficit, and b+1 boundary cells.
    Downward contexts carry the two outside input cells. Only coaccessible
    combinations contribute output features.
    """
    width = validate_tree(tree)
    if (type(boundary) is not int or boundary < 0 or len(tables) != len(tree)
            or work_cap is not None and (type(work_cap) is not int or work_cap < 1)):
        raise ValueError('valid boundary span, tables, and optional positive cap required')
    for node, table in zip(tree, tables):
        for row in table:
            if node.length == 1:
                if len(row) != 1 or type(row[0]) is not int or not 0 <= row[0] <= width:
                    raise ValueError('invalid leaf feature')
            elif (len(row) != 4 or any(type(v) is not int or not 0 <= v <= width for v in row[:2])
                  or any(len(word) != min(boundary, node.length)
                         or any(type(v) is not int or not 0 <= v <= width for v in word)
                         for word in row[2:])):
                raise ValueError('invalid internal feature')
    keep = boundary+1
    counts, edges = [], []
    candidates = contexts = fluxes = 0
    summary_nodes = edge_count = 0

    def budget():
        if work_cap is not None and candidates+contexts+fluxes > work_cap:
            raise TreeProjectionLimit(candidates, contexts, fluxes)

    def flux(left, right):
        nonlocal fluxes
        fluxes += 1
        budget()
        return _flux(left, right)

    for i, node in enumerate(tree):
        current, combinations = defaultdict(int), defaultdict(list)
        if node.length == 1:
            for (value,) in tables[i]:
                candidates += 1
                budget()
                summary = (value, max(0, 1-value), (value,), (value,))
                current[summary] = 1
        else:
            for left, left_count in counts[node.left].items():
                for right, right_count in counts[node.right].items():
                    candidates += 1
                    budget()
                    if left[0]+right[0] > width:
                        continue
                    summary = _join(left, right, tree[node.left].length, keep)
                    if _node_feature(node, summary, left[0], boundary) not in tables[i]:
                        continue
                    current[summary] += left_count*right_count
                    combinations[summary].append((left, right))
                    edge_count += 1
        counts.append(dict(current))
        edges.append(dict(combinations))
        summary_nodes += len(current)

    valid = {summary: count for summary, count in counts[-1].items()
             if summary[0] == width and summary[1] == 0}
    live = [set() for _ in tree]
    live[-1] = {(summary, None, None) for summary in valid}
    image = [set() for _ in tree]
    context_nodes = 0
    for i in range(len(tree)-1, -1, -1):
        node = tree[i]
        context_nodes += len(live[i])
        for summary, outside_left, outside_right in live[i]:
            fleft = flux(outside_left, summary[2][0])
            fright = flux(summary[3][-1], outside_right)
            if node.length == 1:
                contexts += 1
                budget()
                image[i].add((summary[0]+fleft-fright,))
                continue
            # The b+1 input boundary cells determine the b output cells.
            def value_at(position):
                if position == -1:
                    return outside_left
                if position == node.length:
                    return outside_right
                if position < len(summary[2]):
                    return summary[2][position]
                offset = node.length-len(summary[3])
                assert position >= offset
                return summary[3][position-offset]

            def updated(position):
                a, value, c = (value_at(j) for j in (position-1, position, position+1))
                return value+flux(a, value)-flux(value, c)

            b = min(boundary, node.length)
            output_prefix = tuple(updated(j) for j in range(b))
            output_suffix = tuple(updated(j) for j in range(node.length-b, node.length))
            for left, right in edges[i][summary]:
                contexts += 1
                budget()
                middle = flux(left[3][-1], right[2][0])
                left_mass = left[0]+fleft-middle
                right_mass = right[0]+middle-fright
                image[i].add((left_mass, right_mass, output_prefix, output_suffix))
                live[node.left].add((left, outside_left, right[2][0]))
                live[node.right].add((right, left[3][-1], outside_right))
    return {'states': sum(valid.values()),
            'terminal_states': sum(count for summary, count in valid.items() if summary[3][-1] == 1),
            'image_tables': image, 'summary_nodes': summary_nodes, 'summary_edges': edge_count,
            'context_nodes': context_nodes, 'candidate_tests': candidates,
            'context_edges': contexts, 'flux_evaluations': fluxes,
            'work_units': candidates+contexts+fluxes}


def tree_closure(width, boundary=0, shape='balanced', work_cap=None, round_cap=None, stop_above=None):
    """Least inverse-invariant tree-feature domain containing R_n.

    Since A is a permutation, inverse invariance is also forward invariance.
    Completion alone certifies a superset, not canonical isolation.
    """
    tree = interval_tree(width, shape)
    if type(boundary) is not int or boundary < 0:
        raise ValueError('nonnegative boundary span required')
    for cap in (work_cap, round_cap, stop_above):
        if cap is not None and (type(cap) is not int or cap < 1):
            raise ValueError('positive optional caps required')
    root = (width,)+(0,)*(width-1)
    tables = [{row} for row in features(root, tree, boundary)]
    rounds, work = [], 0
    common = {'width': width, 'boundary': boundary, 'shape': shape}
    while round_cap is None or len(rounds) < round_cap:
        remaining = None if work_cap is None else work_cap-work
        if remaining is not None and remaining < 1:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap',
                    'rounds': rounds, 'attempted_work_units': work}
        try:
            result = tree_projection(tree, boundary, tables, remaining)
        except TreeProjectionLimit as error:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap', 'rounds': rounds,
                    'attempted_work_units': work+error.candidates+error.contexts+error.fluxes}
        work += result['work_units']
        added = sum(len(new-old) for old, new in zip(tables, result['image_tables']))
        rounds.append({key: value for key, value in result.items() if key != 'image_tables'})
        rounds[-1].update(new_entries=added, table_entries=sum(map(len, tables)))
        summary = {**common, 'states': result['states'], 'terminal_states': result['terminal_states'],
                   'rounds': rounds, 'total_work_units': work}
        if stop_above is not None and result['states'] > stop_above:
            return {**summary, 'status': 'domain_threshold', 'threshold': stop_above,
                    'domain_is_closed': added == 0}
        if added == 0:
            return {**summary, 'status': 'complete', 'tables': tables,
                    'canonical_exactness': 'requires_tree_feature_representation_promise'}
        for table, projected in zip(tables, result['image_tables']):
            table.update(projected)
    return {**common, 'status': 'incomplete', 'reason': 'round_cap',
            'rounds': rounds, 'attempted_work_units': work}
