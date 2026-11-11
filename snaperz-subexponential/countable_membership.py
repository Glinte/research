"""Exact Catalan counts for occupancy/prefix-threshold decision trees.

The tree is supplied, not discovered here. Polynomial aggregation does
not assert that the canonical orbit has a cheaply constructible tree.
"""

from dataclasses import dataclass


class CountLimit(Exception):
    pass


def root_color_tree():
    """Known chi=0 invariant as a positive control, not root membership."""
    # Each tuple is (feature, threshold, true subtree, false subtree).
    expression = (0, 1, (1, 1, 1, (2, 0, 1, 0)),
                  (1, 0, (0, 2, 1, (2, 0, 1, 0)), (1, 1, 1, 0)))
    nodes = []

    def emit(item):
        index = len(nodes)
        nodes.append({})
        if isinstance(item, int):
            nodes[index] = {'label': item}
        else:
            feature, threshold, yes, no = item
            left, right = emit(yes), emit(no)
            nodes[index] = dict(feature=feature, threshold=threshold, left=left, right=right)
        return index

    emit(expression)
    return {'features': [['left', i] for i in range(3)], 'nodes': nodes}


@dataclass
class Box:
    coordinate_low: list
    coordinate_high: list
    prefix_low: list
    prefix_high: list

    @classmethod
    def catalan(cls, width):
        if type(width) is not int or width < 1:
            raise ValueError('positive integer width required')
        return cls([0]*width, [width]*width, list(range(1, width+1)), [width]*width)

    def copy(self):
        return Box(*(values.copy() for values in (self.coordinate_low, self.coordinate_high,
                                                 self.prefix_low, self.prefix_high)))


def feature_value(state, feature):
    kind, index = feature
    n = len(state)
    if kind == 'width':
        return n
    if kind == 'left':
        return state[index] if index < n else 0
    if kind == 'right':
        return state[n-1-index] if index < n else 0
    if kind == 'prefix':
        k = min(index, n)
        return sum(state[:k])-k
    if kind == 'suffix':
        k = min(index, n)
        return k-sum(state[n-k:])
    raise ValueError('unknown feature')


def predict(tree, state):
    node = tree['nodes'][0]
    while 'label' not in node:
        side = 'left' if feature_value(state, tree['features'][node['feature']]) <= node['threshold'] else 'right'
        node = tree['nodes'][node[side]]
    return node['label']


def constrain(box, feature, threshold, at_most):
    """Intersect with one integer feature threshold; return feasibility."""
    kind, index = feature
    n = len(box.coordinate_low)
    if kind == 'width':
        return (n <= threshold) == at_most
    if kind in ('left', 'right'):
        if index >= n:
            return (0 <= threshold) == at_most
        slot = index if kind == 'left' else n-1-index
        low, high = box.coordinate_low, box.coordinate_high
        bound = threshold
    elif kind in ('prefix', 'suffix'):
        k = min(index, n)
        # Suffix deficit k-sum(last k) = prefix surplus at n-k.
        k = k if kind == 'prefix' else n-k
        if k in (0, n):
            return (0 <= threshold) == at_most
        slot = k-1
        low, high = box.prefix_low, box.prefix_high
        bound = threshold+k
    else:
        raise ValueError('unknown feature')
    if at_most:
        high[slot] = min(high[slot], bound)
    else:
        low[slot] = max(low[slot], bound+1)
    return low[slot] <= high[slot]


def accepted_boxes(tree, width):
    pending = [(0, Box.catalan(width))]
    boxes = []
    while pending:
        index, box = pending.pop()
        node = tree['nodes'][index]
        if 'label' in node:
            if node['label']:
                boxes.append(box)
            continue
        for side, at_most in (('left', True), ('right', False)):
            branch = box.copy()
            if constrain(branch, tree['features'][node['feature']], node['threshold'], at_most):
                pending.append((node[side], branch))
    return boxes


def count_box(box):
    """Count one constrained Catalan domain and its final-one subset."""
    n = len(box.coordinate_low)
    counts, cells, transitions, terminal = {0: 1}, 0, 0, 0
    for i in range(n):
        following = {}
        cells += len(counts)
        for mass, count in counts.items():
            low = max(box.coordinate_low[i], box.prefix_low[i]-mass)
            high = min(box.coordinate_high[i], box.prefix_high[i]-mass, n-mass)
            for value in range(low, high+1):
                transitions += 1
                following[mass+value] = following.get(mass+value, 0)+count
                if i == n-1 and mass+value == n and value == 1:
                    terminal += count
        counts = following
    return {'states': counts.get(n, 0), 'terminal_one_states': terminal,
            'dp_cells': cells, 'dp_transitions': transitions}


def count_tree(tree, width):
    boxes = accepted_boxes(tree, width)
    result = dict(states=0, terminal_one_states=0, dp_cells=0, dp_transitions=0)
    for box in boxes:
        for key, value in count_box(box).items():
            result[key] += value
    return {**result, 'accepted_leaves': len(boxes)}


def count_sweep_intersection(source, target, work, transition_limit=None):
    """Count x in source for which A(x) lies in target, by streaming A.

    State is (input prefix mass, un-emitted carrier). The emitted mass
    is their difference, so no extra output-prefix dimension is needed.
    """
    n = len(source.coordinate_low)
    if len(target.coordinate_low) != n:
        raise ValueError('box widths differ')
    current = {}
    for value in range(max(source.coordinate_low[0], source.prefix_low[0]),
                       min(source.coordinate_high[0], source.prefix_high[0], n)+1):
        current[value, value] = 1
    for i in range(1, n):
        following = {}
        work['dp_cells'] += len(current)
        for (mass, carrier), count in current.items():
            low = max(source.coordinate_low[i], source.prefix_low[i]-mass)
            high = min(source.coordinate_high[i], source.prefix_high[i]-mass, n-mass)
            for value in range(low, high+1):
                work['dp_transitions'] += 1
                if transition_limit is not None and work['dp_transitions'] > transition_limit:
                    raise CountLimit('invariance verification budget exhausted')
                if carrier == 0:
                    emitted, next_carrier = 0, value
                elif carrier == 1:
                    emitted, next_carrier = value+1, 0
                else:
                    emitted, next_carrier = carrier-1, value+1
                output_mass = mass+value-next_carrier
                if (target.coordinate_low[i-1] <= emitted <= target.coordinate_high[i-1]
                        and target.prefix_low[i-1] <= output_mass <= target.prefix_high[i-1]):
                    key = mass+value, next_carrier
                    following[key] = following.get(key, 0)+count
        current = following
    return sum(count for (mass, carrier), count in current.items()
               if mass == n and target.coordinate_low[-1] <= carrier <= target.coordinate_high[-1]
               and target.prefix_low[-1] <= n <= target.prefix_high[-1])


def invariant_tree(tree, width, transition_limit=None):
    """Certify sweep invariance of the accepted set, not root isolation."""
    boxes = accepted_boxes(tree, width)
    cardinality = sum(count_box(box)['states'] for box in boxes)
    work = dict(dp_cells=0, dp_transitions=0)
    intersection = 0
    try:
        for source in boxes:
            for target in boxes:
                intersection += count_sweep_intersection(source, target, work, transition_limit)
    except CountLimit:
        return {'status': 'undecided', 'reason': 'verification_budget', 'work': work}
    return {'status': 'invariant' if intersection == cardinality else 'not_invariant',
            'states': cardinality, 'escaping_states': cardinality-intersection,
            'work': work}
