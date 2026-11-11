"""Finite certificates that a fixed threshold-tree partition loses invariants.

End-window leaf feasibility stabilizes at an explicit width. Witness sweep
edges can then be padded by pairs of ones without changing either leaf.
This concerns arbitrary relabeling of a supplied partition, not all trees.
"""

from functools import lru_cache

from countable_membership import Box, constrain, feature_value
from sixteen_section import is_catalan
from snaperz import sweep


def leaf_id(tree, state):
    index = 0
    while 'label' not in tree['nodes'][index]:
        node = tree['nodes'][index]
        value = feature_value(state, tree['features'][node['feature']])
        index = node['left' if value <= node['threshold'] else 'right']
    return index


def leaf_boxes(tree, width):
    """Include both labels; infeasible boxes may still have zero count."""
    pending, result = [(0, Box.catalan(width))], {}
    while pending:
        index, box = pending.pop()
        node = tree['nodes'][index]
        if 'label' in node:
            result[index] = box
            continue
        for side, yes in (('left', True), ('right', False)):
            branch = box.copy()
            if constrain(branch, tree['features'][node['feature']], node['threshold'], yes):
                pending.append((node[side], branch))
    return result


def eventual_leaves(tree):
    """Exact leaf set for every width above a computed finite threshold.

    Left and reversed-right prefixes are independent once separated by
    at least one unobserved cell. Reachable prefix masses form intervals.
    An interior exists iff its required total mass is nonnegative.
    """
    used = [tree['features'][node['feature']] for node in tree['nodes'] if 'feature' in node]
    window = max([1]+[index+(kind in ('left', 'right'))
                      for kind, index in used if kind != 'width'])
    frozen_width = max([2*window+1]+[node['threshold']+1 for node in tree['nodes']
                                    if 'feature' in node and tree['features'][node['feature']][0] == 'width'])

    def fresh(right):
        return [[0]*window, [None]*window,
                [0]*window if right else list(range(1, window+1)),
                list(range(1, window+1)) if right else [None]*window]

    def upper_min(a, b):
        return b if a is None else a if b is None else min(a, b)

    def minimum_mass(bounds):
        low = high = 0
        for i in range(window):
            if bounds[1][i] is not None and bounds[0][i] > bounds[1][i]:
                return None
            low = max(low+bounds[0][i], bounds[2][i])
            high = None if high is None or bounds[1][i] is None else high+bounds[1][i]
            high = upper_min(high, bounds[3][i])
            if high is not None and low > high:
                return None
        return low

    pending = [(0, fresh(False), fresh(True))]
    rows, excluded = [], []
    while pending:
        index, left, right = pending.pop()
        node = tree['nodes'][index]
        if 'label' in node:
            lmin, rmin = minimum_mass(left), minimum_mass(right)
            if lmin is None or rmin is None:
                excluded.append(index)
            else:
                rows.append({'leaf': index, 'minimum_left_mass': lmin,
                             'minimum_right_mass': rmin,
                             'nonempty_from_width': max(frozen_width, lmin+rmin)})
            continue
        kind, k = tree['features'][node['feature']]
        threshold = node['threshold']
        for side, yes in (('left', True), ('right', False)):
            a, b = [v.copy() for v in left], [v.copy() for v in right]
            if kind == 'width':
                if (frozen_width <= threshold) != yes:
                    continue
            elif kind in ('prefix', 'suffix') and k == 0:
                if (0 <= threshold) != yes:
                    continue
            else:
                bounds = b if kind in ('right', 'suffix') else a
                if kind in ('left', 'right'):
                    row, slot, bound = 0, k, threshold
                elif kind == 'prefix':
                    row, slot, bound = 2, k-1, k+threshold
                elif kind == 'suffix':
                    row, slot, bound = 2, k-1, k-threshold-1
                    yes = not yes
                else:
                    raise ValueError('unsupported feature')
                if yes:
                    bounds[row+1][slot] = upper_min(bounds[row+1][slot], bound)
                else:
                    bounds[row][slot] = max(bounds[row][slot], bound+1)
            pending.append((node[side], a, b))
    stable = max([frozen_width]+[row['nonempty_from_width'] for row in rows])
    return {'window': window, 'width_tests_frozen_from': frozen_width,
            'stable_from_width': stable, 'feasible_leaves': sorted(rows, key=lambda row: row['leaf']),
            'infeasible_boundary_leaves': sorted(excluded)}


class BoxSampler:
    """Uniform exact samples from a leaf, charging the finite counting DP."""
    def __init__(self, box):
        self.box = box
        self.width = len(box.coordinate_low)
        self.work = dict(dp_cells=0, dp_transitions=0, unranking_trials=0, samples=0)

        @lru_cache(None)
        def ways(position, mass):
            self.work['dp_cells'] += 1
            if position == self.width:
                return int(mass == self.width)
            total = 0
            for value in self.values(position, mass):
                self.work['dp_transitions'] += 1
                total += ways(position+1, mass+value)
            return total

        self.ways = ways
        self.size = ways(0, 0)

    def values(self, position, mass):
        box = self.box
        return range(max(box.coordinate_low[position], box.prefix_low[position]-mass),
                     min(box.coordinate_high[position], box.prefix_high[position]-mass,
                         self.width-mass)+1)

    def sample(self, rng):
        if not self.size:
            raise ValueError('empty leaf')
        rank, mass, state = rng.randrange(self.size), 0, []
        for position in range(self.width):
            for value in self.values(position, mass):
                self.work['unranking_trials'] += 1
                count = self.ways(position+1, mass+value)
                if rank < count:
                    state.append(value)
                    mass += value
                    break
                rank -= count
        self.work['samples'] += 1
        return tuple(state)


def carrier_after(state, index):
    carrier = state[0]
    for value in state[1:index+1]:
        carrier = value if carrier == 0 else 0 if carrier == 1 else value+1
    return carrier


def padding_cut(state, window):
    carrier = state[0]
    for i, value in enumerate(state[1:], 1):
        carrier = value if carrier == 0 else 0 if carrier == 1 else value+1
        if window <= i < len(state)-window and carrier <= 2:
            return i
    return None


def pad_input(state, cut, pairs):
    if type(pairs) is not int or pairs < 0 or not 0 <= cut < len(state):
        raise ValueError('valid cut and nonnegative integer pair count required')
    return tuple(state[:cut+1])+(1, 1)*pairs+tuple(state[cut+1:])


def verify_certificate(tree, certificate):
    """Verify two parity seeds and their all-width padding hypotheses."""
    domains = eventual_leaves(tree)
    assert domains == certificate['eventual_domains']
    leaves = {row['leaf'] for row in domains['feasible_leaves']}
    bases = certificate['base_certificates']
    assert len(bases) == 2
    widths = sorted(base['width'] for base in bases)
    assert widths[1] == widths[0]+1 and widths[0] >= domains['stable_from_width']
    checked_gates = 0
    for base in bases:
        parent = {i: i for i in leaves}

        def find(i):
            while parent[i] != i:
                i = parent[i]
            return i

        assert len(base['edges']) == len(leaves)-1
        for edge in base['edges']:
            state, cut = tuple(edge['state']), edge['cut']
            assert len(state) == base['width'] and is_catalan(state)
            assert domains['window'] <= cut < len(state)-domains['window']
            assert carrier_after(state, cut) <= 2
            source, target = leaf_id(tree, state), leaf_id(tree, sweep(state))
            checked_gates += len(state)-1
            assert [source, target] == [edge['source'], edge['target']]
            a, b = find(source), find(target)
            assert a != b
            parent[a] = b
        assert len({find(i) for i in leaves}) == 1
        loop = base['self_loop']
        state, cut = tuple(loop['state']), loop['cut']
        assert len(state) == base['width'] and is_catalan(state)
        assert domains['window'] <= cut < len(state)-domains['window']
        assert carrier_after(state, cut) <= 2
        assert leaf_id(tree, state) == leaf_id(tree, sweep(state)) == loop['leaf']
        phase = loop['phase_from_root']
        assert 0 <= phase < len(state)
        assert state == (len(state)-phase,)+(1,)*phase+(0,)*(len(state)-phase-1)
        checked_gates += len(state)-1
    return {'status': 'verified', 'all_widths_from': widths[0],
            'active_leaves': len(leaves), 'checked_edges': 2*len(leaves),
            'sweep_gates': checked_gates,
            'conclusion': 'Every exact autonomous factor through this leaf ID is constant; hence so is every invariant.'}
