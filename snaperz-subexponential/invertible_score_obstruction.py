"""Inert positive-height contexts and finite-group readout certificates.

The all-dimension theorem is proved in uniform-invertible-score-obstruction.md.
Finite audits do not extrapolate sampled widths: a completed finite-group
certificate joins every pair in its independently computed full Dyck range.
"""

from collections import Counter
from functools import lru_cache
from math import lcm

from arithmetic_return_family import inverse_sweep
from interval_order import unrank
from snaperz import catalan_number, states, sweep
from uniform_spectral_obstruction import BinaryGeneralLinear


def is_ballot(state, surplus=None):
    state = tuple(state)
    if any(type(a) is not int or a < 0 for a in state):
        return False
    mass = 0
    for i, value in enumerate(state, 1):
        mass += value
        if mass < i:
            return False
    return surplus is None or mass-len(state) == surplus


def root(width):
    if type(width) is not int or width < 1:
        raise ValueError('positive root width required')
    return (width,)+(0,)*(width-1)


def positive_height_context(left, right, height, left_padding=2, right_padding=2, insertion=3):
    """Construct and literally verify both Catalan identities used in proof."""
    left, right = tuple(left), tuple(right)
    if not is_ballot(left, 0) or not is_ballot(right, 0):
        raise ValueError('balanced Catalan contexts required; empty is permitted')
    if type(height) is not int or height < 0:
        raise ValueError('nonnegative height required')
    if any(type(n) is not int or n < 2 for n in (left_padding, right_padding)):
        raise ValueError('ending-zero padding widths must be at least two')
    if type(insertion) is not int or insertion < 3:
        raise ValueError('inserted root width must be at least three')
    y = left+root(left_padding)
    y = (y[0]+height,)+y[1:]
    z = right+root(right_padding)
    u, v = inverse_sweep(y), inverse_sweep(z)
    assert is_ballot(u, height) and is_ballot(v, 0)
    assert sweep(u) == y and sweep(v) == z and y[-1] == z[-1] == 0
    tail = (0,)*height
    source, inserted = u+v+tail, u+root(insertion)+v+tail
    target = y+z+tail
    inserted_target = y+(insertion-1, 1)+(0,)*(insertion-2)+z+tail
    assert is_ballot(source, 0) and is_ballot(inserted, 0)
    assert sweep(source) == target and sweep(inserted) == inserted_target
    return {'height': height, 'left': left, 'right': right,
            'left_padding': left_padding, 'right_padding': right_padding, 'insertion': insertion,
            'prefix_predecessor': u, 'prefix_image': y,
            'suffix_predecessor': v, 'suffix_image': z,
            'source': source, 'target': target,
            'inserted_source': inserted, 'inserted_target': inserted_target,
            'work': {'inverse_sweeps': 2, 'forward_sweeps': 4,
                     'inverse_gates': len(u)+len(v)-2,
                     'forward_gates': len(u)+len(v)+len(source)+len(inserted)-4}}


def reversible_padding(group, u, v):
    """Two distinct equal-width prefixes with identity products before/after A.

The group supplies exact product, inverse, order, identity, and word tables.
No readout or canonical orbit is used in this construction.
"""
    size = len(group.product)
    if any(type(a) is not int or not 0 <= a < size for a in (u, v)):
        raise ValueError('valid finite-group generator indices required')
    c = group.product[group.product[group.product[group.inverse[u]][v]][u]][group.inverse[v]]
    root_width = 3*lcm(group.orders[u], group.orders[v])
    count = max(2, group.orders[c])
    assert count % group.orders[c] == 0
    small, large = root(root_width), root(2*root_width)
    first = small+large+small*(count-2)
    second = large+small+small*(count-2)
    assert first != second and len(first) == len(second)
    outputs = []
    for state in (first, second):
        after = sweep(state)
        assert is_ballot(state, 0) and after[-1] == 0
        assert group.word(u, v, state) == group.identity
        assert group.word(u, v, after) == group.identity
        outputs.append(after)
    return {'root_width': root_width, 'commutator': c, 'commutator_order': group.orders[c],
            'roots_per_block': count, 'padding_width': len(first),
            'blocks': (first, second), 'images': tuple(outputs),
            'literal_padding_sweeps': 2, 'group_word_evaluations': 4}


def amplify_sweep_edge(group, u, v, state, bits, padding=None):
    """One literal member of the exponentially large repeated-error family."""
    state, bits = tuple(state), tuple(bits)
    if not state or not is_ballot(state, 0):
        raise ValueError('nonempty Catalan base state required')
    if any(type(bit) is not int or bit not in (0, 1) for bit in bits):
        raise ValueError('integer binary padding choices required')
    padding = reversible_padding(group, u, v) if padding is None else padding
    source = tuple(a for bit in bits for a in padding['blocks'][bit])+state
    image = sweep(source)
    expected = tuple(a for bit in bits for a in padding['images'][bit])+sweep(state)
    assert image == expected and is_ballot(source, 0)
    before, after = group.word(u, v, state), group.word(u, v, sweep(state))
    assert group.word(u, v, source) == before and group.word(u, v, image) == after
    return {'source': source, 'image': image, 'before_group_value': before, 'after_group_value': after,
            'width': len(source), 'padding_choices': bits,
            'literal_sweeps': 3, 'group_word_evaluations': 4}


class _Partition:
    def __init__(self, size):
        self.parents = list(range(size))

    def find(self, value):
        while self.parents[value] != value:
            self.parents[value] = self.parents[self.parents[value]]
            value = self.parents[value]
        return value

    def join(self, left, right):
        left, right = self.find(left), self.find(right)
        if left == right:
            return False
        self.parents[left] = right
        return True


def finite_group_partition_audit(max_width=13):
    """All GL(3,F2) ordered pairs, reducing by simultaneous conjugacy.

Each retained index names a literal sweep edge in the shared domain list.
No conjugacy-invariant assumption is made on the readout. An unfinished
case is reported as incomplete, never as a uniform-invariance conclusion.
"""
    if type(max_width) is not int or not 1 <= max_width <= 13:
        raise ValueError('literal audit width must be between one and thirteen')
    group = BinaryGeneralLinear(3)
    size = len(group.matrices)
    pending, records = [], []
    for u, v, multiplicity in group.pair_classes():
        target = group.dyck_range(u, v)
        pending.append({'u': u, 'v': v, 'multiplicity': multiplicity, 'target': target,
                        'partition': _Partition(size), 'forest': [], 'checked': 0})
    offset = sweep_count = 0
    completion_widths = Counter()
    for n in range(1, max_width+1):
        for item in pending:
            item['factors'] = [group.product[group.power(item['u'], a)][item['v']] for a in range(n+1)]
        row_count = 0
        for before in states(n):
            after, index = sweep(before), offset+row_count
            row_count += 1
            for item in pending:
                partition, factors = item['partition'], item['factors']
                left = right = group.identity
                for a, b in zip(before, after):
                    left = group.product[left][factors[a]]
                    right = group.product[right][factors[b]]
                if partition.join(left, right):
                    item['forest'].append(index)
        sweep_count += row_count
        remaining = []
        for item in pending:
            u, v, partition = item['u'], item['v'], item['partition']
            item['checked'] += row_count
            if all(partition.find(a) == partition.find(b) for a, b in item['target']):
                reachable = {a for a, _ in item['target']}
                records.append({'u': group.matrices[u], 'v': group.matrices[v],
                                'simultaneous_conjugacy_class_size': item['multiplicity'],
                                'completion_width': n, 'dyck_range_pairs': len(item['target']),
                                'reachable_group_values': len(reachable),
                                'invariant_readout_classes': len({partition.find(a) for a in reachable}),
                                'spanning_sweep_edge_indices': item['forest'],
                                'literal_state_pairs_checked': item['checked']})
                completion_widths[n] += item['multiplicity']
            else:
                remaining.append(item)
        offset += row_count
        pending = remaining
        if not pending:
            break
    return {'finite_group_order': size, 'ordered_pairs': size*size,
            'complete_ordered_pairs': sum(completion_widths.values()),
            'complete_pair_classes': len(records),
            'status': 'complete' if not pending else 'incomplete',
            'maximum_width_requested': max_width,
            'domain_order': 'concatenate list(states(n)) for n=1,...,max_width',
            'shared_literal_sweeps': sweep_count,
            'completion_width_distribution': dict(sorted(completion_widths.items())),
            'classes': records,
            'incomplete_classes': [{'u': group.matrices[x['u']], 'v': group.matrices[x['v']],
                                    'multiplicity': x['multiplicity']} for x in pending]}


@lru_cache(maxsize=32768)
def indexed_state(index, max_width):
    """Unrank one saved forest edge without enumerating its Catalan domain."""
    if type(index) is not int or index < 0 or type(max_width) is not int or not 1 <= max_width <= 13:
        raise ValueError('valid finite-audit index and width bound required')
    remaining = index
    for n in range(1, max_width+1):
        size = catalan_number(n)
        if remaining < size:
            return unrank(n, remaining)
        remaining -= size
    raise ValueError('forest index outside the saved finite domain')


def verify_partition_record(group, record):
    """Independently replay the saved forest and its all-width range test."""
    index = {matrix: i for i, matrix in enumerate(group.matrices)}
    u, v = index[tuple(record['u'])], index[tuple(record['v'])]
    requested = set(record['spanning_sweep_edge_indices'])
    if len(requested) != len(record['spanning_sweep_edge_indices']):
        raise ValueError('duplicate forest edge index')
    partition = _Partition(len(group.matrices))
    used = 0
    for offset in record['spanning_sweep_edge_indices']:
        x = indexed_state(offset, record['completion_width'])
        if not partition.join(group.word(u, v, x), group.word(u, v, sweep(x))):
            raise ValueError('saved edge does not extend the forest')
        used += 1
    reachable = group.dyck_range(u, v)
    if not all(partition.find(a) == partition.find(b) for a, b in reachable):
        raise ValueError('finite edges do not certify every Dyck-range relation')
    return {'verified_forest_edges': used, 'all_width_pairs': len(reachable)}
