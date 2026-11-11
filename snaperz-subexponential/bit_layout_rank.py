"""Arbitrary input/output bit cuts for the physical transport witnesses.

Occupancies use fixed-width positional binary. Values two and three differ
in only the least significant bit, so cuts need not respect cell boundaries.
"""

from layout_independent_rank import event_witness, select_shift, witness


def configuration(m, power=None, padding=0, kind='inverse'):
    if type(m) is not int or m < 1:
        raise ValueError('positive integer corridor length required')
    power = 5*m+1 if power is None else power
    if type(power) is not int or power < 5*m+1:
        raise ValueError('power at least 5m+1 required')
    if type(padding) is not int or padding < 0:
        raise ValueError('nonnegative integer padding required')
    if kind not in ('inverse', 'forward', 'event'):
        raise ValueError('inverse, forward, or event relation required')
    inner_width = 4*power+11*m+16+padding
    width = inner_width + (2*power+4 if kind == 'event' else 0)
    start = power+7 + (power+2 if kind == 'event' else 0)
    bits = width.bit_length()
    origin_role = 0 if kind == 'inverse' else 1
    marked = (tuple(origin_role*width*bits+(start+i)*bits for i in range(m))
              + tuple((1-origin_role)*width*bits+(start+j)*bits for j in range(m, 2*m)))
    return {'corridor': m, 'power': power, 'padding': padding, 'kind': kind,
            'inner_width': inner_width, 'width': width, 'window_start': start,
            'cell_bits': bits, 'variable_count': 2*width*bits, 'marked_variables': marked}


def encode_pair(x, y):
    x, y = tuple(x), tuple(y)
    n = len(x)
    if not n or len(y) != n:
        raise ValueError('equal positive widths required')
    if any(type(a) is not int or not 0 <= a <= n for a in x+y):
        raise ValueError('occupancies must be integers between zero and the width')
    return tuple((a >> bit) & 1 for state in (x, y) for a in state for bit in range(n.bit_length()))


def decode_pair(word, width):
    word = tuple(word)
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    bits = width.bit_length()
    if len(word) != 2*width*bits or any(type(b) is not int or b not in (0, 1) for b in word):
        raise ValueError('a binary word of the prescribed fixed length is required')
    values = tuple(sum(word[i*bits+j] << j for j in range(bits)) for i in range(2*width))
    return values[:width], values[width:]


def order_cut(order, config):
    order = tuple(order)
    nvars = config['variable_count']
    if (len(order) != nvars or any(type(i) is not int for i in order)
            or set(order) != set(range(nvars))):
        raise ValueError('a permutation of every individual bit variable is required')
    marked, cut, count = set(config['marked_variables']), set(), 0
    for i in order:
        cut.add(i)
        count += i in marked
        if count == config['corridor']:
            return frozenset(cut)
    raise AssertionError('not all marked variables occurred')


def tree_cut(children, marked, leaf_count):
    """A balanced marked-leaf cut in a binary tree with topological node ids.

    Leaves are 0..leaf_count-1. The i-th child pair defines node leaf_count+i.
    The returned set contains leaves of one actual contraction subtree.
    """
    children, marked = tuple(tuple(pair) for pair in children), frozenset(marked)
    if type(leaf_count) is not int or leaf_count < 2 or len(children) != leaf_count-1:
        raise ValueError('a full binary tree with at least two leaves is required')
    if len(marked) < 2 or any(type(i) is not int or not 0 <= i < leaf_count for i in marked):
        raise ValueError('at least two distinct marked leaves required')
    parents = [0]*(2*leaf_count-1)
    weights = [int(i in marked) for i in range(leaf_count)]
    for j, pair in enumerate(children, leaf_count):
        if len(pair) != 2 or any(type(i) is not int or not 0 <= i < j for i in pair):
            raise ValueError('topological child pairs required')
        for i in pair:
            parents[i] += 1
        weights.append(sum(weights[i] for i in pair))
    if parents[:-1] != [1]*(len(parents)-1) or parents[-1] != 0:
        raise ValueError('each nonroot node must have one parent')
    total = len(marked)
    node = next(i for i, weight in enumerate(weights) if total <= 3*weight <= 2*total)
    stack, leaves = [node], set()
    while stack:
        i = stack.pop()
        if i < leaf_count:
            leaves.add(i)
        else:
            stack.extend(children[i-leaf_count])
    assert total <= 3*len(leaves & marked) <= 2*total
    return frozenset(leaves)


def route_for_cut(config, cut):
    cut = frozenset(cut)
    if any(type(i) is not int or not 0 <= i < config['variable_count'] for i in cut):
        raise ValueError('cut contains an invalid bit variable')
    mask = sum(1 << j for j, i in enumerate(config['marked_variables']) if i in cut)
    return select_shift(config['corridor'], mask)


def encoded_witness(config, cut, signature=None):
    route = route_for_cut(config, cut)
    physical = witness(config['corridor'], route['mask'], signature,
                       config['power'], config['padding'])
    if config['kind'] == 'event':
        event = event_witness(physical)
        x, y = event['input'], event['output']
    elif config['kind'] == 'forward':
        x, y = physical['target'], physical['source']
    else:
        x, y = physical['source'], physical['target']
    input_side = route['source_side'] if config['kind'] == 'inverse' else 1-route['source_side']
    return {'physical': physical, 'input': x, 'output': y, 'word': encode_pair(x, y),
            'input_side': input_side, 'identity_size': physical['identity_size'],
            'signature_sites': physical['signature_sites']}
