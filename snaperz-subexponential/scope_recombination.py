"""Necessary graph connections from missing two-block recombinations.

The relation is explicitly supplied. A canonical audit must pay for a
complete root lap; arbitrary subsets give conclusions only about themselves.
Every recorded edge has a positive-positive/negative splice certificate.
"""

from itertools import combinations

from sixteen_section import is_catalan
from sparse_scope_filters import prepare_layout
from window_hull_span import prepare


def interval_blocks(width, block_size=2, offset=0):
    if (type(width) is not int or width < 1 or type(block_size) is not int or block_size < 1
            or type(offset) is not int or not 0 <= offset < min(width, block_size)):
        raise ValueError('positive width/block size and valid initial offset required')
    blocks = [(0, offset)] if offset else []
    for start in range(offset, width, block_size):
        blocks.append((start, min(width, start+block_size)))
    return tuple(blocks)


def _validate_blocks(width, blocks):
    end = 0
    for block in blocks:
        if (len(block) != 2 or any(type(v) is not int for v in block)
                or block[0] != end or not end < block[1] <= width):
            raise ValueError('nonempty consecutive intervals must partition the word')
        end = block[1]
    if end != width:
        raise ValueError('blocks must cover the full word')


def augmented_code(state):
    """Losslessly encode all (occupancy,prefix-mass) labels at fixed width."""
    bits, mass, code = len(state).bit_length(), 0, 0
    for i, value in enumerate(state):
        mass += value
        code |= (value+(mass << bits)) << (2*bits*i)
    return code


def forced_graph(positives, blocks=None, work_cap=None, selected_pairs=None):
    positives = prepare(positives)
    n = len(positives[0])
    blocks = interval_blocks(n) if blocks is None else tuple(map(tuple, blocks))
    _validate_blocks(n, blocks)
    if work_cap is not None and (type(work_cap) is not int or work_cap < 1):
        raise ValueError('positive work cap required')
    possible = [(a,b) for a,b in combinations(range(len(blocks)),2) if b > a+1]
    requested = possible if selected_pairs is None else [tuple(pair) for pair in selected_pairs]
    if len(set(requested)) != len(requested) or any(pair not in possible for pair in requested):
        raise ValueError('distinct ordered nonadjacent block pairs required')
    codes = [augmented_code(x) for x in positives]
    members = set(codes)
    stride = 2*n.bit_length()
    masks = [((1 << (stride*(hi-lo)))-1) << (stride*lo) for lo,hi in blocks]
    edges = [(i,i+1) for i in range(len(blocks)-1)]
    witnesses, complete_pairs = [], []
    work = {'projection_rows':0, 'bucket_pairs':0, 'hybrid_lookups':0}

    class Limit(Exception):
        pass

    def charge(kind):
        work[kind] += 1
        if work_cap is not None and sum(work.values()) > work_cap:
            raise Limit

    status = 'complete'
    try:
        for left, right in requested:
            mask_left, mask_right = masks[left], masks[right]
            outside = ~(mask_left | mask_right)
            buckets, found = {}, None
            for phase, code in enumerate(codes):
                charge('projection_rows')
                key = code & outside
                prior = buckets.setdefault(key, [])
                for other in prior:
                    charge('bucket_pairs')
                    old = codes[other]
                    if code & mask_left == old & mask_left or code & mask_right == old & mask_right:
                        continue
                    for source, donor in ((phase,other),(other,phase)):
                        charge('hybrid_lookups')
                        hybrid_code = (codes[source] & ~mask_right) | (codes[donor] & mask_right)
                        if hybrid_code in members:
                            continue
                        lo, hi = blocks[right]
                        a, b = tuple(positives[source]), tuple(positives[donor])
                        hybrid = a[:lo]+b[lo:hi]+a[hi:]
                        # Augmented agreement outside the two separated
                        # blocks forces each exchanged block's mass to agree.
                        assert is_catalan(hybrid) and augmented_code(hybrid) == hybrid_code
                        found = {'blocks':(left,right), 'source_phases':(source,donor),
                                 'positives':(a,b), 'negative':hybrid, 'swapped_block':right}
                        break
                    if found is not None:
                        break
                if found is not None:
                    break
                prior.append(phase)
            complete_pairs.append((left,right))
            if found is not None:
                edges.append((left,right))
                witnesses.append(found)
    except Limit:
        status = 'incomplete'
    return {'status':status, 'width':n, 'blocks':blocks, 'positive_states':len(positives),
            'edges':sorted(edges), 'witnesses':witnesses, 'completed_pairs':complete_pairs,
            'requested_pairs':len(requested), 'all_block_pairs_requested':set(requested)==set(possible),
            'work':work, 'work_units':sum(work.values()), 'work_cap':work_cap,
            'encoding_cells':n*len(positives),
            'scope':'necessary edges for the supplied relation; missing edges are not a sufficiency claim'}


def verify_edge(positives, blocks, witness):
    members = {tuple(x) for x in positives}
    a, b = map(tuple, witness['positives'])
    negative = tuple(witness['negative'])
    left, right = witness['blocks']
    if a not in members or b not in members or negative in members or not is_catalan(negative):
        return False
    if not 0 <= left < right-1 < len(blocks)-1 or witness['swapped_block'] != right:
        return False
    ma = mb = 0
    changed = set(range(*blocks[left])) | set(range(*blocks[right]))
    for i, (x,y) in enumerate(zip(a,b)):
        ma += x
        mb += y
        if i not in changed and (x,ma) != (y,mb):
            return False
    lo, hi = blocks[right]
    return negative == a[:lo]+b[lo:hi]+a[hi:]


def _adjacency(vertices, edges):
    if type(vertices) is not int or vertices < 1:
        raise ValueError('positive vertex count required')
    adjacent = {i:set() for i in range(vertices)}
    for a,b in edges:
        if (any(type(i) is not int or not 0 <= i < vertices for i in (a,b)) or a == b):
            raise ValueError('valid graph edges required')
        adjacent[a].add(b)
        adjacent[b].add(a)
    return adjacent


def minor_degree_bound(vertices, edges):
    """A checkable bag-size lower bound, not a treewidth optimality claim."""
    adjacent = _adjacency(vertices, edges)
    branches = {i:{i} for i in adjacent}
    best = {'bag_size_lower_bound':1, 'branch_sets':[[0]], 'minimum_degree':0}
    while adjacent:
        vertex = min(adjacent, key=lambda i:(len(adjacent[i]),i))
        degree = len(adjacent[vertex])
        if degree+1 > best['bag_size_lower_bound']:
            best = {'bag_size_lower_bound':degree+1,
                    'branch_sets':[sorted(branches[i]) for i in sorted(adjacent)],
                    'minimum_degree':degree}
        if not degree:
            del adjacent[vertex], branches[vertex]
            continue
        neighbor = min(adjacent[vertex],
                       key=lambda i:(len(adjacent[vertex] & adjacent[i]),len(adjacent[i]),i))
        combined = (adjacent[vertex] | adjacent[neighbor])-{vertex,neighbor}
        for other in combined:
            adjacent[other].discard(vertex)
            adjacent[other].add(neighbor)
        adjacent[neighbor] = combined
        branches[neighbor].update(branches[vertex])
        del adjacent[vertex], branches[vertex]
    assert verify_minor(vertices, edges, best)
    return best


def verify_minor(vertices, edges, certificate):
    adjacent = _adjacency(vertices,edges)
    groups = [set(group) for group in certificate['branch_sets']]
    used = set()
    for group in groups:
        if not group or not group <= set(adjacent) or group & used:
            return False
        used.update(group)
        reached, stack = set(), [min(group)]
        while stack:
            i = stack.pop()
            if i not in reached:
                reached.add(i)
                stack.extend((adjacent[i] & group)-reached)
        if reached != group:
            return False
    degrees = [sum(any(adjacent[v] & other for v in group) for j,other in enumerate(groups) if j != i)
               for i,group in enumerate(groups)]
    degree = min(degrees)
    return (degree >= certificate['minimum_degree']
            and certificate['bag_size_lower_bound'] == certificate['minimum_degree']+1)


def fill_layout(width, blocks, edges, include_prefix_mass=True):
    """A supplied-set learning heuristic; the resulting scopes need not suffice."""
    _validate_blocks(width, blocks)
    adjacent = _adjacency(len(blocks),edges)
    bags, eliminated = [], []
    while adjacent:
        def score(i):
            neighbors = sorted(adjacent[i])
            missing = sum(b not in adjacent[a] for a,b in combinations(neighbors,2))
            return missing,len(neighbors),i
        vertex = min(adjacent,key=score)
        neighbors = sorted(adjacent[vertex])
        bags.append(tuple(sorted({vertex}|adjacent[vertex])))
        eliminated.append(vertex)
        for a,b in combinations(neighbors,2):
            adjacent[a].add(b)
            adjacent[b].add(a)
        for other in neighbors:
            adjacent[other].remove(vertex)
        del adjacent[vertex]
    rank = {v:i for i,v in enumerate(eliminated)}
    tree_edges = []
    for i,bag in enumerate(bags):
        later = set(bag)-{eliminated[i]}
        if later:
            tree_edges.append((i,min(rank[v] for v in later)))
        elif i != len(bags)-1:
            # Connect separate graph components without adding shared variables.
            tree_edges.append((i,i+1))
    physical = [tuple(j for block in bag for j in range(*blocks[block])) for bag in bags]
    layout = prepare_layout(width, physical, physical, tree_edges, include_prefix_mass)
    return layout, {'block_bags':bags,'elimination_order':eliminated,'tree_edges':tree_edges,
                    'maximum_block_bag':max(map(len,bags)),
                    'maximum_physical_bag':max(map(len,physical))}
