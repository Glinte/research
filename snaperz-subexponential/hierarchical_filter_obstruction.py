"""Certificates for blind spots of hierarchical and adjacent-mass filters."""

from collections import defaultdict
from itertools import product

from hierarchical_mass_filters import Node, features, interval_tree
from pair_marginal_obstruction import initial_history
from temporal_triple_obstruction import BASE_WIDTH, HORIZON, PERIOD, certificate as quiet_certificate


def block_tree(blocks):
    """A balanced outer tree whose leaves are balanced sixteen-cell trees."""
    if type(blocks) is not int or blocks < 1:
        raise ValueError('positive block count required')
    nodes = []

    def build(lo, hi):
        if hi-lo == BASE_WIDTH:
            offset = len(nodes)
            for node in interval_tree(BASE_WIDTH):
                nodes.append(Node(node.lo+lo, node.hi+lo,
                                  None if node.left is None else node.left+offset,
                                  None if node.right is None else node.right+offset))
            return len(nodes)-1
        middle = lo+((hi-lo)//BASE_WIDTH//2)*BASE_WIDTH
        left, right = build(lo, middle), build(middle, hi)
        nodes.append(Node(lo, hi, left, right))
        return len(nodes)-1

    build(0, BASE_WIDTH*blocks)
    return tuple(nodes)


def certificate():
    base = quiet_certificate()
    quiet = base['quiet_cycle']
    history = initial_history(BASE_WIDTH, HORIZON)
    # Phase 10 matches every triple of prefix positions modulo 16.
    mass_phase = 10
    prefixes = []
    for state in history:
        row = [0]
        for value in state:
            row.append(row[-1]+value)
        prefixes.append(row)
    source = [0]
    for value in quiet[mass_phase]:
        source.append(source[-1]+value)
    matches = []
    for a, b, c in product(range(BASE_WIDTH), repeat=3):
        value = (source[b]-source[a], source[c]-source[a])
        phase = next(t for t, row in enumerate(prefixes)
                     if (row[b]-row[a], row[c]-row[a]) == value)
        matches.append(phase)
    tree, hierarchical = interval_tree(BASE_WIDTH), []
    for boundary in range(6):
        allowed = [set(rows) for rows in zip(*(features(x, tree, boundary) for x in history))]
        seed = 0 if boundary < 5 else 1
        source_features = features(quiet[seed], tree, boundary)
        assert all(row in table for row, table in zip(source_features, allowed))
        node_matches = [next(t for t, x in enumerate(history)
                             if features(x, tree, boundary)[i] == row)
                        for i, row in enumerate(source_features)]
        groups = defaultdict(list)
        for t, x in enumerate(quiet):
            groups[(x[:boundary], x[-boundary:] if boundary else ())].append(t)
        phase_group = max(groups.values(), key=len)
        hierarchical.append({'boundary': boundary, 'seed_phase': seed,
                             'node_match_phases': node_matches,
                             'common_boundary_phases': phase_group,
                             'independent_choices_per_block': len(phase_group)})
    return {'base_width': BASE_WIDTH, 'quiet_period': PERIOD,
            'quiet_cycle': quiet, 'canonical_history_horizon': HORIZON,
            'mass_seed_phase': mass_phase, 'prefix_triple_match_phases': matches,
            'prefix_triple_order': 'lexicographic (a,b,c) in range(16)^3',
            'hierarchical_certificates': hierarchical,
            'certificate_sweeps': 2*HORIZON+PERIOD,
            'scope': ['static adjacent-interval mass filters at arbitrary positions',
                      'hierarchical mass/boundary features on block-aligned trees',
                      'exponential products require invariance of the represented domain',
                      'all foreign product cycles are nonerodible',
                      'joint temporal filters and larger boundary words remain open']}


def lifted_mass_match(cert, blocks, lo, middle, hi):
    width = BASE_WIDTH*blocks
    if not 0 <= lo <= middle <= hi <= width:
        raise ValueError('ordered cut positions inside the lifted width required')
    a, b, c = (i % BASE_WIDTH for i in (lo, middle, hi))
    phase = cert['prefix_triple_match_phases'][(a*BASE_WIDTH+b)*BASE_WIDTH+c]
    quiet = tuple(cert['quiet_cycle'][cert['mass_seed_phase']])*blocks
    canonical = initial_history(BASE_WIDTH, HORIZON)[phase]*blocks
    observed = (sum(quiet[lo:middle]), sum(quiet[middle:hi]))
    assert observed == (sum(canonical[lo:middle]), sum(canonical[middle:hi]))
    return phase, observed
