"""Finite certificates for the one-width reversible-feature obstruction.

The search saturates Dyck summaries of the four-state sweep transducer.
It does not enumerate Catalan domains or canonical orbits. Certificates
retain literal sweep witnesses and independently computed full ranges.
"""

from collections import deque
from heapq import heappop, heappush
from itertools import count
from math import lcm

from binary_sweep_transducer import FINAL, TRANSITIONS, decode_composition
from invertible_score_obstruction import _Partition, is_ballot, reversible_padding, root
from snaperz import catalan_number, sweep


def residue_range(group, u, v, modulus):
    """All (Dyck product, all-singleton product, width residue) triples."""
    if type(modulus) is not int or modulus < 1:
        raise ValueError('positive modulus required')
    uv = group.product[u][v]
    generators = [(group.conjugate(group.power(u, j), uv), uv, 1 % modulus)
                  for j in range(group.orders[u])]
    start = group.identity, group.identity, 0
    seen, queue = {start}, deque([start])
    while queue:
        a, b, residue = queue.popleft()
        for left, right, step in generators:
            item = group.product[a][left], group.product[b][right], (residue+step) % modulus
            if item not in seen:
                seen.add(item)
                queue.append(item)
    return seen


def _word_product(group, u, v, word):
    value = group.identity
    for bit in word:
        value = group.product[value][u if bit == '1' else v]
    return value


def residue_certificate(group, u, v, max_summaries=100000, max_width=1000):
    """Search actual sweep forests until they force every full-range pair.

Shortest-word summaries are finalized by a nonnegative-cost grammar
search. Limits are explicit and an incomplete result proves nothing.
Only retained forest witnesses are expanded into literal state tuples.
"""
    if any(type(n) is not int or n < 1 for n in (max_summaries, max_width)):
        raise ValueError('positive finite search limits required')
    size, identity = len(group.product), group.identity
    modulus = 3*lcm(group.orders[u], group.orders[v])
    target = residue_range(group, u, v, modulus)
    partitions = [_Partition(size) for _ in range(modulus)]
    targets = [[] for _ in range(modulus)]
    for a, b, residue in target:
        targets[residue].append((a, b))
    satisfied = [all(a == b for a, b in row) for row in targets]
    forest = []
    queue, serial, candidates, final = [], count(), {}, {}
    starting = {q: [] for q in TRANSITIONS}
    ending = {q: [] for q in TRANSITIONS}
    concatenations = wrappings = 0

    def offer(key, width, derivation):
        if key in final or width > max_width:
            return
        previous = candidates.get(key)
        if previous is None or width < previous[0]:
            entry = width, next(serial), derivation
            candidates[key] = entry
            heappush(queue, (width, entry[1], key))

    def expand(key):
        # Iterative expansion also handles deep but compact derivation DAGs.
        chunks, todo = [], [('summary', key)]
        while todo:
            kind, value = todo.pop()
            if kind == 'literal':
                chunks.append(value)
                continue
            derivation = final[value][1]
            if derivation[0] == 'concat':
                todo.extend((('summary', derivation[2]), ('summary', derivation[1])))
            elif derivation[0] == 'wrap':
                todo.extend((('literal', '0'), ('summary', derivation[1]), ('literal', '1')))
        return ''.join(chunks)

    for q in TRANSITIONS:
        offer((q, q, identity, identity, 0), 0, ('empty',))

    while queue and not all(satisfied) and len(final) < max_summaries:
        width, order, key = heappop(queue)
        if key in final or candidates[key][1] != order:
            continue
        _, _, derivation = candidates.pop(key)
        final[key] = width, derivation
        first, last, before, emitted, residue = key
        if first == 'N':
            after = group.product[emitted][_word_product(group, u, v, FINAL[last])]
            if partitions[residue].join(before, after):
                word = expand(key)
                state = decode_composition(word)[:-1]
                assert len(state) == width and is_ballot(state, 0)
                assert group.word(u, v, state) == before
                assert group.word(u, v, sweep(state)) == after
                forest.append({'residue': residue, 'width': width, 'source': list(state),
                               'before': before, 'after': after})
                satisfied[residue] = all(partitions[residue].find(a) == partitions[residue].find(b)
                                         for a, b in targets[residue])
        if all(satisfied):
            break

        # Complete a grammar concatenation as soon as both children exist.
        for left in ending[first]:
            a, _, p, q, r = left
            offer((a, last, group.product[p][before], group.product[q][emitted],
                   (r+residue) % modulus), final[left][0]+width, ('concat', left, key))
            concatenations += 1
        for right in starting[last]:
            _, b, p, q, r = right
            offer((first, b, group.product[before][p], group.product[emitted][q],
                   (residue+r) % modulus), width+final[right][0], ('concat', key, right))
            concatenations += 1
        if first == last:
            offer((first, last, group.product[before][before], group.product[emitted][emitted],
                   2*residue % modulus), 2*width, ('concat', key, key))
            concatenations += 1

        for outer, transitions in TRANSITIONS.items():
            prefix, next_state = transitions['1']
            if next_state != first:
                continue
            suffix, end_state = TRANSITIONS[last]['0']
            out = group.product[group.product[_word_product(group, u, v, prefix)][emitted]][
                _word_product(group, u, v, suffix)]
            offer((outer, end_state, group.product[group.product[u][before]][v], out,
                   (residue+1) % modulus), width+1, ('wrap', key))
            wrappings += 1
        starting[first].append(key)
        ending[last].append(key)

    complete = all(satisfied)
    witness_bound = max((edge['width'] for edge in forest), default=0)
    return {'status': 'complete' if complete else 'incomplete', 'u': u, 'v': v,
            'group_order': size, 'modulus': modulus, 'full_range_triples': len(target),
            'maximum_witness_width': witness_bound, 'forest': forest,
            'unresolved_residues': [r for r, done in enumerate(satisfied) if not done],
            'limits': {'summaries': max_summaries, 'witness_width': max_width},
            'work': {'finalized_summaries': len(final), 'queued_summaries': len(candidates),
                     'concatenation_candidates': concatenations, 'wrapping_candidates': wrappings,
                     'literal_sweeps': len(forest), 'full_catalan_domains_enumerated': 0,
                     'canonical_orbit_sweeps': 0}}


def verify_residue_certificate(group, record):
    """Check literals, forests, residue bookkeeping and the full group range."""
    if record['status'] != 'complete':
        raise ValueError('incomplete residue certificate')
    u, v, modulus = record['u'], record['v'], record['modulus']
    size = len(group.product)
    if modulus != 3*lcm(group.orders[u], group.orders[v]):
        raise ValueError('wrong width modulus')
    partitions = [_Partition(size) for _ in range(modulus)]
    for edge in record['forest']:
        state = tuple(edge['source'])
        if not state or not is_ballot(state, 0) or len(state) != edge['width']:
            raise ValueError('invalid Catalan witness')
        residue = len(state) % modulus
        before, after = group.word(u, v, state), group.word(u, v, sweep(state))
        if (residue, before, after) != (edge['residue'], edge['before'], edge['after']):
            raise ValueError('witness products or residue do not agree')
        if not partitions[residue].join(before, after):
            raise ValueError('redundant forest edge')
    target = residue_range(group, u, v, modulus)
    if not all(partitions[r].find(a) == partitions[r].find(b) for a, b, r in target):
        raise ValueError('forest does not force the full Dyck range')
    bound = max((edge['width'] for edge in record['forest']), default=0)
    if bound != record['maximum_witness_width']:
        raise ValueError('incorrect witness-width bound')
    commutator = group.product[group.product[group.product[group.inverse[u]][v]][u]][group.inverse[v]]
    c = group.orders[commutator]
    return {'verified_forest_edges': len(record['forest']), 'verified_range_triples': len(target),
            'maximum_witness_width': bound, 'commutator_order': c,
            'exact_collapse_from_width': bound+c*modulus,
            'replication_block_width': modulus*(max(2, c)+1),
            'full_catalan_domains_enumerated': 0}


def extend_root_contexts(group, certificate, rounds=2):
    """Add literal inert root-prefix contexts to a possibly partial forest.

This is a finite acceleration, not an assumption that these contexts are
complete. Only the independent all-range check can certify completion.
"""
    if type(rounds) is not int or rounds < 0:
        raise ValueError('nonnegative context-round bound required')
    result = dict(certificate)
    result['forest'] = list(certificate['forest'])
    result['work'] = dict(certificate['work'])
    result['limits'] = dict(certificate['limits'], root_context_rounds=rounds)
    u, v, modulus = result['u'], result['v'], result['modulus']
    partitions = [_Partition(len(group.product)) for _ in range(modulus)]
    for edge in result['forest']:
        partitions[edge['residue']].join(edge['before'], edge['after'])
    target = residue_range(group, u, v, modulus)

    def unresolved():
        return sorted({r for a, b, r in target if partitions[r].find(a) != partitions[r].find(b)})

    roots = []
    for width in range(3, modulus+3):
        source = root(width)
        image = (width-1, 1)+(0,)*(width-2)
        roots.append((source, group.word(u, v, source), group.word(u, v, image)))
    candidates = literal_sweeps = used_rounds = 0
    for _ in range(rounds):
        if not unresolved():
            break
        used_rounds += 1
        for edge in list(result['forest']):
            for prefix, left, right in roots:
                candidates += 1
                before, after = group.product[left][edge['before']], group.product[right][edge['after']]
                width = len(prefix)+edge['width']
                residue = width % modulus
                if partitions[residue].join(before, after):
                    source = prefix+tuple(edge['source'])
                    assert is_ballot(source, 0) and group.word(u, v, source) == before
                    assert group.word(u, v, sweep(source)) == after
                    literal_sweeps += 1
                    result['forest'].append({'residue': residue, 'width': width, 'source': list(source),
                                             'before': before, 'after': after})
    remaining = unresolved()
    result['status'] = 'incomplete' if remaining else 'complete'
    result['unresolved_residues'] = remaining
    result['maximum_witness_width'] = max((e['width'] for e in result['forest']), default=0)
    result['work'].update({'root_context_rounds': used_rounds, 'root_prefix_candidates': candidates,
                           'root_prefix_literal_sweeps': literal_sweeps,
                           'literal_sweeps': result['work']['literal_sweeps']+literal_sweeps})
    return result


def neutral_filler(group, u, v, width):
    """A neutral, inert prefix at every sufficiently large multiple of M."""
    modulus = 3*lcm(group.orders[u], group.orders[v])
    c_element = group.product[group.product[group.product[group.inverse[u]][v]][u]][group.inverse[v]]
    c = group.orders[c_element]
    if type(width) is not int or width % modulus or width < c*modulus:
        raise ValueError('filler width must be a multiple of M and at least c*M')
    result = root(modulus)*(c-1)+root(width-(c-1)*modulus)
    image = sweep(result)
    assert group.word(u, v, result) == group.word(u, v, image) == group.identity
    assert image[-1] == 0 and is_ballot(result, 0)
    return result


def filter_survivor_bound(group, certificate, width):
    """Necessary false-positive count for a sound Boolean group readout.

Soundness means accepting the entire canonical cycle and is an assumption
of this bound, not something this function tries to verify by traversal.
"""
    verification = verify_residue_certificate(group, certificate)
    minimum = max(4, verification['exact_collapse_from_width'])
    if type(width) is not int or width < minimum:
        raise ValueError('width is below the certified lifting threshold')
    t = (width-verification['exact_collapse_from_width'])//verification['replication_block_width']
    size = len(group.product)
    foreign_prefix_states = 3*catalan_number(width-4)
    if size == 1:
        rejected_case = None
        lower = foreign_prefix_states
    else:
        numerator = 1 << max(0, t-1)
        denominator = (size-1)*(2 if t == 0 else 1)
        rejected_case = (numerator+denominator-1)//denominator
        lower = min(foreign_prefix_states, rejected_case)
    return {'width': width, 'replication_bits': t, 'false_positive_lower_bound': lower,
            'rejects_at_least_one_state_lower_bound': rejected_case,
            'accepts_every_state_lower_bound': foreign_prefix_states,
            'assumption': 'Boolean readout accepts every canonical state',
            'literal_canonical_sweeps': 0, 'literal_domain_states_enumerated': 0}


def lifted_witness(group, certificate, edge, width, bits, padding=None):
    """One literal member of the fixed-width replicated forest family."""
    bits = tuple(bits)
    if any(type(bit) is not int or bit not in (0, 1) for bit in bits):
        raise ValueError('binary choices required')
    u, v = certificate['u'], certificate['v']
    padding = reversible_padding(group, u, v) if padding is None else padding
    filler = neutral_filler(group, u, v, width-edge['width']-len(bits)*padding['padding_width'])
    source = tuple(a for bit in bits for a in padding['blocks'][bit])+filler+tuple(edge['source'])
    after = sweep(source)
    assert len(source) == width and is_ballot(source, 0)
    assert (group.word(u, v, source), group.word(u, v, after)) == (edge['before'], edge['after'])
    return source
