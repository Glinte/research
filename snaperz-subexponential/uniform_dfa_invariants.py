"""Exact uniform and eventual invariant readouts of a supplied binary DFA.

Nonempty-Dyck summary grammars distinguish finite-width defects from
pumpable defects. No canonical orbit or Catalan domain is enumerated.
"""

from collections import deque

from balanced_block_filters import DeterministicAutomaton
from binary_sweep_transducer import FINAL, TRANSITIONS


class CompileLimit(RuntimeError):
    pass


def _feed(automaton, state, word):
    for bit in word:
        state = (automaton.one if bit == '1' else automaton.zero)[state]
    return state


def _combined(automaton, modulus, cap):
    states = [('N', automaton.start, automaton.start, 0)]
    ids, zero, one = {states[0]: 0}, [], []
    for transducer, before, after, residue in states:
        for bit, table in (('0', zero), ('1', one)):
            emitted, following = TRANSITIONS[transducer][bit]
            point = (following, (automaton.one if bit == '1' else automaton.zero)[before],
                     _feed(automaton, after, emitted), (residue+(bit == '0')) % modulus)
            if point not in ids:
                if len(states) == cap:
                    raise CompileLimit('combined-state cap')
                ids[point] = len(states)
                states.append(point)
            table.append(ids[point])
    return states, zero, one


def _summaries(zero, one, max_summaries, max_attempts, work):
    size = len(zero)
    outgoing, incoming, predecessors = [set() for _ in zero], [set() for _ in zero], [[] for _ in zero]
    for s, t in enumerate(one):
        predecessors[t].append(s)
    summaries, ids, pending = [], {}, deque()

    def add(s, t, proof):
        work['summary_attempts'] += 1
        if work['summary_attempts'] > max_attempts:
            raise CompileLimit('summary-attempt cap')
        if (s, t) in ids:
            return
        if len(summaries) == max_summaries:
            raise CompileLimit('summary cap')
        ids[s, t] = len(summaries)
        summaries.append([s, t]+proof)
        outgoing[s].add(t)
        incoming[t].add(s)
        pending.append(len(summaries)-1)

    for s in range(size):
        add(s, zero[one[s]], [0])  # The nonempty word 10.
    while pending:
        index = pending.popleft()
        s, t = summaries[index][:2]
        for u in tuple(incoming[s]):
            add(u, t, [2, ids[u, s], index])
        for v in tuple(outgoing[t]):
            add(s, v, [2, index, ids[t, v]])
        for u in predecessors[s]:
            add(u, zero[t], [1, index])
    work['summaries'] = len(summaries)
    return summaries


def _grammar(zero, one, summaries, cap):
    """Reconstruct every productive production and check closure and proofs."""
    size, ids = len(zero), {}
    outgoing, incoming = [set() for _ in zero], [set() for _ in zero]
    first_widths = []
    for index, row in enumerate(summaries):
        if len(row) < 3:
            raise ValueError('malformed summary')
        s, t, kind = row[:3]
        if any(type(v) is not int or not 0 <= v < size for v in (s, t)) or (s, t) in ids:
            raise ValueError('invalid or duplicate summary endpoints')
        if kind == 0 and len(row) == 3:
            if zero[one[s]] != t:
                raise ValueError('incorrect base production')
            width = 1
        elif kind == 1 and len(row) == 4:
            child = row[3]
            if type(child) is not int or not 0 <= child < index:
                raise ValueError('wrap proof must reference an earlier summary')
            a, b = summaries[child][:2]
            if one[s] != a or zero[b] != t:
                raise ValueError('incorrect wrap endpoints')
            width = first_widths[child]+1
        elif kind == 2 and len(row) == 5:
            left, right = row[3:]
            if any(type(v) is not int or not 0 <= v < index for v in (left, right)):
                raise ValueError('concatenation proofs must reference earlier summaries')
            a, b = summaries[left][:2]
            c, d = summaries[right][:2]
            if (a, b, d) != (s, c, t):
                raise ValueError('incorrect concatenation endpoints')
            width = first_widths[left]+first_widths[right]
        else:
            raise ValueError('unknown summary proof')
        first_widths.append(width)
        ids[s, t] = index
        outgoing[s].add(t)
        incoming[t].add(s)
    productions = [[] for _ in summaries]
    count = 0

    def add(pair, production):
        nonlocal count
        if pair not in ids:
            raise ValueError('summary relation is not closed')
        count += 1
        if count > cap:
            raise CompileLimit('productive-production cap')
        productions[ids[pair]].append(production)

    for s in range(size):
        add((s, zero[one[s]]), (0,))
        for b in outgoing[one[s]]:
            add((s, zero[b]), (1, ids[one[s], b]))
    for middle in range(size):
        for s in incoming[middle]:
            for t in outgoing[middle]:
                add((s, t), (2, ids[s, middle], ids[middle, t]))
    return productions, first_widths, count


def _summary_bounds(productions):
    """None means unbounded; otherwise return the exact maximum width."""
    dependencies = [set(child for rule in rules for child in rule[1:]) for rules in productions]
    parents = [set() for _ in productions]
    for parent, children in enumerate(dependencies):
        for child in children:
            parents[child].add(parent)
    remaining = [len(children) for children in dependencies]
    pending = deque(i for i, degree in enumerate(remaining) if not degree)
    bounds = [None]*len(productions)
    while pending:
        summary = pending.popleft()
        maximum = 0
        for rule in productions[summary]:
            if rule[0] == 0:
                value = 1
            elif rule[0] == 1:
                value = 1+bounds[rule[1]]
            else:
                value = bounds[rule[1]]+bounds[rule[2]]
            maximum = max(maximum, value)
        assert maximum >= 1
        bounds[summary] = maximum
        for parent in parents[summary]:
            remaining[parent] -= 1
            if not remaining[parent]:
                pending.append(parent)
    return bounds


def _root_graph(automaton, modulus, cap):
    vertices, ids, pending = [], {}, deque()
    predecessors = [[] for _ in range(automaton.size)]
    for s, t in enumerate(automaton.one):
        predecessors[t].append(s)

    def add(point, parent):
        if point in ids:
            return
        if len(vertices) == cap:
            raise CompileLimit('root-summary cap')
        ids[point] = len(vertices)
        vertices.append([*point, parent])
        pending.append(len(vertices)-1)

    for s in range(automaton.size):
        add((s, automaton.zero[automaton.one[s]], 1 % modulus), None)
    while pending:
        parent = pending.popleft()
        s, t, r = vertices[parent][:3]
        for a in predecessors[s]:
            add((a, automaton.zero[t], (r+1) % modulus), parent)
    return vertices


def _root_bounds(automaton, modulus, vertices):
    ids, first_widths = {}, []
    for index, (s, t, residue, parent) in enumerate(vertices):
        if any(type(v) is not int or not 0 <= v < automaton.size for v in (s, t)):
            raise ValueError('invalid root endpoints')
        if type(residue) is not int or not 0 <= residue < modulus or (s, t, residue) in ids:
            raise ValueError('invalid or duplicate root residue')
        if parent is None:
            if (t, residue) != (automaton.zero[automaton.one[s]], 1 % modulus):
                raise ValueError('incorrect root seed')
            width = 1
        else:
            if type(parent) is not int or not 0 <= parent < index:
                raise ValueError('root proof must reference an earlier summary')
            a, b, r = vertices[parent][:3]
            if (automaton.one[s], t, residue) != (a, automaton.zero[b], (r+1) % modulus):
                raise ValueError('incorrect root wrap')
            width = first_widths[parent]+1
        ids[s, t, residue] = index
        first_widths.append(width)
    seeds = {ids.get((s, automaton.zero[automaton.one[s]], 1 % modulus)) for s in range(automaton.size)}
    if None in seeds:
        raise ValueError('missing root seed')
    predecessors = [[] for _ in range(automaton.size)]
    for s, t in enumerate(automaton.one):
        predecessors[t].append(s)
    graph, indegree = [], [0]*len(vertices)
    for s, t, residue, _ in vertices:
        row = []
        for a in predecessors[s]:
            target = ids.get((a, automaton.zero[t], (residue+1) % modulus))
            if target is None:
                raise ValueError('root summaries are not closed')
            row.append(target)
            indegree[target] += 1
        graph.append(row)
    pending = deque(i for i, degree in enumerate(indegree) if not degree)
    lengths = [1 if i in seeds else 0 for i in range(len(vertices))]
    bounds = [None]*len(vertices)
    while pending:
        vertex = pending.popleft()
        assert lengths[vertex] >= 1
        bounds[vertex] = lengths[vertex]
        for target in graph[vertex]:
            lengths[target] = max(lengths[target], lengths[vertex]+1)
            indegree[target] -= 1
            if not indegree[target]:
                pending.append(target)
    return bounds, first_widths


def _merge_bound(table, key, maximum, witness):
    if key not in table or (table[key][0] is not None and (maximum is None or maximum > table[key][0])):
        table[key] = maximum, witness


def _output_bounds(automaton, states, summaries, bounds, roots, root_bounds, residues):
    edges, outputs = {}, {}
    for index, row in enumerate(summaries):
        s, t = row[:2]
        transducer, before, after, residue = states[t]
        if s == 0 and residue in residues:
            following = _feed(automaton, after, FINAL[transducer])
            _merge_bound(edges, (before, following), bounds[index], index)
    for index, (s, t, residue, _) in enumerate(roots):
        if s == automaton.start and residue in residues:
            _merge_bound(outputs, t, root_bounds[index], index)
    return ([{'states': list(pair), 'maximum_width': bound, 'witness': witness}
             for pair, (bound, witness) in sorted(edges.items())],
            [{'state': state, 'maximum_width': bound, 'witness': witness}
             for state, (bound, witness) in sorted(outputs.items())])


def _partition(size, edges, outputs, eventual):
    parents = list(range(size))

    def find(s):
        while parents[s] != s:
            parents[s] = parents[parents[s]]
            s = parents[s]
        return s

    for edge in edges:
        if not eventual or edge['maximum_width'] is None:
            s, t = map(find, edge['states'])
            parents[t] = s
    groups = {}
    for s in range(size):
        groups.setdefault(find(s), []).append(s)
    components = sorted(groups.values())
    root_outputs = {row['state'] for row in outputs if not eventual or row['maximum_width'] is None}
    accepted = sorted(s for component in components if root_outputs.intersection(component) for s in component)
    component_of = {s: i for i, component in enumerate(components) for s in component}
    forced = set(accepted)
    possible_failures = [edge['maximum_width'] for edge in edges
                         if component_of[edge['states'][0]] != component_of[edge['states'][1]]
                         and not set(edge['states']) <= forced]
    possible_failures += [row['maximum_width'] for row in outputs if row['state'] not in forced]
    assert all(width is not None for width in possible_failures)
    return {'components': components, 'root_outputs': sorted(root_outputs), 'minimum_accepting': accepted,
            'family_soundness_cutoff': 1+max([0]+possible_failures)}


def readout_certificate(record, accepted):
    if record['status'] != 'complete':
        raise ValueError('a completed invariant compiler certificate is required')
    accepted = set(accepted)
    size = len(record['automaton']['zero'])
    if any(type(s) is not int or not 0 <= s < size for s in accepted):
        raise ValueError('valid accepting states required')
    edges = [edge for edge in record['sweep_edges'] if (edge['states'][0] in accepted) != (edge['states'][1] in accepted)]
    roots = [row for row in record['root_outputs'] if row['state'] not in accepted]
    invariant = all(row['maximum_width'] is not None for row in edges)
    normalized = all(row['maximum_width'] is not None for row in roots)
    cutoff = (1+max([0]+[row['maximum_width'] for row in edges+roots]) if invariant and normalized else None)
    return {'all_width_invariant': not edges, 'all_width_root_normalized': not roots,
            'eventually_invariant': invariant, 'eventually_root_normalized': normalized,
            'soundness_cutoff': cutoff,
            'violating_sweep_edges': edges, 'rejected_root_outputs': roots}


def compile_uniform_invariants(automaton, modulus=1, residues=None, *, max_combined_states=5000,
                               max_summaries=100000, max_productions=2000000,
                               max_attempts=5000000, max_root_summaries=100000):
    if type(modulus) is not int or modulus < 1:
        raise ValueError('positive width modulus required')
    residues = list(range(modulus)) if residues is None else sorted(set(residues))
    if any(type(r) is not int or not 0 <= r < modulus for r in residues):
        raise ValueError('valid width residues required')
    if any(type(v) is not int or v < 1 for v in (max_combined_states, max_summaries, max_productions,
                                               max_attempts, max_root_summaries)):
        raise ValueError('positive compiler caps required')
    work = {'summary_attempts': 0, 'canonical_orbit_sweeps': 0, 'Catalan_states_enumerated': 0}
    try:
        states, zero, one = _combined(automaton, modulus, max_combined_states)
        work['combined_states'] = len(states)
        summaries = _summaries(zero, one, max_summaries, max_attempts, work)
        productions, first_widths, count = _grammar(zero, one, summaries, max_productions)
        bounds = _summary_bounds(productions)
        work.update({'productive_productions': count, 'unbounded_summaries': sum(v is None for v in bounds)})
        roots = _root_graph(automaton, modulus, max_root_summaries)
        root_bounds, root_widths = _root_bounds(automaton, modulus, roots)
        work['root_summaries'] = len(roots)
    except CompileLimit as exc:
        return {'status': 'budget', 'reason': str(exc), 'work': work}
    edges, outputs = _output_bounds(automaton, states, summaries, bounds, roots, root_bounds, set(residues))
    result = {'status': 'complete',
              'automaton': {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start},
              'modulus': modulus, 'residues': residues, 'combined_states': [list(v) for v in states],
              'combined_zero': zero, 'combined_one': one, 'summaries': summaries,
              'summary_width_bounds': bounds, 'root_summaries': roots, 'root_width_bounds': root_bounds,
              'sweep_edges': edges, 'root_outputs': outputs, 'work': work}
    for name, eventual in (('all_width', False), ('eventual', True)):
        partition = _partition(automaton.size, edges, outputs, eventual)
        partition['readout'] = readout_certificate(result, partition['minimum_accepting'])
        assert partition['readout']['soundness_cutoff'] is not None
        if not eventual:
            assert partition['readout']['all_width_invariant'] and partition['readout']['all_width_root_normalized']
        result[name] = partition
    return result


def verify_uniform_certificate(record, *, max_productions=2000000):
    if record['status'] != 'complete':
        raise ValueError('a completed invariant compiler certificate is required')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    modulus, residues = record['modulus'], record['residues']
    if type(modulus) is not int or modulus < 1 or len(residues) != len(set(residues)) or any(
            type(r) is not int or not 0 <= r < modulus for r in residues):
        raise ValueError('invalid width condition')
    states, zero, one = _combined(automaton, modulus, len(record['combined_states'])+1)
    if ([list(v) for v in states], zero, one) != (record['combined_states'], record['combined_zero'], record['combined_one']):
        raise ValueError('incorrect combined machine')
    productions, _, count = _grammar(zero, one, record['summaries'], max_productions)
    bounds = _summary_bounds(productions)
    root_bounds, _ = _root_bounds(automaton, modulus, record['root_summaries'])
    if bounds != record['summary_width_bounds'] or root_bounds != record['root_width_bounds']:
        raise ValueError('incorrect finite or unbounded width claims')
    edges, outputs = _output_bounds(automaton, states, record['summaries'], bounds,
                                    record['root_summaries'], root_bounds, set(residues))
    if edges != record['sweep_edges'] or outputs != record['root_outputs']:
        raise ValueError('incorrect sweep or root output bounds')
    for name, eventual in (('all_width', False), ('eventual', True)):
        partition = _partition(automaton.size, edges, outputs, eventual)
        partition['readout'] = readout_certificate(record, partition['minimum_accepting'])
        if partition != record[name]:
            raise ValueError('incorrect invariant partition or normalized readout')
    return {'combined_states': len(states), 'summaries': len(record['summaries']),
            'productive_productions': count, 'all_width_components': len(record['all_width']['components']),
            'eventual_components': len(record['eventual']['components']),
            'eventual_soundness_cutoff': record['eventual']['readout']['soundness_cutoff']}


def expand_summary_witness(record, index, *, max_width=10000, maximum=False):
    if record['status'] != 'complete' or type(index) is not int or not 0 <= index < len(record['summaries']):
        raise ValueError('a valid summary of a complete certificate is required')
    if type(max_width) is not int or max_width < 1:
        raise ValueError('positive expanded-width cap required')
    productions = None
    if maximum:
        width = record['summary_width_bounds'][index]
        if width is None:
            raise ValueError('an unbounded summary has no maximum-width witness')
        if width <= max_width:
            productions, _, _ = _grammar(record['combined_zero'], record['combined_one'], record['summaries'], 2000000)
    else:
        widths = []
        for row in record['summaries'][:index+1]:
            widths.append(1 if row[2] == 0 else 1+widths[row[3]] if row[2] == 1 else widths[row[3]]+widths[row[4]])
        width = widths[index]
    if width > max_width:
        return {'status': 'budget', 'reason': 'expanded witness width cap', 'width': width}
    chunks, pending = [], [('summary', index)]
    while pending:
        kind, value = pending.pop()
        if kind == 'literal':
            chunks.append(value)
            continue
        if maximum:
            bounds = record['summary_width_bounds']
            def rule_width(rule):
                return 1 if rule[0] == 0 else 1+bounds[rule[1]] if rule[0] == 1 else bounds[rule[1]]+bounds[rule[2]]
            rule = max(productions[value], key=rule_width)
        else:
            rule = record['summaries'][value][2:]
        if rule[0] == 0:
            chunks.append('10')
        elif rule[0] == 1:
            pending.extend([('literal', '0'), ('summary', rule[1]), ('literal', '1')])
        else:
            pending.extend([('summary', rule[2]), ('summary', rule[1])])
    return {'status': 'complete', 'word': ''.join(chunks), 'width': width}


def minimum_filter_growth(record, mode='eventual'):
    from root_family_transfer import analyze_growth, build_transfer, verify_growth
    verify_uniform_certificate(record)
    if mode not in ('all_width', 'eventual'):
        raise ValueError('all_width or eventual mode required')
    data, modulus = record['automaton'], record['modulus']
    size = len(data['zero'])
    zero = tuple(data['zero'][s]*modulus+(r+1) % modulus for s in range(size) for r in range(modulus))
    one = tuple(data['one'][s]*modulus+r for s in range(size) for r in range(modulus))
    automaton = DeterministicAutomaton(zero, one, data['start']*modulus)
    accepted = {s*modulus+r for s in record[mode]['minimum_accepting'] for r in record['residues']}
    transfer = build_transfer(automaton, accepted)
    if transfer['status'] != 'complete':
        return {'status': 'budget', 'stage': 'root-family transfer', 'transfer': transfer}
    growth = analyze_growth(transfer)
    verify_growth(transfer, growth)
    return {'status': 'complete', 'mode': mode, 'minimum_accepting': record[mode]['minimum_accepting'],
            'soundness_cutoff': record[mode]['readout']['soundness_cutoff'],
            'transfer': transfer, 'growth': growth,
            'enumeration_obstructed_for_every_normalized_invariant_readout': growth['classification'] == 'exponential'}


def invariant_score_family(record, mode='eventual'):
    """Export the complete affine normalized-readout family to the score solver."""
    from algebraic_membership import Automaton, Poly
    verify_uniform_certificate(record)
    if mode not in ('all_width', 'eventual'):
        raise ValueError('all_width or eventual mode required')
    partition, data = record[mode], record['automaton']
    forced = set(partition['minimum_accepting'])
    free = [component for component in partition['components'] if not forced.intersection(component)]
    beta = {s: 1 for s in forced}
    for index, component in enumerate(free):
        variable = Poly.variable(len(free), index)
        beta.update({s: variable for s in component})
    matrices = tuple([{target: 1} for target in data[bit]] for bit in ('zero', 'one'))
    model = Automaton(matrices, {data['start']: 1}, beta)
    return model, {'mode': mode, 'parameter_components': free, 'parameters': len(free),
                   'forced_one_states': sorted(forced), 'modulus': record['modulus'],
                   'residues': record['residues'], 'valid_from_width': partition['family_soundness_cutoff'],
                   'canonical_isolation_certified': False, 'canonical_orbit_sweeps': 0}
