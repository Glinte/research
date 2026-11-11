"""Symbolic root-composition transitions and canonical-anchor repairs.

All counts concern survivors in an explicit joint-promise subfamily.
Neither membership in the canonical cycle nor its period is inferred.
"""

from copy import deepcopy

from balanced_block_filters import (
    DeterministicAutomaton, _orbit, _path, _power_state, _reachable,
    is_root_composition,
)
from joint_sector_filters import PREFIX
from local_score_obstruction import sector


class ProfileLimit(RuntimeError):
    pass


def _power(mapping, start, exponent):
    history, transient, period = _orbit(mapping, start)
    return _power_state(history, transient, period, exponent)


def _ones_map(automaton):
    return tuple(automaton.zero[automaton.one[s]] for s in range(automaton.size))


def anchor_outputs(automaton, width):
    if type(width) is not int or width < 4 or width % 2:
        raise ValueError('even width at least four required')
    cell = _ones_map(automaton)
    inverse = _power(automaton.one, cell[automaton.start], width-1)
    inverse = _power(automaton.zero, inverse, width-1)
    return {'ones': _power(cell, automaton.start, width), 'inverse_root': inverse}


class BlockProfile:
    """Count all width-L sector root blocks; retain witnesses for each edge."""

    def __init__(self, automaton, width, max_additions=2000000):
        if type(width) is not int or width < 0 or width % 2:
            raise ValueError('nonnegative even block width required')
        if type(max_additions) is not int or max_additions < 1:
            raise ValueError('positive integer addition cap required')
        q, m = automaton.size, width//2
        additions = q*q*m*(m+1)//2
        if additions > max_additions:
            raise ProfileLimit('symbolic transition additions exceed their explicit cap')
        self.automaton, self.width = automaton, width
        self.counts = [[[int(s == t) for t in range(q)] for s in range(q)]]
        self.atoms = [None]
        one_power, zero_power = list(range(q)), list(range(q))
        cell = _ones_map(automaton)
        for j in range(1, m+1):
            for _ in range(1 if j == 1 else 2):
                one_power = [automaton.one[s] for s in one_power]
                zero_power = [automaton.zero[s] for s in zero_power]
            self.atoms.append(tuple(zero_power[one_power[cell[s]]] for s in range(q)))
        for length in range(1, m+1):
            rows = [[0]*q for _ in range(q)]
            for j in range(1, length+1):
                for s in range(q):
                    source = self.counts[length-j][self.atoms[j][s]]
                    for t, count in enumerate(source):
                        rows[s][t] += count
            self.counts.append(rows)
        self.matrix = self.counts[m]
        self.support = [[t for t, count in enumerate(row) if count] for row in self.matrix]
        expected = 1 if not m else 1 << (m-1)
        assert all(sum(row) == expected for row in self.matrix)
        self.work = {'integer_additions': additions, 'count_tables': m+1,
                     'alphabet_size': expected, 'blocks_enumerated': 0,
                     'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}

    def witness(self, start, target):
        q = self.automaton.size
        if any(type(s) is not int or not 0 <= s < q for s in (start, target)):
            raise ValueError('valid endpoint states required')
        remaining, current, physical = self.width//2, start, []
        if not self.counts[remaining][start][target]:
            raise ValueError('no block realizes this transition')
        while remaining:
            j = next(j for j in range(1, remaining+1)
                     if self.counts[remaining-j][self.atoms[j][current]][target])
            physical.extend((1, 2*j-1)+(0,)*(2*j-2))
            current = self.atoms[j][current]
            remaining -= j
        assert current == target
        return tuple(physical)


def family_distribution(automaton, width, max_additions=2000000):
    """Exact output counts for O_4 followed by every sector root composition."""
    anchor_outputs(automaton, width)  # Validate the width.
    profile = BlockProfile(automaton, width-4, max_additions)
    return {'width': width, 'counts_by_final_state': profile.matrix[automaton.read(PREFIX)],
            'work': profile.work, 'canonical_membership': 'not_determined'}


def _graph(profile, period):
    return {(s, phase): [(t, (phase+1) % period) for t in profile.support[s]]
            for s in range(profile.automaton.size) for phase in range(period)}


def _component(graph, target):
    reverse = {v: [] for v in graph}
    for before, row in graph.items():
        for after in row:
            reverse[after].append(before)
    component = _reachable(target, graph) & _reachable(target, reverse)
    return component


def anchor_certificate(automaton, width, block_width=8, *, max_additions=2000000):
    outputs = anchor_outputs(automaton, width)
    if type(block_width) is not int or block_width < 2 or block_width % 2:
        raise ValueError('positive even block width required')
    try:
        profile = BlockProfile(automaton, block_width, max_additions)
    except ProfileLimit as exc:
        return {'status': 'budget', 'reason': str(exc)}
    whole, remainder = divmod(width-4, block_width)
    cell, basic = _ones_map(automaton), _graph(profile, 1)
    start = automaton.read(PREFIX), 0
    for target_state in range(automaton.size):
        final = _power(cell, target_state, remainder)
        anchor = next((name for name, value in outputs.items() if value == final), None)
        if anchor is None:
            continue
        loops = []
        for label, after in enumerate(basic[target_state, 0]):
            path = _path(after, {(target_state, 0)}, basic)
            if path is not None:
                loops.append([label]+path)
        if not loops:
            continue
        loop = min(loops, key=lambda path: (len(path), path))
        period = len(loop)
        assert period <= automaton.size
        graph = _graph(profile, period)
        target = target_state, whole % period
        component = _component(graph, target)
        if any(after not in component for v in component for after in graph[v]):
            continue
        entry = _path(start, component, graph)
        if entry is None:
            continue
        fixed = len(entry)+len(component)-1
        if whole < fixed:
            continue
        assert fixed <= automaton.size*period-1
        return {'status': 'certified', 'claim': 'joint_promise_survivors',
                'assumption': 'the filter accepts the selected canonical anchor at this width',
                'automaton': {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start},
                'width': width, 'block_width': block_width, 'prefix': list(PREFIX),
                'transition_counts': profile.matrix,
                'anchor': anchor, 'anchor_final_state': final,
                'target_state': target_state, 'loop': loop,
                'component_vertices': [list(v) for v in sorted(component)],
                'entry_path': entry, 'repair_blocks': len(component)-1,
                'fixed_blocks': fixed, 'free_blocks': whole-fixed,
                'log2_survivor_lower_bound': (block_width//2-1)*(whole-fixed),
                'canonical_membership': 'not_determined', 'work': profile.work}
    return {'status': 'inconclusive', 'reason': 'no feasible closed-component anchor repair',
            'work': profile.work}


def _follow(graph, start, labels):
    current = start
    for label in labels:
        if type(label) is not int or not 0 <= label < len(graph[current]):
            raise ValueError('invalid path label')
        current = graph[current][label]
    return current


def verify_anchor_certificate(record, *, max_additions=2000000):
    if record['status'] != 'certified' or record['claim'] != 'joint_promise_survivors':
        raise ValueError('a complete survivor certificate is required')
    if record['assumption'] != 'the filter accepts the selected canonical anchor at this width':
        raise ValueError('the conditional acceptance assumption must be retained')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    outputs = anchor_outputs(automaton, record['width'])
    if tuple(record['prefix']) != PREFIX or record['canonical_membership'] != 'not_determined':
        raise ValueError('incorrect prefix or membership claim')
    block_width = record['block_width']
    if type(block_width) is not int or block_width < 2 or block_width % 2:
        raise ValueError('positive even block width required')
    profile = BlockProfile(automaton, block_width, max_additions)
    if profile.matrix != record['transition_counts']:
        raise ValueError('incorrect symbolic block transition counts')
    target_state, loop = record['target_state'], record['loop']
    if type(target_state) is not int or not 0 <= target_state < automaton.size or not 1 <= len(loop) <= automaton.size:
        raise ValueError('invalid loop endpoint or length')
    if _follow(_graph(profile, 1), (target_state, 0), loop) != (target_state, 0):
        raise ValueError('padding word does not close at the target')
    whole, remainder = divmod(record['width']-4, block_width)
    period = len(loop)
    graph = _graph(profile, period)
    target = target_state, whole % period
    component = {tuple(v) for v in record['component_vertices']}
    if len(component) != len(record['component_vertices']) or not component <= set(graph) or target not in component:
        raise ValueError('invalid component vertices')
    if any(after not in component for v in component for after in graph[v]):
        raise ValueError('component is not closed')
    if _component(graph, target) != component:
        raise ValueError('component is not strongly connected')
    current, outside = (automaton.read(PREFIX), 0), set()
    entry = record['entry_path']
    for label in entry:
        if current in component or current in outside:
            raise ValueError('entry must be simple before its first component visit')
        outside.add(current)
        current = _follow(graph, current, [label])
    if current not in component:
        raise ValueError('entry misses the component')
    fixed = len(entry)+len(component)-1
    if whole < fixed or fixed > automaton.size*period-1:
        raise ValueError('insufficient whole blocks or invalid repair budget')
    if (record['repair_blocks'], record['fixed_blocks'], record['free_blocks'], record['log2_survivor_lower_bound']) != (
            len(component)-1, fixed, whole-fixed, (block_width//2-1)*(whole-fixed)):
        raise ValueError('incorrect family cardinality or repair length')
    final = _power(_ones_map(automaton), target_state, remainder)
    if record['anchor'] not in outputs or final != outputs[record['anchor']] or final != record['anchor_final_state']:
        raise ValueError('target suffix does not match the specified canonical anchor')
    return {'fixed_blocks': fixed, 'free_blocks': whole-fixed, 'loop_length': period,
            'log2_survivor_lower_bound': record['log2_survivor_lower_bound'],
            'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0, 'blocks_enumerated': 0}


def construct_anchor_survivor(record, middle):
    verify_anchor_certificate(record)
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    block_width, width = record['block_width'], record['width']
    middle = [tuple(block) for block in middle]
    if len(middle) != record['free_blocks'] or any(
            len(b) != block_width or not is_root_composition(b) or sector(b) != 0 for b in middle):
        raise ValueError('one aligned-sector root composition per free position required')
    profile = BlockProfile(automaton, block_width)
    graph, period = _graph(profile, len(record['loop'])), len(record['loop'])
    current, blocks = (automaton.read(PREFIX), 0), []

    def append_path(labels):
        nonlocal current
        for label in labels:
            after = graph[current][label]
            blocks.append(profile.witness(current[0], after[0]))
            current = after

    append_path(record['entry_path'])
    for block in middle:
        blocks.append(block)
        current = automaton.read(block, current[0]), (current[1]+1) % period
    whole, remainder = divmod(width-4, block_width)
    target = record['target_state'], whole % period
    component = {tuple(v) for v in record['component_vertices']}
    path = _path(current, {target}, graph, component)
    assert path is not None and len(path) <= record['repair_blocks']
    padding = record['repair_blocks']-len(path)
    assert padding % period == 0
    append_path(path)
    append_path(record['loop']*(padding//period))
    physical = PREFIX+tuple(x for block in blocks for x in block)+(1,)*remainder
    assert len(physical) == width and current == target
    assert is_root_composition(physical) and sector(physical) == 0
    assert automaton.read(physical) == record['anchor_final_state']
    return {'source': physical, 'shortest_repair_blocks': len(path), 'padding_blocks': padding,
            'anchor': record['anchor'], 'canonical_membership': 'not_determined',
            'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}


def lift_three_state_certificate(record, width):
    verify_anchor_certificate(record)
    if (len(record['automaton']['zero']) > 3 or record['block_width'] != 8
            or record['width'] < 20 or type(width) is not int or width < record['width']
            or (width-record['width']) % 48):
        raise ValueError('a three-state width-eight certificate and nonnegative 48-width lift required')
    result = deepcopy(record)
    added = (width-record['width'])//8
    result['width'] = width
    result['free_blocks'] += added
    result['log2_survivor_lower_bound'] += 3*added
    verify_anchor_certificate(result)
    return result
