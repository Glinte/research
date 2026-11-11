"""Exact-width filter collisions inside the erodible aligned sector.

Certificates count survivors, not certified noncanonical states. No
canonical orbit or erasure trajectory is used by these constructors.
"""

from balanced_block_filters import (
    DeterministicAutomaton, _graph, _orbit, _path, _power_state, _reachable,
    is_root_composition,
)
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from template_synthesis import prefix_color


PREFIX = (1, 1, 1, 1)


def sector_root_states(width):
    """All aligned-sector root compositions, including the empty state."""
    if type(width) is not int or width < 0 or width % 2:
        raise ValueError('nonnegative even integer width required')
    if not width:
        yield ()
        return
    half = width//2
    for mask in range(1 << (half-1)):
        parts, part = [], 1
        for cut in range(half-1):
            if mask >> cut & 1:
                parts.append(part)
                part = 1
            else:
                part += 1
        parts.append(part)
        yield tuple(x for j in parts for x in (1, 2*j-1)+(0,)*(2*j-2))


def _alphabet(width, blocks):
    if type(width) is not int or width < 2 or width % 2:
        raise ValueError('positive even block width required')
    blocks = [tuple(b) for b in blocks]
    if not blocks or len(set(blocks)) != len(blocks):
        raise ValueError('a nonempty distinct block alphabet is required')
    if any(len(b) != width or not is_root_composition(b) or sector(b) != 0 for b in blocks):
        raise ValueError('every free and repair block must be an aligned-sector root composition')
    if (1,)*width not in blocks:
        raise ValueError('the all-one block is required')
    return blocks


def joint_certificate(automaton, block_width=8, blocks=None, *,
                      max_blocks=10000, max_vertices=100000):
    if type(block_width) is not int or block_width < 2 or block_width % 2:
        raise ValueError('positive even block width required')
    if any(type(v) is not int or v < 1 for v in (max_blocks, max_vertices)):
        raise ValueError('positive integer construction caps required')
    if blocks is None:
        if 1 << (block_width//2-1) > max_blocks:
            return {'status': 'budget', 'reason': 'block alphabet exceeds its explicit cap'}
        blocks = sector_root_states(block_width)
    blocks = _alphabet(block_width, blocks)
    if len(blocks) > max_blocks:
        return {'status': 'budget', 'reason': 'block alphabet exceeds its explicit cap'}
    start = automaton.read(PREFIX)
    one_index = blocks.index((1,)*block_width)
    mapping = tuple(automaton.read(blocks[one_index], s) for s in range(automaton.size))
    history, transient, period = _orbit(mapping, start)
    if automaton.size*period > max_vertices:
        return {'status': 'budget', 'reason': 'phase graph exceeds its explicit vertex cap'}
    _, graph = _graph(automaton, blocks, period)
    reverse = {v: [] for v in graph}
    for before, targets in graph.items():
        for after in targets:
            reverse[after].append(before)
    cycle = {(history[k], k % period) for k in range(transient, transient+period)}
    anchor = min(cycle)
    component = _reachable(anchor, graph) & _reachable(anchor, reverse)
    closed = all(after in component for v in component for after in graph[v])
    record = {
        'status': 'certified' if closed else 'inconclusive',
        'claim': 'joint_promise_survivors',
        'automaton': {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start},
        'prefix': list(PREFIX), 'block_width': block_width,
        'blocks': [list(b) for b in blocks], 'all_one_index': one_index,
        'complete_alphabet': len(blocks) == 1 << (block_width//2-1),
        'all_one_transient': transient, 'phase_period': period,
        'component_vertices': [list(v) for v in sorted(component)],
        'closed_component': closed,
        'work': {'block_transition_evaluations': automaton.size*len(blocks),
                 'phase_vertices_constructed': len(graph),
                 'phase_edges_constructed': len(graph)*len(blocks),
                 'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0},
    }
    if closed:
        entry = next(k for k in range(transient+1) if (history[k], k % period) in component)
        repair = len(component)-1
        record.update({'entry_blocks': entry, 'repair_blocks': repair,
                       'fixed_blocks': entry+repair,
                       'minimum_whole_blocks': max(transient, entry+repair)})
        assert entry+repair <= automaton.size*period-1
    return record


def verify_joint_certificate(record):
    """Check the actual block transitions, closure, paths, and width budget."""
    if record['status'] != 'certified' or record['claim'] != 'joint_promise_survivors':
        raise ValueError('a complete survivor certificate is required')
    if tuple(record['prefix']) != PREFIX or not record['closed_component']:
        raise ValueError('incorrect prefix or closure claim')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    width = record['block_width']
    blocks = _alphabet(width, record['blocks'])
    if record['complete_alphabet'] != (len(blocks) == 1 << (width//2-1)):
        raise ValueError('incorrect alphabet completeness claim')
    one = record['all_one_index']
    if type(one) is not int or not 0 <= one < len(blocks) or blocks[one] != (1,)*width:
        raise ValueError('incorrect all-one index')
    start = automaton.read(PREFIX)
    mapping = tuple(automaton.read(blocks[one], s) for s in range(automaton.size))
    history, transient, period = _orbit(mapping, start)
    if (transient, period) != (record['all_one_transient'], record['phase_period']):
        raise ValueError('incorrect all-one orbit')
    _, graph = _graph(automaton, blocks, period)
    component = {tuple(v) for v in record['component_vertices']}
    if not component or len(component) != len(record['component_vertices']) or not component <= set(graph):
        raise ValueError('invalid component vertices')
    if any(after not in component for v in component for after in graph[v]):
        raise ValueError('component is not closed')
    reverse = {v: [] for v in component}
    for before in component:
        for after in graph[before]:
            reverse[after].append(before)
    anchor = min(component)
    if _reachable(anchor, graph) != component or _reachable(anchor, reverse) != component:
        raise ValueError('component is not strongly connected')
    cycle = {(history[k], k % period) for k in range(transient, transient+period)}
    if not cycle <= component:
        raise ValueError('all-one cycle is outside the component')
    entry = next(k for k in range(transient+1) if (history[k], k % period) in component)
    repair = len(component)-1
    expected = (entry, repair, entry+repair, max(transient, entry+repair))
    actual = tuple(record[key] for key in ('entry_blocks', 'repair_blocks', 'fixed_blocks', 'minimum_whole_blocks'))
    if actual != expected or entry+repair > automaton.size*period-1:
        raise ValueError('incorrect repair or width budget')
    return {'alphabet_size': len(blocks), 'fixed_blocks': entry+repair,
            'minimum_width': 4+width*max(transient, entry+repair),
            'component_size': len(component), 'phase_period': period}


def survivor_count(record, width):
    checked = verify_joint_certificate(record)
    if type(width) is not int or width % 2 or width < checked['minimum_width']:
        raise ValueError('an even width meeting the certified threshold is required')
    whole, remainder = divmod(width-4, record['block_width'])
    free = whole-record['fixed_blocks']
    return {'width': width, 'free_blocks': free, 'tail_ones': remainder,
            'survivor_lower_bound': len(record['blocks'])**free,
            'canonical_membership': 'not_determined',
            'assumption': 'the automaton accepts O_n'}


def construct_survivor(record, width, middle):
    bound = survivor_count(record, width)
    blocks = [tuple(b) for b in record['blocks']]
    middle = list(middle)
    if len(middle) != bound['free_blocks'] or any(type(i) is not int or not 0 <= i < len(blocks) for i in middle):
        raise ValueError('one valid block index per free position is required')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    period, one = record['phase_period'], record['all_one_index']
    maps, graph = _graph(automaton, blocks, period)
    start = automaton.read(PREFIX)
    history, transient, _ = _orbit(maps[one], start)
    whole, remainder = divmod(width-4, record['block_width'])
    target = (_power_state(history, transient, period, whole), whole % period)
    labels = [one]*record['entry_blocks']+middle
    current = start, 0
    for label in labels:
        current = graph[current][label]
    component = {tuple(v) for v in record['component_vertices']}
    path = _path(current, {target}, graph, component)
    assert path is not None and len(path) <= record['repair_blocks']
    padding = record['repair_blocks']-len(path)
    assert padding % period == 0
    repair = path+[one]*padding
    physical = PREFIX+tuple(x for label in labels+repair for x in blocks[label])+(1,)*remainder
    assert len(physical) == width
    proof = verify_survivor(record, physical)
    return {'source': physical, 'middle_choices': middle, 'repair': repair,
            'shortest_repair_blocks': len(path), 'all_one_padding_blocks': padding,
            'promise_certificate': proof}


def verify_survivor(record, physical):
    verify_joint_certificate(record)
    physical = tuple(physical)
    if len(physical) < 4 or physical[:4] != PREFIX or not is_root_composition(physical) or sector(physical) != 0:
        raise ValueError('state lacks the structural joint-promise certificate')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    final = automaton.read(physical)
    if final != automaton.read((1,)*len(physical)):
        raise ValueError('state does not collide with O_n')
    assert prefix_color(physical[:3]) == second_color(physical) == 0
    return {'erasure_core': 0, 'chi': 0, 'eta': 0, 'sector': 0,
            'root_indicator': 0, 'common_final_state': final,
            'canonical_membership': 'not_determined',
            'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}


def universal_joint_bound(state_count, width, block_width=8, *, materialize_count=True):
    if type(state_count) is not int or state_count < 1 or type(width) is not int or width < 4 or width % 2:
        raise ValueError('positive state count and even width at least four required')
    if type(block_width) is not int or block_width < 2 or block_width % 2:
        raise ValueError('positive even block width required')
    free = (width-4)//block_width-state_count**2+1
    if free < 0:
        return {'status': 'inconclusive', 'reason': 'below universal repair threshold'}
    exponent = (block_width//2-1)*free
    record = {'status': 'certified', 'states': state_count, 'width': width,
              'block_width': block_width, 'free_blocks_lower_bound': free,
              'log2_survivor_lower_bound': exponent,
              'assumptions': ['permutation binary transitions', 'acceptance of O_n'],
              'canonical_membership': 'not_determined',
              'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0, 'blocks_enumerated': 0}
    if materialize_count:
        record['survivor_lower_bound'] = 1 << exponent
    return record
