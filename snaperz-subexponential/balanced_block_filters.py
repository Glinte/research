"""Protected foreign prefixes and exact-width repairs for deterministic filters.

No canonical orbit is used. A successful certificate constructs many
noncanonical states indistinguishable from the all-one canonical state.
"""

from collections import deque
from dataclasses import dataclass

from invertible_score_obstruction import is_ballot
from snaperz import catalan_number, states, sweep


GUARD = (1, 2, 1, 0)
ERODIBLE_GUARD = (1, 1, 1, 1, 2, 0)


def is_root_composition(state):
    """Recognize the uniquely factored concatenation of physical roots."""
    state = tuple(state)
    position = 0
    while position < len(state):
        width = state[position]
        if type(width) is not int or width < 1 or position+width > len(state):
            return False
        if any(type(x) is not int or x != 0 for x in state[position+1:position+width]):
            return False
        position += width
    return True


def root_composition_states(width):
    """One state for each choice of cuts in a composition of width."""
    if type(width) is not int or width < 0:
        raise ValueError('nonnegative integer width required')
    if width == 0:
        yield ()
        return
    for mask in range(1 << (width-1)):
        state, part = [], 1
        for cut in range(width-1):
            if mask >> cut & 1:
                state.extend((part,)+(0,)*(part-1))
                part = 1
            else:
                part += 1
        state.extend((part,)+(0,)*(part-1))
        yield tuple(state)


@dataclass(frozen=True)
class DeterministicAutomaton:
    zero: tuple
    one: tuple
    start: int = 0

    def __post_init__(self):
        size = len(self.zero)
        if not size or len(self.one) != size:
            raise ValueError('two nonempty transition tables of equal size required')
        if any(type(a) is not int or not 0 <= a < size for a in (*self.zero, *self.one, self.start)):
            raise ValueError('transition targets and initial state must be valid state indices')

    @property
    def size(self):
        return len(self.zero)

    @property
    def reversible(self):
        return len(set(self.zero)) == len(set(self.one)) == self.size

    def read(self, physical, start=None):
        current = self.start if start is None else start
        for occupancy in physical:
            for _ in range(occupancy):
                current = self.one[current]
            current = self.zero[current]
        return current


def _orbit(mapping, start):
    seen, history = {}, []
    current = start
    while current not in seen:
        seen[current] = len(history)
        history.append(current)
        current = mapping[current]
    transient = seen[current]
    return history, transient, len(history)-transient


def _power_state(history, transient, period, exponent):
    if exponent < len(history):
        return history[exponent]
    return history[transient+(exponent-transient) % period]


def _reachable(start, graph):
    seen, queue = {start}, deque([start])
    while queue:
        vertex = queue.popleft()
        for after in graph[vertex]:
            if after not in seen:
                seen.add(after)
                queue.append(after)
    return seen


def _path(start, targets, graph, allowed=None):
    if start in targets:
        return []
    queue, previous = deque([start]), {start: None}
    while queue:
        vertex = queue.popleft()
        for label, after in enumerate(graph[vertex]):
            if after in previous or (allowed is not None and after not in allowed):
                continue
            previous[after] = vertex, label
            if after in targets:
                result = []
                while previous[after] is not None:
                    after, label = previous[after]
                    result.append(label)
                return list(reversed(result))
            queue.append(after)
    return None


def _graph(automaton, blocks, period):
    maps = [tuple(automaton.read(block, state) for state in range(automaton.size)) for block in blocks]
    graph = {(state, phase): [(mapping[state], (phase+1) % period) for mapping in maps]
             for state in range(automaton.size) for phase in range(period)}
    return maps, graph


def block_certificate(automaton, width=4, blocks=None, max_blocks=10000, max_vertices=100000,
                      guard=GUARD, guard_cycle_cap=10000, guard_proof='shielded'):
    if type(width) is not int or width < 4:
        raise ValueError('block width at least four required')
    if any(type(x) is not int or x < 1 for x in (max_blocks, max_vertices, guard_cycle_cap)):
        raise ValueError('positive construction limits required')
    guard = tuple(guard)
    if not guard or len(guard) > width or not is_ballot(guard, 0):
        raise ValueError('a nonempty Catalan guard fitting the block width is required')
    if guard_proof not in ('shielded', 'erodible_even_sector'):
        raise ValueError('unknown foreign-state proof')
    erodible = guard_proof == 'erodible_even_sector'
    guard_cycle, current = [], guard
    if erodible:
        if guard != ERODIBLE_GUARD or width % 2:
            raise ValueError('the erodible guard requires its exact six-cell prefix and even block width')
    else:
        for _ in range(guard_cycle_cap):
            if current[-1] != 0 or current[0] >= len(guard):
                raise ValueError('guard is not a shielded foreign prefix')
            guard_cycle.append(current)
            current = sweep(current)
            if current == guard:
                break
        else:
            return {'status': 'budget', 'reason': 'guard cycle did not close within its cap'}
    if blocks is None:
        alphabet_size = (1 << (width-1)) if erodible else catalan_number(width)
        if alphabet_size > max_blocks:
            return {'status': 'budget', 'reason': 'block alphabet exceeds its explicit cap'}
        blocks = list(root_composition_states(width) if erodible else states(width))
    blocks = [tuple(block) for block in blocks]
    if not blocks or len(blocks) > max_blocks or len(set(blocks)) != len(blocks):
        raise ValueError('a nonempty, distinct block alphabet within the cap is required')
    if any(len(block) != width or not is_ballot(block, 0) for block in blocks):
        raise ValueError('every block must be a Catalan state of the supplied width')
    if erodible and any(not is_root_composition(block) for block in blocks):
        raise ValueError('the erodible proof requires root compositions for every free and repair block')
    all_one, guard_block = (1,)*width, guard+(1,)*(width-len(guard))
    if all_one not in blocks or guard_block not in blocks:
        raise ValueError('alphabet must contain the all-one block and protected guard')
    one_index, guard_index = blocks.index(all_one), blocks.index(guard_block)
    mapping = tuple(automaton.read(all_one, state) for state in range(automaton.size))
    history, transient, period = _orbit(mapping, automaton.start)
    if automaton.size*period > max_vertices:
        return {'status': 'budget', 'reason': 'phase graph exceeds its explicit vertex cap'}
    maps, graph = _graph(automaton, blocks, period)
    start = automaton.start, 0
    reached = _reachable(start, graph)
    reverse = {vertex: [] for vertex in graph}
    for before, targets in graph.items():
        for after in targets:
            reverse[after].append(before)
    cycle = {(history[k], k % period) for k in range(transient, transient+period)}
    anchor = min(cycle)
    component = _reachable(anchor, graph) & _reachable(anchor, reverse)
    closed = all(after in component for vertex in component for after in graph[vertex])
    guard_vertex = graph[start][guard_index]
    entry = _path(guard_vertex, component, graph)
    record = {'status': 'certified' if closed and entry is not None else 'inconclusive',
              'automaton': {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start},
              'binary_transitions_reversible': automaton.reversible,
              'block_width': width, 'blocks': [list(b) for b in blocks],
              'shielded_guard': list(guard), 'guard_cycle': [list(x) for x in guard_cycle],
              'complete_catalan_alphabet': len(blocks) == catalan_number(width),
              'all_one_index': one_index, 'guard_index': guard_index,
              'all_one_transient': transient, 'phase_period': period,
              'reachable_vertices': len(reached), 'closed_component': closed,
              'component_vertices': [list(x) for x in sorted(component)],
              'entry_path': entry,
              'work': {'block_transition_evaluations': automaton.size*len(blocks),
                       'phase_vertices_constructed': len(graph),
                       'phase_edges_constructed': len(graph)*len(blocks),
                       'guard_verification_sweeps': len(guard_cycle),
                       'canonical_orbit_sweeps': 0, 'width_n_states_enumerated': 0}}
    if erodible:
        record.pop('shielded_guard')
        record.pop('guard_cycle')
        record.update({'guard_proof': guard_proof, 'erodible_guard': list(guard),
                       'required_width_parity': 0,
                       'complete_root_composition_alphabet': len(blocks) == 1 << (width-1)})
    if record['status'] == 'certified':
        prefix = [guard_index]+entry
        repair = len(component)-1
        assert len(prefix)+repair <= len(reached) <= automaton.size**2
        record.update({'prefix_blocks': prefix, 'repair_blocks': repair,
                       'fixed_blocks': len(prefix)+repair,
                       'minimum_whole_blocks': max(transient, len(prefix)+repair)})
    return record


def verify_block_certificate(record):
    """Rebuild transitions and check the graph/path conditions explicitly."""
    if record['status'] != 'certified':
        raise ValueError('no complete false-positive-family certificate')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    if record['binary_transitions_reversible'] != automaton.reversible or not record['closed_component']:
        raise ValueError('incorrect transition or component claim')
    width = record['block_width']
    blocks = [tuple(b) for b in record['blocks']]
    if type(width) is not int or width < 4 or len(blocks) != len(set(blocks)):
        raise ValueError('invalid block alphabet')
    if any(len(b) != width or not is_ballot(b, 0) for b in blocks):
        raise ValueError('non-Catalan block')
    proof = record.get('guard_proof', 'shielded')
    if proof == 'erodible_even_sector':
        guard = tuple(record['erodible_guard'])
        if guard != ERODIBLE_GUARD or width < 6 or width % 2 or record['required_width_parity'] != 0:
            raise ValueError('incorrect erodible sector guard or width restriction')
        if any(not is_root_composition(b) for b in blocks):
            raise ValueError('erodibility is not certified for an arbitrary Catalan repair block')
        if record['complete_root_composition_alphabet'] != (len(blocks) == 1 << (width-1)):
            raise ValueError('incorrect root-composition alphabet completeness claim')
    elif proof == 'shielded':
        guard = tuple(record['shielded_guard'])
        cycle = [tuple(x) for x in record['guard_cycle']]
        if not guard or len(guard) > width or not cycle or cycle[0] != guard or len(cycle) != len(set(cycle)):
            raise ValueError('invalid guard cycle')
        for i, x in enumerate(cycle):
            if len(x) != len(guard) or not is_ballot(x, 0) or x[-1] != 0 or x[0] >= len(guard):
                raise ValueError('guard cycle is not a shielded foreign cycle')
            if sweep(x) != cycle[(i+1) % len(cycle)]:
                raise ValueError('guard cycle has an incorrect sweep edge')
    else:
        raise ValueError('unknown foreign-state proof')
    one_index, guard_index = record['all_one_index'], record['guard_index']
    if any(type(i) is not int or not 0 <= i < len(blocks) for i in (one_index, guard_index)):
        raise ValueError('invalid distinguished block indices')
    if blocks[one_index] != (1,)*width or blocks[guard_index] != guard+(1,)*(width-len(guard)):
        raise ValueError('wrong distinguished blocks')
    if record['complete_catalan_alphabet'] != (len(blocks) == catalan_number(width)):
        raise ValueError('incorrect alphabet completeness claim')
    mapping = tuple(automaton.read(blocks[one_index], s) for s in range(automaton.size))
    history, transient, period = _orbit(mapping, automaton.start)
    if (transient, period) != (record['all_one_transient'], record['phase_period']):
        raise ValueError('incorrect all-one orbit')
    _, graph = _graph(automaton, blocks, period)
    start = automaton.start, 0
    reached = _reachable(start, graph)
    component = {tuple(v) for v in record['component_vertices']}
    if not component or len(component) != len(record['component_vertices']) or not component <= reached:
        raise ValueError('invalid or unreachable component vertices')
    if any(after not in component for v in component for after in graph[v]):
        raise ValueError('component is not closed')
    reverse = {v: [] for v in component}
    for v in component:
        for after in graph[v]:
            reverse[after].append(v)
    anchor = min(component)
    if _reachable(anchor, graph) != component or _reachable(anchor, reverse) != component:
        raise ValueError('component is not strongly connected')
    cycle = {(history[k], k % period) for k in range(transient, transient+period)}
    if not cycle <= component:
        raise ValueError('all-one cycle is outside the component')
    prefix = record['prefix_blocks']
    if not prefix or prefix[0] != guard_index or prefix[1:] != record['entry_path']:
        raise ValueError('incorrect guard entry path')
    if any(type(label) is not int or not 0 <= label < len(blocks) for label in prefix):
        raise ValueError('invalid entry-path label')
    current = graph[start][guard_index]
    outside = set()
    for label in prefix[1:]:
        if current in component or current in outside:
            raise ValueError('entry path is not simple before first entry')
        outside.add(current)
        current = graph[current][label]
    if current not in component:
        raise ValueError('entry path does not reach the component')
    repair, fixed = len(component)-1, len(prefix)+len(component)-1
    if (record['repair_blocks'], record['fixed_blocks'], record['minimum_whole_blocks']) != (
            repair, fixed, max(transient, fixed)):
        raise ValueError('wrong repair length or width threshold')
    if record['reachable_vertices'] != len(reached) or fixed > len(reached):
        raise ValueError('incorrect graph-size bound')
    return {'automaton_states': automaton.size, 'phase_period': period,
            'reachable_vertices': len(reached), 'component_size': len(component),
            'fixed_blocks': fixed, 'minimum_whole_blocks': max(transient, fixed),
            'minimum_width': width*max(transient, fixed),
            'alphabet_size': len(blocks), 'canonical_orbit_sweeps': 0}


def certified_count(record, width):
    verification = verify_block_certificate(record)
    if type(width) is not int or width < verification['minimum_width']:
        raise ValueError('width below the certified construction threshold')
    if 'required_width_parity' in record and width % 2 != record['required_width_parity']:
        raise ValueError('this certificate does not apply at the supplied width parity')
    whole, remainder = divmod(width, record['block_width'])
    middle = whole-record['fixed_blocks']
    return {'width': width, 'free_blocks': middle, 'tail_ones': remainder,
            'false_positive_lower_bound': len(record['blocks'])**middle,
            'assumption': 'the automaton accepts the all-one canonical state at this width',
            'canonical_orbit_sweeps': 0, 'width_n_states_enumerated': 0}


def construct_false_positive(record, width, middle):
    bound = certified_count(record, width)
    blocks = [tuple(b) for b in record['blocks']]
    middle = list(middle)
    if len(middle) != bound['free_blocks'] or any(type(i) is not int or not 0 <= i < len(blocks) for i in middle):
        raise ValueError('one valid block choice per free position required')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    period = record['phase_period']
    maps, graph = _graph(automaton, blocks, period)
    whole, remainder = divmod(width, record['block_width'])
    history, transient, _ = _orbit(maps[record['all_one_index']], automaton.start)
    target = _power_state(history, transient, period, whole), whole % period
    labels = record['prefix_blocks']+middle
    current = automaton.start, 0
    for label in labels:
        current = graph[current][label]
    component = {tuple(v) for v in record['component_vertices']}
    path = _path(current, {target}, graph, component)
    assert path is not None and len(path) <= record['repair_blocks']
    padding = record['repair_blocks']-len(path)
    assert padding % period == 0
    repair = path+[record['all_one_index']]*padding
    labels += repair
    physical = tuple(a for label in labels for a in blocks[label])+(1,)*remainder
    guard = tuple(record['erodible_guard'] if record.get('guard_proof') == 'erodible_even_sector'
                  else record['shielded_guard'])
    assert len(physical) == width and physical[:len(guard)] == guard and is_ballot(physical, 0)
    assert automaton.read(physical) == automaton.read((1,)*width)
    if record.get('guard_proof') == 'erodible_even_sector':
        assert width % 2 == 0 and is_root_composition(physical)
    return {'source': physical, 'middle_choices': middle, 'repair': repair,
            'shortest_repair_blocks': len(path), 'all_one_padding_blocks': padding,
            'common_final_state': automaton.read(physical), 'width': width,
            'canonical_orbit_sweeps': 0}


def universal_reversible_bound(state_count, width, block_width=4):
    if any(type(a) is not int or a < 1 for a in (state_count, width)) or type(block_width) is not int or block_width < 4:
        raise ValueError('positive state count and width, and block width at least four required')
    exponent = width//block_width-state_count**2
    if exponent < 0:
        return {'status': 'inconclusive', 'reason': 'below universal repair threshold'}
    return {'status': 'certified', 'states': state_count, 'width': width, 'block_width': block_width,
            'free_blocks_lower_bound': exponent,
            'false_positive_lower_bound': catalan_number(block_width)**exponent,
            'assumptions': ['both binary letter maps are permutations', 'the all-one state is accepted'],
            'canonical_orbit_sweeps': 0, 'blocks_enumerated': 0}
