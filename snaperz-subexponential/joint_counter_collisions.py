"""Counter collisions preserving erodibility, colors, sector, and windows.

The family contains a known canonical phase. Its exponentially many
members are certified survivors, not certified foreign states.
"""

from collections import Counter

from arithmetic_return_family import inverse_sweep
from balanced_block_filters import DeterministicAutomaton, is_root_composition
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from sector_counter_obstruction import edge_counts
from snaperz import sweep
from template_synthesis import prefix_color


BLOCK_WIDTH = 16
STEPS = 11
PARENTS = ((4, 0, 0, 0)*4, (4, 0, 0, 0)*3+(2, 0)*2)
BLOCKS = ((1, 1, 1, 1, 3, 1, 0, 0, 1, 1, 1, 1, 3, 1, 0, 0),
          (1, 1, 1, 1, 3, 1, 0, 0, 3, 1, 1, 1, 1, 1, 0, 0))


def pair_histogram(physical, *, include_pair_parity=False):
    physical = tuple(physical)
    if len(physical) % 2:
        raise ValueError('an even number of occupancies is required')
    counts = Counter(((i//2) % 2, physical[i], physical[i+1]) if include_pair_parity
                     else (physical[i], physical[i+1]) for i in range(0, len(physical), 2))
    return [[*key, count] for key, count in sorted(counts.items())]


def root_tail(remainder):
    if type(remainder) is not int or not 0 <= remainder < BLOCK_WIDTH or remainder % 2:
        raise ValueError('an even remainder between zero and fourteen is required')
    return (4, 0, 0, 0)*(remainder//4)+(2, 0)*((remainder % 4)//2)


def _trace(physical, steps=STEPS):
    history = [list(physical)]
    for _ in range(steps):
        history.append(list(sweep(history[-1])))
    return history


def output_tail(remainder):
    return tuple(_trace(root_tail(remainder))[-1])


def construction_certificate():
    return {'block_width': BLOCK_WIDTH, 'local_sweeps': STEPS, 'canonical_phase_from_ones': 14,
            'blocks': [{'parent': list(z), 'trace': _trace(z), 'output': list(x)}
                       for z, x in zip(PARENTS, BLOCKS)],
            'tails': [{'remainder': r, 'parent': list(root_tail(r)),
                       'trace': _trace(root_tail(r)), 'output': list(output_tail(r))}
                      for r in range(0, BLOCK_WIDTH, 2)]}


def verify_construction(record):
    if (record['block_width'], record['local_sweeps'], record['canonical_phase_from_ones']) != (16, 11, 14):
        raise ValueError('incorrect block construction parameters')
    if len(record['blocks']) != 2 or len(record['tails']) != 8:
        raise ValueError('two blocks and all even remainder tails are required')
    for index, row in enumerate(record['blocks']):
        if tuple(row['parent']) != PARENTS[index] or not is_root_composition(row['parent']):
            raise ValueError('incorrect root-composition parent')
        if row['trace'] != _trace(row['parent']) or tuple(row['output']) != BLOCKS[index]:
            raise ValueError('incorrect block trace or output')
        if row['trace'][-1] != row['output'] or any(phase[-1] != 0 for phase in row['trace'][1:]):
            raise ValueError('block boundary is not zero at every positive step')
        x = row['output']
        if sector(x) != 0 or prefix_color(x[:3]) or second_color(x):
            raise ValueError('block fails a promised color or sector')
    if pair_histogram(BLOCKS[0], include_pair_parity=True) != pair_histogram(BLOCKS[1], include_pair_parity=True):
        raise ValueError('blocks have different pair histograms within a parity class')
    for r, row in zip(range(0, BLOCK_WIDTH, 2), record['tails']):
        if row['remainder'] != r or tuple(row['parent']) != root_tail(r):
            raise ValueError('incorrect remainder tail')
        if row['trace'] != _trace(row['parent']) or row['output'] != row['trace'][-1]:
            raise ValueError('incorrect tail trace')
        if _trace((1,)*r, 3)[-1] != row['parent']:
            raise ValueError('tail parent is not the third all-one phase')
        if r and sector(row['output']) != 0:
            raise ValueError('nonempty tail must be aligned')
    if tuple(_trace((1,)*BLOCK_WIDTH, 3)[-1]) != PARENTS[0]:
        raise ValueError('reference block is not the third all-one phase')
    return {'block_gate_operations': 2*STEPS*(BLOCK_WIDTH-1),
            'tail_gate_operations': sum(STEPS*max(0, r-1) for r in range(0, BLOCK_WIDTH, 2)),
            'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}


def family_parameters(width, prefix_width=0, suffix_width=0):
    if type(width) is not int or width < BLOCK_WIDTH or width % 2:
        raise ValueError('even width of at least sixteen required')
    if any(type(v) is not int or not 0 <= v <= width for v in (prefix_width, suffix_width)):
        raise ValueError('window lengths must be integers between zero and the width')
    blocks, remainder = divmod(width, BLOCK_WIDTH)
    first, end = (prefix_width+BLOCK_WIDTH-1)//BLOCK_WIDTH, (width-suffix_width)//BLOCK_WIDTH
    return {'width': width, 'whole_blocks': blocks, 'remainder': remainder,
            'prefix_width': prefix_width, 'suffix_width': suffix_width,
            'first_free_block': first, 'end_free_block': end,
            'free_blocks': max(0, end-first)}


def family_count(width, prefix_width=0, suffix_width=0, *, materialize=False, max_count_bits=1000000):
    parameters = family_parameters(width, prefix_width, suffix_width)
    result = {'status': 'complete', **parameters,
              'survivor_count': {'base': 2, 'exponent': parameters['free_blocks']},
              'all_members_foreign': False, 'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}
    if materialize:
        if type(max_count_bits) is not int or max_count_bits < 1:
            raise ValueError('positive count bit cap required')
        if parameters['free_blocks']+1 > max_count_bits:
            return {**result, 'status': 'budget', 'reason': 'exact count materialization bit cap'}
        result['exact_count'] = 1 << parameters['free_blocks']
    return result


def construct_member(width, bits, prefix_width=0, suffix_width=0, *, max_width=100000):
    parameters = family_parameters(width, prefix_width, suffix_width)
    if type(max_width) is not int or max_width < 1:
        raise ValueError('positive expanded-width cap required')
    if width > max_width:
        return {'status': 'budget', 'reason': 'expanded physical width cap', **parameters}
    bits = tuple(bits)
    if len(bits) != parameters['free_blocks'] or any(type(b) is not int or b not in (0, 1) for b in bits):
        raise ValueError('one binary choice for each free block is required')
    choices = [0]*parameters['whole_blocks']
    for i, bit in enumerate(bits, parameters['first_free_block']):
        choices[i] = bit
    physical = tuple(v for b in choices for v in BLOCKS[b])+output_tail(parameters['remainder'])
    parent = tuple(v for b in choices for v in PARENTS[b])+root_tail(parameters['remainder'])
    return {'status': 'complete', **parameters, 'bits': bits, 'physical': physical, 'parent': parent,
            'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}


def decode_member(physical, prefix_width=0, suffix_width=0):
    physical = tuple(physical)
    parameters = family_parameters(len(physical), prefix_width, suffix_width)
    choices = []
    for i in range(parameters['whole_blocks']):
        block = physical[BLOCK_WIDTH*i:BLOCK_WIDTH*(i+1)]
        if block not in BLOCKS:
            raise ValueError('unknown family block')
        bit = BLOCKS.index(block)
        if not parameters['first_free_block'] <= i < parameters['end_free_block'] and bit:
            raise ValueError('a block intersecting an observed window was altered')
        choices.append(bit)
    if physical[BLOCK_WIDTH*parameters['whole_blocks']:] != output_tail(parameters['remainder']):
        raise ValueError('incorrect remainder tail')
    return tuple(choices[parameters['first_free_block']:parameters['end_free_block']])


def verify_member(physical, prefix_width=0, suffix_width=0):
    physical = tuple(physical)
    bits = decode_member(physical, prefix_width, suffix_width)
    mass = 0
    for width, occupancy in enumerate(physical, 1):
        mass += occupancy
        if mass < width:
            raise ValueError('member is not Catalan')
    if mass != len(physical):
        raise ValueError('member has incorrect total mass')
    if sector(physical) != 0 or prefix_color(physical[:3]) or second_color(physical):
        raise ValueError('member violates the joint color/sector promise')
    before = physical
    for _ in range(STEPS):
        before = inverse_sweep(before)
    if not is_root_composition(before):
        raise ValueError('independent inverse replay did not reach a root composition')
    return {'bits': bits, 'root_composition_parent': before, 'erasure_core': 0,
            'known_colors': [0, 0], 'sector': 0, 'inverse_sweeps': STEPS,
            'inverse_gate_operations': STEPS*(len(physical)-1),
            'erasure_sweeps': 0, 'canonical_membership': 'canonical' if not any(bits) else 'undetermined'}


def counter_certificate(automaton):
    initial = [edge_counts(automaton, block) for block in BLOCKS]
    loop_state = initial[0][0]
    loops = [edge_counts(automaton, block, loop_state) for block in BLOCKS]
    valid = initial[0] == initial[1] and loops[0] == loops[1] and loops[0][0] == loop_state
    return {'status': 'certified' if valid else 'inconclusive',
            'automaton': {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start},
            'loop_state': loop_state,
            'initial_blocks': [{'final_state': s, 'counts': v} for s, v in initial],
            'loop_blocks': [{'final_state': s, 'counts': v} for s, v in loops],
            'tails': [{'remainder': r, 'final_state': edge_counts(automaton, output_tail(r), loop_state)[0],
                       'counts': edge_counts(automaton, output_tail(r), loop_state)[1]}
                      for r in range(0, BLOCK_WIDTH, 2)]}


def verify_counter_certificate(record):
    if record['status'] != 'certified':
        raise ValueError('a certified counter interface is required')
    data = record['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    if counter_certificate(automaton) != record:
        raise ValueError('incorrect block counter certificate')
    return automaton


def common_features(record, width):
    verify_counter_certificate(record)
    parameters = family_parameters(width)
    k, r = parameters['whole_blocks'], parameters['remainder']
    tail = record['tails'][r//2]
    counts = [a+(k-1)*b+c for a, b, c in zip(record['initial_blocks'][0]['counts'],
                                            record['loop_blocks'][0]['counts'], tail['counts'])]
    suffix = output_tail(r)
    histograms = {}
    for name, parity in (('aligned_pair_histogram', False), ('pair_parity_histogram', True)):
        whole = {tuple(row[:-1]): k*row[-1] for row in pair_histogram(BLOCKS[0], include_pair_parity=parity)}
        for row in pair_histogram(suffix, include_pair_parity=parity):
            key = tuple(row[:-1])
            whole[key] = whole.get(key, 0)+row[-1]
        histograms[name] = [[*key, count] for key, count in sorted(whole.items())]
    return {'transition_counts': counts, 'final_state': tail['final_state'],
            **histograms,
            'erasure_core': 0, 'known_colors': [0, 0], 'sector': 0,
            'root_marker': 0, 'terminal_coordinate': suffix[-1] if suffix else 0,
            'canonical_comparison_phase_from_ones': 14}
