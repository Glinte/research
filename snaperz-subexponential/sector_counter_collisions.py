"""Exact canonical/foreign collisions for a two-loop counter interface."""

from balanced_block_filters import DeterministicAutomaton
from sector_counter_obstruction import edge_counts
from snaperz import catalan_number
from template_synthesis import prefix_color


P, Q = (1, 3), (0, 0)


def _width(width):
    if type(width) is not int or width < 8 or width % 2:
        raise ValueError('even width of at least eight required')
    return divmod(width, 4)


def canonical_phase(width):
    m, remainder = _width(width)
    return (P+Q)*m+(1,)*remainder


def loop_certificate(automaton):
    state, initial = edge_counts(automaton, P)
    p_state, p_counts = edge_counts(automaton, P, state)
    q_state, q_counts = edge_counts(automaton, Q, state)
    suffix_state, suffix = edge_counts(automaton, (1, 1), state)
    return {'status': 'certified' if p_state == q_state == state else 'inconclusive',
            'automaton': {'zero': list(automaton.zero), 'one': list(automaton.one), 'start': automaton.start},
            'loop_state': state, 'P_return': p_state, 'Q_return': q_state,
            'initial_P_counts': initial, 'loop_P_counts': p_counts, 'loop_Q_counts': q_counts,
            'suffix_counts': suffix, 'suffix_state': suffix_state}


def verify_loop_certificate(record):
    if record['status'] != 'certified':
        raise ValueError('a complete two-loop certificate is required')
    data = record['automaton']
    model = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    if loop_certificate(model) != record:
        raise ValueError('incorrect two-loop counter certificate')
    return model


def common_features(record, width):
    verify_loop_certificate(record)
    m, remainder = _width(width)
    suffix = remainder//2
    vector = [a+(m-1)*p+m*q+suffix*t for a, p, q, t in zip(
        record['initial_P_counts'], record['loop_P_counts'], record['loop_Q_counts'], record['suffix_counts'])]
    return {'transition_counts': vector,
            'final_state': record['suffix_state'] if suffix else record['loop_state'],
            'terminal_coordinate': suffix, 'root_marker': 0}


def construct_foreign(width, dyck_word):
    m, remainder = _width(width)
    if type(dyck_word) is not str or len(dyck_word) != 2*m or not dyck_word.startswith('11'):
        raise ValueError('a width-m Dyck word starting with two rises is required')
    height = 0
    for bit in dyck_word:
        if bit not in '01':
            raise ValueError('binary Dyck word required')
        height += 1 if bit == '1' else -1
        if height < 0:
            raise ValueError('Dyck prefix condition failed')
    if height:
        raise ValueError('unbalanced Dyck word')
    physical = tuple(value for bit in dyck_word for value in (P if bit == '1' else Q))+(1,)*remainder
    assert len(physical) == sum(physical) == width and prefix_color(physical[:3]) == 1
    return physical


def foreign_count(width, *, materialize=True):
    m, _ = _width(width)
    denominator = 2*(m+1)*(2*m+1)
    result = {'width': width, 'semilength': m,
              'exact_expression': 'Catalan(m)-Catalan(m-1)',
              'lower_bound': {'numerator_base': 4, 'numerator_exponent': m, 'denominator': denominator},
              'power_of_two_lower_bound_exponent': max(0, 2*m-(denominator-1).bit_length()),
              'canonical_orbit_sweeps': 0}
    if materialize:
        result['exact_count'] = catalan_number(m)-catalan_number(m-1)
    return result
