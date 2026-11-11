"""Root-composition block repairs inside c=chi=eta=0 at even widths."""

from balanced_block_filters import (
    DeterministicAutomaton, ERODIBLE_GUARD, block_certificate, is_root_composition,
    verify_block_certificate,
)
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from template_synthesis import prefix_color


def erodible_certificate(automaton, block_width=6, blocks=None, max_blocks=10000, max_vertices=100000):
    return block_certificate(automaton, width=block_width, blocks=blocks, max_blocks=max_blocks,
                             max_vertices=max_vertices, guard=ERODIBLE_GUARD,
                             guard_proof='erodible_even_sector')


def root_factors(state):
    state = tuple(state)
    if not is_root_composition(state):
        raise ValueError('state is not a concatenation of physical roots')
    position, result = 0, []
    while position < len(state):
        width = state[position]
        result.append(width)
        position += width
    return result


def verify_erodible_witness(certificate, physical):
    """Certify the promise structurally; never simulate an erasure path."""
    verify_block_certificate(certificate)
    if certificate.get('guard_proof') != 'erodible_even_sector':
        raise ValueError('an erodible-domain certificate is required')
    physical = tuple(physical)
    if len(physical) % 2 or physical[:6] != ERODIBLE_GUARD:
        raise ValueError('wrong guard or total-width parity')
    parts = root_factors(physical)
    if prefix_color(physical[:3]) != 0 or second_color(physical) != 0 or sector(physical) is not None:
        raise ValueError('root colors or sector exclusion do not match the proof')
    data = certificate['automaton']
    automaton = DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
    if automaton.read(physical) != automaton.read((1,)*len(physical)):
        raise ValueError('automaton distinguishes the witness from the all-one state')
    return {'width': len(physical), 'root_factors': parts, 'erasure_core': 0, 'chi': 0, 'eta': 0,
            'sector': None, 'canonical': False, 'erasure_sweeps': 0, 'canonical_orbit_sweeps': 0}


def universal_erodible_bound(state_count, width, block_width=6, materialize_count=True):
    if (type(state_count) is not int or state_count < 1 or type(width) is not int or width < 2 or width % 2
            or type(block_width) is not int or block_width < 6 or block_width % 2):
        raise ValueError('positive state count, positive even width, and even block width at least six required')
    free = width//block_width-state_count**2
    if free < 0:
        return {'status': 'inconclusive', 'reason': 'below the universal root-block repair threshold'}
    exponent = (block_width-1)*free
    result = {'status': 'certified', 'states': state_count, 'width': width, 'block_width': block_width,
              'free_blocks_lower_bound': free, 'log2_false_positive_lower_bound': exponent,
              'promised_domain': 'c=chi=eta=0', 'witnesses_pass_sector_filter': False,
              'assumptions': ['both binary letter maps are permutations', 'the all-one state is accepted'],
              'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0, 'blocks_enumerated': 0}
    if materialize_count:
        result['false_positive_lower_bound'] = 1 << exponent
    return result
