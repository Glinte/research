"""Exact I_16 recognition and next-section clocks from seventeen cells.

The prefix-only interface assumes a Catalan completion of width >= 17.
It neither recognizes the canonical orbit nor constructs a section endpoint.
"""

from functools import lru_cache

from balanced_block_filters import DeterministicAutomaton
from joint_counter_collisions import (
    BLOCKS, construct_member, family_count, family_parameters,
)
from sixteen_section import certify_prefix_identity, is_catalan
from snaperz import sweep


PREFIX_WIDTH = 16


def _positive_parameter_match(left, right):
    """Whether two affine integer vectors agree at any integer c >= 1."""
    required = None
    for (k, b), (l, d) in zip(left, right):
        if k == l:
            if b != d:
                return False
        else:
            if (d-b) % (k-l):
                return False
            value = (d-b)//(k-l)
            if value < 1 or (required is not None and required != value):
                return False
            required = value
    return True


def prefix_certificate():
    response = certify_prefix_identity()
    prefix, autonomous = (1,)*16, []
    for t in range(436):
        autonomous.append(list(prefix))
        if t < 435:
            prefix = sweep(prefix)
    return {'prefix_width': 16, 'cells_read': 17,
            'autonomous_prefixes': autonomous,
            'affine_response': [[[k, b] for k, b in row]
                                for row in response['affine_trace']],
            'response_boundary': response['response_boundary'],
            'section_response_index': 15, 'ones_to_section_sweeps': 451,
            'first_return_constant': 466}


def verify_prefix_certificate(record):
    expected = prefix_certificate()
    if record != expected:
        raise ValueError('incorrect physical prefix certificate')
    autonomous = [tuple(row) for row in record['autonomous_prefixes']]
    response = record['affine_response']
    if len(set(autonomous)) != 436:
        raise ValueError('autonomous phases are not distinct')
    for row in autonomous:
        if sum(row) != 16 or not is_catalan(row):
            raise ValueError('autonomous prefix is not balanced Catalan')
    if any(row[-1] for row in autonomous[1:]):
        raise ValueError('autonomous boundary is active')
    for i, row in enumerate(response):
        if (sum(k for k, b in row) != 1 or sum(b for k, b in row) != 16
                or any(k < 0 or k+b < 0 for k, b in row)):
            raise ValueError('incorrect affine mass or nonnegativity')
        if any(_positive_parameter_match(row, other) for other in response[:i]):
            raise ValueError('affine response phases can coincide')
        if i < 30 and _positive_parameter_match(row[1:], [(0, 1)]*15):
            raise ValueError('response overlaps the drain case')
        if i != 15 and not any(k+b > 0 for k, b in row[1:]):
            raise ValueError('unexpected possible section pattern')
    if (response[15] != [[1, 16]]+[[0, 0]]*15
            or response[30] != [[1, 1]]+[[0, 1]]*15):
        raise ValueError('incorrect section or drain endpoint')
    if BLOCKS[0] != autonomous[14] or BLOCKS[1] in autonomous:
        raise ValueError('incorrect binary-family section classification')
    return {'autonomous_patterns': 436, 'response_patterns': 30,
            'unbounded_drain_patterns': 1,
            'queried_width_orbits_traversed': 0}


@lru_cache(maxsize=1)
def _tables():
    certificate = prefix_certificate()
    verify_prefix_certificate(certificate)
    autonomous = {tuple(row): t for t, row in enumerate(certificate['autonomous_prefixes'])}
    response = tuple(tuple(tuple(pair) for pair in row)
                     for row in certificate['affine_response'][:30])
    return autonomous, response


def section_prefix_clock(first_seventeen):
    """Classify I_16 and find the first section time on promised Catalan inputs.

    Only the supplied seventeen occupancies are inspected. A positive
    answer is conditional on their belonging to a Catalan state of width
    at least seventeen; use section_membership to validate a full state.
    """
    observed = tuple(first_seventeen)
    if len(observed) != 17 or any(type(v) is not int or v < 0 for v in observed):
        raise ValueError('seventeen nonnegative integer occupancies required')
    prefix = observed[:16]
    autonomous, response = _tables()
    common = {'cells_read': 17, 'physical_sweeps': 0}
    if prefix in autonomous:
        t = autonomous[prefix]
        return {**common, 'status': 'in_suspension', 'case': 'autonomous',
                'phase': t, 'next_section_sweeps': 451-t}
    if prefix[0] >= 2 and prefix[1:] == (1,)*15:
        return {**common, 'status': 'in_suspension', 'case': 'drain',
                'head': prefix[0], 'next_section_sweeps': prefix[0]+450}
    c = sum(prefix)-16
    if c >= 1 and observed[16] == 0:
        for j, row in enumerate(response):
            if all(k*c+b == v for (k, b), v in zip(row, prefix)):
                return {**common, 'status': 'in_suspension', 'case': 'response',
                        'phase': j, 'parameter': c,
                        'next_section_sweeps': 15-j if j <= 15 else c+481-j}
    return {**common, 'status': 'outside_suspension', 'case': None,
            'next_section_sweeps': None}


def section_membership(state, *, validate=True):
    """Full-state wrapper; optional Catalan validation costs a linear scan."""
    if len(state) < 17:
        raise ValueError('a state of width at least seventeen is required')
    if validate and not is_catalan(state):
        raise ValueError('a Catalan state is required')
    return {**section_prefix_clock(state[:17]), 'width': len(state),
            'validated_full_state': bool(validate)}


def _filtered_parameters(width, prefix_width, suffix_width):
    family_parameters(width, prefix_width, suffix_width)
    if width < 18:
        raise ValueError('an even family width of at least eighteen is required')
    return max(16, prefix_width)


def filtered_family_count(width, prefix_width=0, suffix_width=0, *,
                          materialize=False, max_count_bits=1000000):
    fixed = _filtered_parameters(width, prefix_width, suffix_width)
    result = family_count(width, fixed, suffix_width, materialize=materialize,
                          max_count_bits=max_count_bits)
    return {**result, 'observed_prefix_width': prefix_width,
            'fixed_prefix_width': fixed, 'section_suspensions': [2, 3, 4, 8, 16],
            'next_sixteen_section_sweeps': 437}


def construct_filtered_member(width, bits, prefix_width=0, suffix_width=0, *,
                              max_width=100000):
    fixed = _filtered_parameters(width, prefix_width, suffix_width)
    result = construct_member(width, bits, fixed, suffix_width, max_width=max_width)
    if result['status'] == 'complete':
        check = section_membership(result['physical'], validate=False)
        if check['status'] != 'in_suspension' or check['next_section_sweeps'] != 437:
            raise AssertionError('constructed member violates the section certificate')
        result['section_check'] = check
    return {**result, 'observed_prefix_width': prefix_width, 'fixed_prefix_width': fixed}


def _patterns(certificate):
    """Seventeen-cell patterns; constraints are (minimum, exact_boolean)."""
    rows = [tuple((v, True) for v in row)+((0, False),)
            for row in certificate['autonomous_prefixes']]
    for row in certificate['affine_response'][:30]:
        rows.append(tuple((b+1, False) if k else (b, True) for k, b in row)+((0, True),))
    rows.append(((2, False),)+((1, True),)*15+((0, False),))
    return tuple(rows)


def _minimize(automaton, accepted):
    groups = [int(s in accepted) for s in range(automaton.size)]
    rounds = 0
    while True:
        signatures = [(s in accepted, groups[automaton.zero[s]], groups[automaton.one[s]])
                      for s in range(automaton.size)]
        ids = {value: i for i, value in enumerate(sorted(set(signatures)))}
        following = [ids[value] for value in signatures]
        rounds += 1
        if len(set(following)) == len(set(groups)):
            groups = following
            break
        groups = following
    representatives = {}
    for s, group in enumerate(groups):
        representatives.setdefault(group, s)
    order = sorted(representatives)
    result = DeterministicAutomaton(
        tuple(groups[automaton.zero[representatives[g]]] for g in order),
        tuple(groups[automaton.one[representatives[g]]] for g in order),
        groups[automaton.start])
    for s, group in enumerate(groups):
        if (result.zero[group] != groups[automaton.zero[s]]
                or result.one[group] != groups[automaton.one[s]]):
            raise AssertionError('minimization is not a transition congruence')
    return result, sorted({groups[s] for s in accepted}), groups, rounds


def compile_section_automaton(*, max_states=100000, minimize=True):
    """Compile the proved prefix language into a fixed binary DFA.

    A cell a is encoded as 1^a 0. The accepting/rejecting states absorb
    the remaining input after seventeen completed cells. Correctness for
    I_16 is restricted to Catalan words of width at least seventeen.
    """
    if type(max_states) is not int or max_states < 3:
        raise ValueError('an integer state cap of at least three is required')
    certificate = prefix_certificate()
    verify_prefix_certificate(certificate)
    patterns = _patterns(certificate)
    cap = 1+max(bound for pattern in patterns for bound, exact in pattern)
    vertices = [('accept',), ('reject',), ('scan', 0, tuple(range(len(patterns))), 0)]
    ids = {v: i for i, v in enumerate(vertices)}
    rows = []
    for vertex in vertices:
        if vertex[0] != 'scan':
            rows.append((ids[vertex], ids[vertex]))
            continue
        _, cell, candidates, run = vertex
        matches = tuple(i for i in candidates
                        if (run == patterns[i][cell][0] if patterns[i][cell][1]
                            else run >= patterns[i][cell][0]))
        zero = (('reject',) if not matches else ('accept',) if cell == 16
                else ('scan', cell+1, matches, 0))
        next_run = min(cap, run+1)
        viable = tuple(i for i in candidates
                       if not patterns[i][cell][1] or next_run <= patterns[i][cell][0])
        one = ('scan', cell, viable, next_run) if viable else ('reject',)
        row = []
        for after in (zero, one):
            if after not in ids:
                if len(vertices) >= max_states:
                    return {'status': 'budget', 'reason': 'prefix-DFA state cap',
                            'states_constructed': len(vertices)}
                ids[after] = len(vertices)
                vertices.append(after)
            row.append(ids[after])
        rows.append(tuple(row))
    model = DeterministicAutomaton(tuple(row[0] for row in rows),
                                   tuple(row[1] for row in rows), 2)
    accepted, groups, rounds = [0], list(range(model.size)), 0
    raw_size = model.size
    if minimize:
        model, accepted, groups, rounds = _minimize(model, set(accepted))
    return {'status': 'complete', 'domain': 'Catalan words of width at least seventeen',
            'automaton': {'zero': list(model.zero), 'one': list(model.one), 'start': model.start},
            'accepted': accepted, 'pattern_count': len(patterns),
            'raw_states': raw_size, 'states': model.size,
            'minimized': bool(minimize), 'minimization_rounds': rounds,
            'quotient_map': groups, 'canonical_orbit_sweeps': 0}


def verify_section_automaton(record):
    if record['status'] != 'complete':
        raise ValueError('a complete prefix automaton is required')
    expected = compile_section_automaton(max_states=record['raw_states'], minimize=record['minimized'])
    if record != expected:
        raise ValueError('incorrect section automaton or minimization certificate')
    data = record['automaton']
    return DeterministicAutomaton(tuple(data['zero']), tuple(data['one']), data['start'])
