"""Exact full-phase queries for a known two-packet cycle in height coordinates.

All eight stages have fixed local certificates, including primitive-period
minimality. H_k is A^-1 PacketState(3*k, 1, (1, 0)); its period was already
proved by the packet-return theorem. See wave-packet-identification.md.
"""

from height_three_collision import (HeightQuery, U, V, W, _check, _graph,
                                    _verify_cones, transport_graph)
from height_two_certificate import local_height


P = (2, 3, 4)
Q = (3, 3, 4)
R = (3, 3, 2, 1, 0)
L = (1, 2, 1)


def primitive_period(k):
    _check(k)
    return 18 * k - 9


def _descriptor(pieces, residual):
    return HeightQuery(tuple((word, count) for word, count in pieces if count), residual)


def query(k, time):
    """Inverse-ring phase at any signed integer time, with binary k allowed."""
    period = primitive_period(k)
    if type(time) is not int:
        raise ValueError('integer time required')
    t = time % period
    # A: the original height-three transport.
    if t < 6 * (k - 1):
        q, r = divmod(t, 6)
        return _descriptor(((U, q), (V, k - 1 - q), (W, 1)), r)
    t -= 6 * (k - 1)
    # B: receiver collision, including the first height-four state.
    if t < 6:
        return _descriptor(((U, k - 1), (W, 1)), t)
    t -= 6
    # C: a front traverses the line in the opposite direction.
    if t < 3 * (k - 2):
        q, r = divmod(t, 3)
        return _descriptor(((U, k - 2 - q), (P, 1), (Q, q), (R, 1)), r)
    t -= 3 * (k - 2)
    # D: the left boundary reflects the front.
    if t < 6:
        return _descriptor(((P, 1), (Q, k - 2), (R, 1)), t)
    t -= 6
    # E: the reflected front travels right, taking six ticks per block.
    if t < 6 * (k - 2):
        q, r = divmod(t, 6)
        return _descriptor((((0,), 1), (L, q), ((1, 4), 1),
                            (Q, k - 2 - q), (R, 1)), r)
    t -= 6 * (k - 2)
    # F: the right boundary starts restoration of the initial background.
    if t < 6:
        return _descriptor((((0,), 1), (L, k - 2), ((1, 4), 1), (R, 1)), t)
    t -= 6
    # G: restoration moves left, taking three ticks per block.
    if t < 3 * (k - 2):
        q, r = divmod(t, 3)
        return _descriptor((((0, 1, 2), 1), ((1, 1, 2), k - 2 - q),
                            (V, q), (W, 1)), r)
    t -= 3 * (k - 2)
    # H: the last three ticks restore the marked initial head.
    assert 0 <= t < 3
    return _descriptor((((0, 1, 2), 1), (V, k - 2), (W, 1)), t)


def advance(k, phase, duration):
    if type(phase) is not int or type(duration) is not int or duration < 0:
        raise ValueError('integer phase and nonnegative duration required')
    return dict(endpoint=query(k, phase + duration), elapsed=duration,
                primitive_period=primitive_period(k), terminal_one_visits=0,
                terminal_parity=0, source_sweeps=0)


def packet_query(background_width, time):
    """Ordinary forward phase of PacketState(b, 1, (1, 0)), for 3 | b.

    This adapter gives the existing packet source direct arbitrary-time
    coordinate access. Other background residues are not implemented here.
    """
    if (type(background_width) is not int or background_width < 6
            or background_width % 3 or type(time) is not int):
        raise ValueError('background divisible by three, at least six, and integer time required')
    return query(background_width // 3, -time - 1)


def stage_graphs():
    """(graph, duration, tagged final zero) for each uniform stage identity."""
    def graph(blocks, following, duration, anchor):
        return _graph(blocks, following), duration, anchor

    return {
        'A': (transport_graph(), 6, ('W', 4)),
        'B': graph({'U': (U, U), 'C': (U + W, P + R)},
                   {'U': ('U', 'C'), 'C': ('U', 'C')}, 6, ('C', 7)),
        'C': graph({'U': (U, U), 'C': (U + P, P + Q), 'Q': (Q, Q), 'R': (R, R)},
                   {'U': ('U', 'C'), 'C': ('Q', 'R'), 'Q': ('Q', 'R'),
                    'R': ('U', 'C')}, 3, ('R', 4)),
        'D': graph({'C': (P, (0, 1, 4)), 'Q': (Q, Q), 'R': (R, R)},
                   {'C': ('Q', 'R'), 'Q': ('Q', 'R'), 'R': ('C',)}, 6, ('R', 4)),
        'E': graph({'Z': ((0,), (0,)), 'L': (L, L),
                    'C': ((1, 4) + Q, L + (1, 4)), 'Q': (Q, Q), 'R': (R, R)},
                   {'Z': ('L', 'C'), 'L': ('L', 'C'), 'C': ('Q', 'R'),
                    'Q': ('Q', 'R'), 'R': ('Z',)}, 6, ('R', 4)),
        'F': graph({'Z': ((0,), (0,)), 'L': (L, L),
                    'C': ((1, 4) + R, (1, 2, 3, 2, 1, 1, 0))},
                   {'Z': ('L', 'C'), 'L': ('L', 'C'), 'C': ('Z',)}, 6, ('C', 6)),
        'G': graph({'Z': ((0, 1, 2), (0, 1, 2)), 'B': ((1, 1, 2), (1, 1, 2)),
                    'C': ((1, 1, 2), V), 'V': (V, V), 'W': (W, W)},
                   {'Z': ('B', 'C'), 'B': ('B', 'C'), 'C': ('V', 'W'),
                    'V': ('V', 'W'), 'W': ('Z',)}, 3, ('W', 4)),
        'H': graph({'C': ((0, 1, 2), V), 'V': (V, V), 'W': (W, W)},
                   {'C': ('V', 'W'), 'V': ('V', 'W'), 'W': ('C',)}, 3, ('W', 4)),
    }


def _marker_certificate(graph, duration, anchor, initial_stage):
    """The first three heights are 322 only at the marked initial phase."""
    counts = dict(paths=0, anchored_cones=0, allowed_initial_markers=0,
                  local_height_updates=0)

    def visit(node, values, positions):
        if len(values) == 2 * duration + 3:
            counts['paths'] += 1
            if positions[duration - 1] != anchor:
                return
            counts['anchored_cones'] += 1
            cone = values
            for time in range(duration):
                if cone[duration-time:duration-time+3] == V:
                    assert (initial_stage and time == 0
                            and positions[duration] == ('Z', 0)), (time, positions)
                    counts['allowed_initial_markers'] += 1
                if time + 1 < duration:
                    following = tuple(local_height(*cone[j:j+3])
                                      for j in range(len(cone) - 2))
                    assert all(a is not None for a in following)
                    counts['local_height_updates'] += len(following)
                    cone = following
            return
        for (a, _), end in graph[node]:
            visit(end, values + (a,), positions + (node,))

    for node in graph:
        visit(node, (), ())
    assert counts['anchored_cones'] > 0
    return counts


def build_certificate():
    result = {}
    for name, (graph, duration, anchor) in stage_graphs().items():
        quiet = {anchor, (anchor[0], anchor[1] - 1)}
        result[name] = dict(
            duration=duration, vertices=len(graph),
            transport=_verify_cones(graph, duration, 4, 4, quiet),
            primitive_marker=_marker_certificate(graph, duration, anchor, name == 'A'))
    return result
