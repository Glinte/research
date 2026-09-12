"""Cyclic path registers and an explicit three-register wiring template.

Register operations are actual rotor walks. The wiring template is a
candidate for two overlapping Snaperz gates, not an established compiler.
"""

from dataclasses import replace

from arrival_threshold import SwitchGraph
from rotor_pair import invoke


def path_register(modulus):
    """A modulo-modulus register with increment/decrement entries.

    Entry 0 increments, entry modulus-2 decrements. Sink -1 is the left
    exit and -2 the right exit. Value j is the mask (1<<j)-1.
    """
    if type(modulus) is not int or modulus < 2:
        raise ValueError('modulus must be an integer at least two')
    size = modulus - 1
    return SwitchGraph(tuple(i - 1 if i else -1 for i in range(size)),
                       tuple(i + 1 if i + 1 < size else -2 for i in range(size)))


def register_value(phase, modulus):
    if (type(phase) is not int or type(modulus) is not int or modulus < 2
            or not 0 <= phase < 1 << (modulus - 1)
            or phase & (phase + 1)):
        raise ValueError('a prefix of one bits is required')
    return phase.bit_length()


def register_step(graph, phase, direction):
    """Run one increment (+1) or decrement (-1), preserving all bits."""
    if direction not in (-1, 1):
        raise ValueError('direction must be +1 or -1')
    register_value(phase, len(graph.even) + 1)
    start = 0 if direction == 1 else len(graph.even) - 1
    return invoke(replace(graph, start=start), phase)


def shared_register_graph(bound, routing):
    """Three path registers plus one switch selecting the gate phase.

    routing has eight destinations: each register's left/right exit,
    then the clock's even/odd successor. Destinations 0..5 identify
    register increment/decrement entries, 6 is the clock, 7 the exit.
    Register storage is shared between both calls; there is no scratch.
    """
    if type(bound) is not int or bound < 2:
        raise ValueError('bound must be an integer at least two')
    if len(routing) != 8 or any(type(x) is not int or not 0 <= x < 8 for x in routing):
        raise ValueError('eight routing destinations in 0..7 are required')
    clock = 3 * bound
    entries = tuple(v for cell in range(3)
                    for v in (cell * bound, (cell + 1) * bound - 1)) + (clock, -1)
    even, odd = [], []
    for cell in range(3):
        for i in range(bound):
            v = cell * bound + i
            even.append(v - 1 if i else entries[routing[2 * cell]])
            odd.append(v + 1 if i + 1 < bound else entries[routing[2 * cell + 1]])
    even.append(entries[routing[6]])
    odd.append(entries[routing[7]])
    return SwitchGraph(tuple(even), tuple(odd), clock)


def shared_register_mask(state, gate_phase, bound):
    if (len(state) != 3 or any(type(a) is not int or not 0 <= a <= bound for a in state)
            or type(gate_phase) is not int or gate_phase not in (0, 1)):
        raise ValueError('three bounded occupancies and a gate phase are required')
    return sum(((1 << a) - 1) << (cell * bound) for cell, a in enumerate(state)) | (
        gate_phase << (3 * bound))


def shared_register_decode(mask, bound):
    if type(mask) is not int or not 0 <= mask < 1 << (3 * bound + 1):
        raise ValueError('invalid shared register mask')
    values = tuple(register_value((mask >> (cell * bound)) & ((1 << bound) - 1),
                                  bound + 1) for cell in range(3))
    return values, (mask >> (3 * bound)) & 1
