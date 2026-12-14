"""Circuit predicates and the first threshold return of the last rank."""

from dataclasses import dataclass

from frontier_circuit import Circuit, check_bits
from frontier_six import compile_six, instructions
from frontier_six_register import RIGHT
from local_history_feedback import MARKER
from local_history_seams import PRICE, SPACING, check, size
from local_history_spectrum import port
from period_spectrum import counter, data
from rank_gap_depth import FLIP


# Offset of the last hit relative to the first in a single active marker.
SPAN = 14*111+47


def observe(circuit, initial, indices=None, targets=None):
    """Mark a set of projected states, by default just the initial state.

    Original bits occupy odd wires. Even wires hold the flag at zero
    and temporary prefix ANDs elsewhere. The initial state must be marked.
    """
    check_bits(initial, circuit.wires)
    indices = tuple(range(circuit.wires) if indices is None else indices)
    if (not indices or len(set(indices)) != len(indices)
            or any(i not in range(circuit.wires) for i in indices)):
        raise ValueError("use distinct nonempty wire indices")
    start = tuple(initial[i] for i in indices)
    targets = {start} if targets is None else set(map(tuple, targets))
    if start not in targets:
        raise ValueError("the initial state must be marked")

    wires = [2*i+1 for i in indices]
    mark = []
    for target in sorted(targets):
        check_bits(target, len(indices))
        compute = [(w,) for w, bit in zip(wires, target) if not bit]
        control = wires[0]
        for j, w in enumerate(wires[1:], 1):
            tmp = 2*(indices[j] or indices[0])
            compute.append((control, w, tmp))
            control = tmp
        mark.extend(compute+[(control, 0)]+compute[::-1])

    body = [tuple(2*i+1 for i in gate) for gate in circuit.gates]
    state = [0]*(2*circuit.wires)
    state[0] = 1
    state[1::2] = initial
    return Circuit(len(state), tuple(mark+body+mark)), tuple(state)


def tape(marked, state):
    """Compressed initial tape in pass order. The register starts at (1,1)."""
    program = compile_six(marked)
    a, b, values = program.configuration(state)
    check(a == b == 1)
    first = program.ports.index(RIGHT)
    check(all(not p.lane and not p.nonlinear for p in program.ports[:first]))
    yield port(1, False, values[first])
    yield from (FLIP, MARKER, FLIP)
    for i, (p, x) in enumerate(zip(program.ports, values, strict=True)):
        if i != first:
            yield port(p.lane, p.nonlinear, x)


def cost(word):
    letters, mass = size(word)
    return PRICE*letters+mass


@dataclass(frozen=True)
class Clock:
    k: int               # left mass and width
    q: int               # one plus the last site reached
    passes: int
    turn: int            # ordinary sweeps per tape pass

    @property
    def application(self):
        return self.passes*self.turn

    @property
    def first(self):
        """First hit measured from the start of a marked application."""
        return cost(port(1, False, 0))+cost(FLIP)+self.q

    def gap(self, distance):
        """Last hit to the next first hit, given the circuit return distance."""
        if type(distance) is not int or distance <= 0:
            raise ValueError("positive distance required")
        return distance*self.application-SPAN


def clock(marked):
    """Exact sizes without expanding the pass or the width."""
    letters = mass = count = 0
    for word in (FLIP, MARKER, FLIP):
        length, weight = size(word)
        letters += length
        mass += weight
    for p, copies in instructions(marked):
        length, weight = size(port(p.lane, p.nonlinear, 0))
        count += copies
        letters += copies*length
        mass += copies*weight
    i = (SPACING+1)*(letters-1)
    return Clock(i+letters-1+mass+10, i+13, 1+count//2, PRICE*letters+mass)


def counter_gap(bits, modulus):
    """Start at clean zero. Its next visit is exactly modulus applications later."""
    marked, _ = observe(counter(bits), data(bits, modulus), range(0, 3*bits, 3))
    timing = clock(marked)
    return timing, timing.gap(modulus)
