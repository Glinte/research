"""One rare marker per counter lap and staggered connected copies."""

from typing import NamedTuple

from frontier_circuit import Circuit
from frontier_six import increment, instructions
from frontier_six_register import RIGHT
from local_history_feedback import MARKER, REGISTER
from local_history_seams import PRICE, SPACING, check, execute, positive, size, zeros
from local_history_spectrum import certificate as spectrum_certificate, port


FLIP = (83204, 1, 154820, 1, 5060, 1, 359456)


def certificate():
    """Check all scanner primitives, including early activation by the flip."""
    check(spectrum_certificate())
    for i, x in enumerate(REGISTER):
        check(execute(i, FLIP, REGISTER, MARKER) == (3-i, FLIP))
        used = set()
        for delay, letter in zip(FLIP[::2], FLIP[1::2]):
            x, _, trace = positive(zeros(x, delay), letter)
            for row in trace:
                used.update(j for j, a in enumerate(row) if a)
        check(used == set(range(9)))
    return True


def flagged(bits):
    """Increment with wire zero indicating the all-ones value at boundaries."""
    if type(bits) is not int or bits < 2:
        raise ValueError("use at least two bits")
    carry = [(1, 2)] + [(2*j, 2*j+1, 2*j+2) for j in range(1, bits-1)]
    mark = carry + [(2*bits-2, 2*bits-1, 0)] + carry[::-1]
    add = [tuple(i+1 for i in gate) for gate in increment(bits).gates]
    return Circuit(2*bits, tuple(mark+add+mark))


def schedule(bits):
    """Move one ordinary B exchange to the start, then insert the probe."""
    left, right, *rest = instructions(flagged(bits))
    check(not left[0].lane and not left[0].nonlinear and right[0] == RIGHT)
    check(right[1] > 0)
    return [(RIGHT, 1), left, (RIGHT, right[1]-1), *rest]


class Chain(NamedTuple):
    width: int  # particle count of one scanner
    offset: int
    turn: int
    passes: int
    lap: int
    copies: int

    def close(self, j):
        """First retained last-site hit of scanner j, numbered from zero."""
        return self.lap-2*self.turn-j*(4*self.turn-self.offset)


def chain(bits):
    """Arithmetic sizes only. No tape or trajectory is expanded."""
    letters = mass = count = 0
    for word in (FLIP, MARKER, FLIP):
        length, cost = size(word)
        letters += length
        mass += cost
    for gate, repetitions in schedule(bits):
        length, cost = size(port(gate.lane, gate.nonlinear, 0))
        count += repetitions
        letters += length*repetitions
        mass += cost*repetitions
    passes = 1+count//2
    width = (SPACING+2)*(letters-1)+mass+10
    offset = (SPACING+1)*(letters-1)+2
    turn = PRICE*letters+mass
    turns = passes << bits
    return Chain(width, offset, turn, passes, turn*turns, turns//10)
