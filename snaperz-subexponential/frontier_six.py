"""Compile reversible Boolean circuits into silent balanced states of occupancy at most six."""

from dataclasses import dataclass

from frontier_circuit import Circuit, check_bits
from frontier_counter import pad, require
from frontier_retention import untriangle
from frontier_rotation import Count
from frontier_six_register import (
    LEFT, RIGHT, LEFT_XOR, RIGHT_XOR, MARKER, PRICE, REGISTER, SPACING, verify,
)


def sites(circuit):
    """Programmed nonlinear alignments (port, A address, B address)."""
    for gate in circuit.gates:
        k = 20*gate[-1]
        i = 20*gate[0] if len(gate) >= 2 else k+10
        j = 20*gate[1] if len(gate) == 3 else k+10
        load = ((LEFT_XOR, 1, i+1), (LEFT_XOR, 0, i+5))
        multiply = ((LEFT_XOR, 2, j+1), (LEFT_XOR, 1, j+5))
        for phase in range(2):
            yield from load
            yield from multiply
            yield from load
            if phase == 0:
                yield RIGHT_XOR, 3, k


def instructions(circuit, extra_pairs=0):
    """Compressed runs of ports for the two interleaved streams."""
    if type(extra_pairs) is not int or extra_pairs < 0:
        raise ValueError("nonnegative number of extra instruction pairs required")
    p = q = time = previous = 0
    for port, u, v in sites(circuit):
        time += 6+max(0, previous-v)
        previous = v
        a, b = time+u, time+v
        require(p <= a and q <= b)
        yield LEFT, a-p
        yield RIGHT, b-q
        yield port, 1
        p, q = a+1-port.lane, b+port.lane
    length = time+20*circuit.wires+8+extra_pairs
    yield LEFT, length-1-p
    yield RIGHT, length-1-q


@dataclass(frozen=True)
class Clock:
    """One circuit application has this width and ordinary duration."""
    length: int
    scans: int
    mass: int

    @property
    def width(self):
        return (SPACING+2)*(self.scans-1)+self.mass+8

    @property
    def period_factor(self):
        return self.length*(PRICE*self.scans+self.mass)

    def counts(self, circuit_period):
        if type(circuit_period) is not int or circuit_period < 1:
            raise ValueError("positive circuit period required")
        return Count(circuit_period*self.period_factor, 0,
                     circuit_period*self.length*self.scans*(SPACING+1),
                     "reversible circuit with cap six")


def _marker(extra_holds):
    if type(extra_holds) is not int or extra_holds < 0:
        raise ValueError("nonnegative number of extra marker holds required")
    # 105 is a common multiple of the four ordinary register periods.
    return MARKER+105*extra_holds


def clock(circuit, extra_pairs=0, extra_holds=0):
    """Arithmetic factors computed without materializing either stream."""
    verify()
    counts = {}
    for port, count in instructions(circuit, extra_pairs):
        counts[port] = counts.get(port, 0)+count
    scans = _marker(extra_holds)+sum(port.length*n for port, n in counts.items())
    mass = sum(port.mass*n for port, n in counts.items())
    return Clock(1+sum(counts.values())//2, scans, mass)


@dataclass(frozen=True)
class Program(Clock):
    circuit: Circuit
    ports: tuple
    marker: int = MARKER

    def configuration(self, data):
        """Register and tape bits at a circuit boundary."""
        n = self.circuit.wires
        check_bits(data, n)
        a = [1, 1]+[0]*(self.length-2)
        b = [0]*self.length
        for i, x in enumerate(data):
            k = 20*i
            b[k], b[k+1], b[k+5] = 1, x, 1
            b[k+10], b[k+11], b[k+15] = 1, 1, 1
        sources = iter(a[1:]), iter(b[1:])
        tape = tuple(next(sources[port.lane]) for port in self.ports)
        return a[0], b[0], tape

    def turn(self, config):
        """One tape pass, checking the peak-six condition at every instruction."""
        a, b, tape = config
        out = []
        for port, x in zip(self.ports, tape, strict=True):
            require(port.safe(a, b, x))
            a, b, y = port.step(a, b, x)
            out.append(y)
        return a, b, tuple(out)

    def code_parts(self, data):
        """Pairs (unit, copies) for the initial section code."""
        a, b, tape = self.configuration(data)
        zero = (2,)+(1,)*SPACING
        for port, x in zip(self.ports, tape, strict=True):
            word = port.word(x)
            if word[0]:
                yield zero, word[0]
            for letter, delay in zip(word[1::2], word[2::2], strict=True):
                yield (2+letter,)+(1,)*SPACING, 1
                if delay:
                    yield zero, delay
        yield zero, self.marker-1
        yield (0, 0) + untriangle(pad(REGISTER[a+2*b])), 1
        residual = self.scans-1+self.mass+5
        yield (0,), residual-6


def compile_six(circuit, extra_pairs=0, extra_holds=0):
    """Expand the instructions while keeping their letter words compressed."""
    timing = clock(circuit, extra_pairs, extra_holds)
    ports = tuple(port for port, count in instructions(circuit, extra_pairs) for _ in range(count))
    return Program(timing.length, timing.scans, timing.mass, circuit, ports, _marker(extra_holds))


def increment(bits):
    """Linear-size addition of one modulo 2**bits. Start with all wires zero."""
    if type(bits) is not int or bits < 1:
        raise ValueError("positive number of bits required")
    carry = [(0, 1)]
    carry.extend((2*i-1, 2*i, 2*i+1) for i in range(1, bits-1))
    gates = carry[:bits-1]
    for i in reversed(range(1, bits)):
        gates.append((2*i-1, 2*i))
        gates.append(carry[i-1])
    gates.append((0,))
    return Circuit(2*bits-1, tuple(gates))
