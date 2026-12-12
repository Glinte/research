"""Compile a reversible Boolean circuit into a silent balanced ordinary sweep."""

from dataclasses import dataclass

from frontier_counter import PRICE, SPACING, pad
from frontier_register import LEFT, RIGHT, LEFT_XOR, RIGHT_XOR, MARKER, REGISTER, verify
from frontier_retention import untriangle
from frontier_rotation import Count


def check_bits(data, n):
    if len(data) != n or any(v not in (0, 1) for v in data):
        raise ValueError("one bit per wire required")


@dataclass(frozen=True)
class Circuit:
    """Gates (t,), (c,t), (c,d,t) act in list order by NOT, CNOT, Toffoli."""
    wires: int
    gates: tuple

    def __post_init__(self):
        if type(self.wires) is not int or self.wires < 1:
            raise ValueError("positive number of wires required")
        for gate in self.gates:
            if (not 1 <= len(gate) <= 3 or len(set(gate)) != len(gate)
                    or any(type(i) is not int or not 0 <= i < self.wires for i in gate)):
                raise ValueError("invalid reversible gate")

    def apply(self, data):
        check_bits(data, self.wires)
        x = list(data)
        for gate in self.gates:
            x[gate[-1]] ^= int(all(x[i] for i in gate[:-1]))
        return tuple(x)

    def sites(self):
        """Yield (port, A address, B address) for each nonlinear instruction."""
        for gate in self.gates:
            k = 8*gate[-1]
            if len(gate) == 1:
                yield RIGHT_XOR, 0, k
                continue
            i = 8*gate[0]+1
            yield LEFT_XOR, 0, i
            if len(gate) == 2:
                yield RIGHT_XOR, 1, k
            else:
                j = 8*gate[1]+1
                dummy = j+3
                yield LEFT_XOR, 1, j
                yield LEFT_XOR, 0, dummy
                yield RIGHT_XOR, 2, k
                yield LEFT_XOR, 1, j
                yield LEFT_XOR, 0, dummy
            yield LEFT_XOR, 0, i

    def instructions(self):
        """Choose well-separated passes and fill the remaining tape by exchanges."""
        p = q = time = previous = 0
        for port, u, v in self.sites():
            time += 4+max(0, previous-v)
            previous = v
            a, b = time+u, time+v
            if not (p <= a and q <= b):
                raise AssertionError("invalid site order")
            yield LEFT, a-p
            yield RIGHT, b-q
            yield port, 1
            p, q = a+1-port.lane, b+port.lane
        length = time+8*self.wires+8
        yield LEFT, length-1-p
        yield RIGHT, length-1-q

    def clock(self):
        """Compute ordinary width and clock factors without expanding the tape."""
        verify()
        counts = {}
        for port, count in self.instructions():
            counts[port] = counts.get(port, 0)+count
        scans = MARKER+sum(port.length*n for port, n in counts.items())
        mass = sum(port.mass*n for port, n in counts.items())
        return Clock(1+sum(counts.values())//2, scans, mass)

    def compile(self):
        ports = tuple(port for port, n in self.instructions() for _ in range(n))
        return Program(self, len(ports)//2+1, ports)


class Timing:
    """Common clock formulas for the expanded and compressed programs."""

    @property
    def width(self):
        return (SPACING+2)*(self.scans-1)+self.mass+9

    @property
    def period_factor(self):
        """Number of ordinary sweeps per circuit application."""
        return self.length*(PRICE*self.scans+self.mass)

    def counts(self, circuit_period):
        if type(circuit_period) is not int or circuit_period < 1:
            raise ValueError("positive circuit period required")
        return Count(circuit_period*self.period_factor, 0,
                     circuit_period*self.length*self.scans*(SPACING+1),
                     "reversible circuit")

@dataclass(frozen=True)
class Clock(Timing):
    length: int
    scans: int
    mass: int


@dataclass(frozen=True)
class Program(Timing):
    circuit: Circuit
    length: int
    ports: tuple

    @property
    def scans(self):
        return MARKER+sum(port.length for port in self.ports)

    @property
    def mass(self):
        return sum(port.mass for port in self.ports)

    def configuration(self, data):
        """Register (a,b) and tape bits at a circuit boundary."""
        n = self.circuit.wires
        check_bits(data, n)
        b = [0]*self.length
        for i, x in enumerate(data):
            b[8*i], b[8*i+1], b[8*i+4] = 1, x, 1
        tail = iter(b[1:])
        tape = tuple(next(tail) if port.lane else 0 for port in self.ports)
        return 1, 1, tape

    def turn(self, config):
        """One tape pass by the individual register instructions."""
        a, b, tape = config
        out = []
        for port, x in zip(self.ports, tape, strict=True):
            a, b, y = port.step(a, b, x)
            out.append(y)
        return a, b, tuple(out)

    def code_parts(self, data):
        """Yield (unit, copies) runs for the triangular code without expanding it."""
        verify()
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
        yield zero, MARKER-1
        yield (0, 0) + untriangle(pad(REGISTER[a+2*b])), 1
        residual = self.scans-1+self.mass+6
        yield (0,), residual-7
