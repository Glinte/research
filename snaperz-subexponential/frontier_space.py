"""A succinct reversible clock for a polynomial-space successor computation."""

from dataclasses import dataclass

from frontier_logic import ONE, ZERO, compile_permutation, literal


@dataclass(frozen=True)
class Schedule:
    """m-bit configurations, with the low k output bits read after 2^m steps."""
    m: int
    k: int

    def __post_init__(self):
        if type(self.m) is not int or type(self.k) is not int or not 1 <= self.k <= self.m:
            raise ValueError("configuration and output widths require 1<=k<=m")

    @property
    def hold(self):
        return 3**self.m

    @property
    def base(self):
        return 2*self.hold+1

    @property
    def clock_bits(self):
        return (self.base-1).bit_length()

    @property
    def state_bits(self):
        return self.m*(self.m+2)+self.clock_bits+self.k

    def compile(self, successor):
        """successor(logic, word) builds a total m-bit Boolean successor."""
        m = self.m
        size = m*(m+2)
        width = self.clock_bits
        hold = literal(self.hold, width)
        top = literal(self.base-1, width)

        def transform(logic, bits, backwards):
            registers = [bits[i:i+m] for i in range(0, size, m)]
            clock, delay = bits[size:size+width], bits[size+width:]

            if backwards:
                step = logic.bounded_step(clock, top, True)
                clock = logic.choose(logic.any_of(delay), clock, step)

            pause = logic.equal(clock, hold)
            extra = logic.bounded_step(delay, registers[1][:self.k], backwards)
            delay = logic.choose(pause, extra, delay)

            active = logic.flip(logic.any_of((logic.less(top, clock), pause, *delay)))
            later = logic.less(hold, clock)
            index = logic.choose(later, logic.add_constant(clock, -self.hold-1), clock)

            # Select one leaf of the three-way recursive computation.
            source = registers[0]
            destinations = [ZERO, ONE]
            for i in range(m-1, -1, -1):
                unit = 3**i
                first = logic.less(index, literal(unit, width))
                last = logic.flip(logic.less(index, literal(2*unit, width)))
                middle = logic.flip(logic.either(first, last))
                source = logic.choose(middle, registers[i+2], source)
                destinations = [logic.both(middle, x) for x in destinations]
                destinations.insert(2, logic.flip(middle))
                index = logic.choose(last, logic.add_constant(index, -2*unit),
                                     logic.choose(first, index, logic.add_constant(index, -unit)))

            value = tuple(successor(logic, source))
            if len(value) != m:
                raise ValueError("successor has incorrect output width")
            updated = []
            for block, use in zip(registers, destinations, strict=True):
                test = logic.both(active, use)
                updated.extend(logic.xor(a, logic.both(test, b)) for a, b in zip(block, value))

            if not backwards:
                step = logic.bounded_step(clock, top)
                clock = logic.choose(logic.any_of(delay), clock, step)
            return tuple(updated)+clock+delay

        return compile_permutation(self.state_bits, transform)

    def start(self, circuit, initial=0):
        if type(initial) is not int or not 0 <= initial < 1 << self.m:
            raise ValueError("initial configuration out of range")
        return tuple(initial >> i & 1 for i in range(self.m))+(0,)*(circuit.wires-self.m)
