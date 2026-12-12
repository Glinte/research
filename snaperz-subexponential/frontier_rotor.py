"""Linear-width simulation of a deterministic bounded binary tape machine."""

from dataclasses import dataclass

from frontier_circuit import Circuit, check_bits
from frontier_logic import Logic, ZERO, ONE


def binary(x, n):
    return tuple((x >> i) & 1 for i in range(n))


@dataclass(frozen=True)
class Machine:
    """rules[q][symbol]=(new_state,write,move). State len(rules) halts."""
    rules: tuple

    def __post_init__(self):
        if not self.rules or any(len(row) != 2 for row in self.rules):
            raise ValueError("two rules are needed per nonhalting state")
        for row in self.rules:
            for q, x, step in row:
                if not (type(q) is int and 0 <= q <= self.halt
                        and x in (0, 1) and step in (-1, 0, 1)):
                    raise ValueError("invalid tape transition")

    @property
    def halt(self):
        return len(self.rules)

    @property
    def degree(self):
        return 2*self.halt+1

    @property
    def tag_bits(self):
        return ((self.halt+1)*self.degree).bit_length()

    @property
    def tracks(self):
        # Even and at least tag_bits+1.
        return 2*(self.tag_bits//2+1)

    def tag(self, q, port):
        return 1+q*self.degree+port

    def compile(self, cells, mask=None):
        if type(cells) is not int or cells < 1:
            raise ValueError("positive tape width required")
        if mask is None:
            mask = (1,)*cells
        check_bits(mask, cells)
        return build(self, cells, tuple(mask))


@dataclass(frozen=True)
class Rotor:
    machine: Machine
    circuit: Circuit
    symbols: tuple
    tags: tuple
    counter: tuple
    mask: tuple

    @property
    def scale(self):
        return 1 << (len(self.symbols)*self.machine.tracks)

    def state(self, tape, q=0, head=0, port=0, delay=0):
        """Clean encoding of one logical configuration."""
        check_bits(tape, len(self.symbols))
        if not (0 <= q <= self.machine.halt and 0 <= head < len(tape)
                and 0 <= port < self.machine.degree and 0 <= delay < 1 << len(self.counter)):
            raise ValueError("invalid configuration")
        z = [0]*self.circuit.wires
        for i, bit in zip(self.symbols, tape):
            z[i] = bit
        for i, bit in zip(self.tags[head], binary(self.machine.tag(q, port), self.machine.tag_bits)):
            z[i] = bit
        for i, bit in zip(self.counter, binary(delay, len(self.counter))):
            z[i] = bit
        return tuple(z)


class Layout(Logic):
    """Build gates in spatial sweeps and group all wires by physical cell."""

    def __init__(self):
        super().__init__(0)
        self.cell = 0
        self.home = []

    def wire(self):
        self.home.append(self.cell)
        return super().wire()

    def relay(self, bit):
        """Keep successive copies of a traveling flag in neighboring cells."""
        target = self.wire()
        self.toggle(bit, target)
        return target

    def undo(self, start, end):
        self.gates.extend(reversed(self.gates[start:end]))
        self.memo.clear()

    def matches(self, wires, value):
        return self.all_of(bit if want else self.flip(bit)
                           for bit, want in zip(wires, binary(value, len(wires))))

    def transpose(self, wires, a, b, enable=ONE):
        """Swap two local patterns by a path of single-bit differences."""
        path = []
        for i in range(len(wires)):
            if (a ^ b) >> i & 1:
                path.append((i, a))
                a ^= 1 << i
        for j, at in path+path[-2::-1]:
            start = len(self.gates)
            control = self.all_of(bit if at >> i & 1 else self.flip(bit)
                                  for i, bit in enumerate(wires) if i != j)
            control = self.both(control, enable)
            end = len(self.gates)
            self.toggle(control, wires[j])
            self.undo(start, end)

    def bounded_copy(self, source, target, bound, tag, halt, backwards):
        """XOR a controlled bounded successor or predecessor into target."""
        start = len(self.gates)
        self.cell = 0
        enabled = self.matches(tag, halt)
        below, equal, carry = ZERO, ONE, ONE
        possible = []
        for x, y in zip(source, bound):
            self.cell = self.home[x]
            enabled = self.relay(enabled)
            possible.append(self.xor(x, carry))
            carry = self.both(carry, self.flip(x) if backwards else x)
            diff = self.xor(x, y)
            below = self.relay(self.xor(below, self.both(diff, self.xor(y, below))))
            equal = self.relay(self.both(equal, self.flip(diff)))
        active = self.both(enabled, self.either(below, equal))
        wrap = self.both(enabled, carry if backwards else equal)
        result = []
        for i in reversed(range(len(source))):
            x = source[i]
            self.cell = self.home[x]
            active = self.relay(active)
            wrap = self.relay(wrap)
            update = self.xor(x, self.both(active, self.xor(x, possible[i])))
            end = bound[i] if backwards else ZERO
            result.append(self.xor(update, self.both(wrap, self.xor(update, end))))
        end = len(self.gates)
        for value, destination in zip(reversed(result), target):
            self.toggle(value, destination)
        self.undo(start, end)

    def delay(self, source, bound, tag, halt):
        """Controlled bounded successor with clean scratch bits."""
        target = []
        for x in source:
            self.cell = self.home[x]
            target.append(self.wire())
        self.bounded_copy(source, target, bound, tag, halt, False)
        self.bounded_copy(target, source, bound, tag, halt, True)
        for x, y in zip(source, target):
            self.gates.extend(((x, y), (y, x), (x, y)))

    def finish(self):
        order = sorted(range(self.free), key=self.home.__getitem__)
        new = {old: i for i, old in enumerate(order)}
        gates = tuple(tuple(new[x] for x in g) for g in self.gates)
        return Circuit(self.free, gates), lambda w: tuple(new[x] for x in w)


def build(machine, cells, mask):
    circuit = Layout()
    symbols, tags = [], []
    for i in range(cells):
        circuit.cell = i
        symbols.append(circuit.wire())
        tags.append(tuple(circuit.wire() for _ in range(machine.tag_bits)))

    # Low counter bits snake along an even number of tracks.
    # The high track aligns with the tape readout bits.
    counter = []
    for j in range(machine.tracks+1):
        for i in range(cells):
            circuit.cell = cells-1-i if j % 2 else i
            counter.append(circuit.wire())
    bound = (ZERO,)*(cells*machine.tracks)+tuple(x if bit else ZERO for x, bit in zip(symbols, mask))
    circuit.delay(counter, bound, tags[0], machine.tag(machine.halt, 0))

    # Pair a valid outgoing port with its unique incoming port.
    for i in range(cells):
        circuit.cell = i
        for q, row in enumerate(machine.rules):
            for x, (state, y, step) in enumerate(row):
                j = i+step
                if not 0 <= j < cells:
                    continue
                port = 1+2*q+x
                before = x+2*machine.tag(q, 0)
                after = y+2*machine.tag(state, port)
                wires = (symbols[i],)+tags[i]
                if i != j:
                    wires += tags[j]
                    after = y+(machine.tag(state, port) << (machine.tag_bits+1))
                circuit.transpose(wires, before, after)

    # Rotate the current port. When the clock is nonzero only
    # cell zero needs the rotation disabled on the valid orbit.
    start = len(circuit.gates)
    enable = ONE
    for bit in reversed(counter):
        circuit.cell = circuit.home[bit]
        enable = circuit.both(enable, circuit.flip(bit))
    end = len(circuit.gates)
    circuit.memo.clear()
    for i in range(cells):
        circuit.cell = i
        for q in range(machine.halt+1):
            for p in range(1, machine.degree):
                circuit.transpose(tags[i], machine.tag(q, 0), machine.tag(q, p),
                                  enable if i == 0 else ONE)
        if i == 0:
            circuit.undo(start, end)

    result, remap = circuit.finish()
    return Rotor(machine, result, remap(symbols), tuple(map(remap, tags)), remap(counter), mask)
