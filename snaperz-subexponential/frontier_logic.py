"""Reversible synthesis for Boolean permutations with a supplied inverse."""


from frontier_circuit import Circuit


ZERO, ONE = -1, -2


def literal(value, width):
    """Little-endian constants in a Boolean expression."""
    return tuple(ONE if value >> i & 1 else ZERO for i in range(width))


class Logic:
    """Expressions backed by clean temporary wires in a NOT/CNOT/Toffoli circuit."""

    def __init__(self, base):
        self.free = base
        self.gates = []
        self.memo = {}

    def wire(self):
        target = self.free
        self.free += 1
        return target

    def toggle(self, source, target):
        if source == ONE:
            self.gates.append((target,))
        elif source != ZERO:
            self.gates.append((source, target))

    def xor(self, a, b):
        if a == b:
            return ZERO
        if a == ZERO or b == ZERO:
            return b if a == ZERO else a
        key = ("xor", min(a, b), max(a, b))
        if key not in self.memo:
            target = self.wire()
            self.toggle(a, target)
            self.toggle(b, target)
            self.memo[key] = target
        return self.memo[key]

    def flip(self, a):
        return self.xor(a, ONE)

    def both(self, a, b):
        if ZERO in (a, b):
            return ZERO
        if a == b or a == ONE or b == ONE:
            return b if a == ONE else a
        key = ("and", min(a, b), max(a, b))
        if key not in self.memo:
            target = self.wire()
            self.gates.append((a, b, target))
            self.memo[key] = target
        return self.memo[key]

    def either(self, a, b):
        return self.flip(self.both(self.flip(a), self.flip(b)))

    def all_of(self, bits):
        y = ONE
        for bit in bits:
            y = self.both(y, bit)
        return y

    def any_of(self, bits):
        return self.flip(self.all_of(self.flip(x) for x in bits))

    def equal(self, a, b):
        return self.all_of(self.flip(self.xor(x, y)) for x, y in zip(a, b, strict=True))

    def less(self, a, b):
        below = ZERO
        for x, y in zip(a, b, strict=True):
            different = self.xor(x, y)
            below = self.xor(below, self.both(different, self.xor(y, below)))
        return below

    def choose(self, test, a, b):
        return tuple(self.xor(y, self.both(test, self.xor(x, y)))
                     for x, y in zip(a, b, strict=True))

    def add_constant(self, a, delta):
        out = []
        carry = ZERO
        for i, x in enumerate(a):
            y = self.xor(x, carry)
            if delta >> i & 1:
                out.append(self.flip(y))
                carry = self.either(x, carry)
            else:
                out.append(y)
                carry = self.both(x, carry)
        return tuple(out)

    def bounded_step(self, a, bound, backwards=False):
        """Cycle on 0 through bound inclusive, fixing all larger values."""
        zero = (ZERO,)*len(a)
        end, start = (zero, bound) if backwards else (bound, zero)
        stepped = self.add_constant(a, -1 if backwards else 1)
        valid = self.choose(self.equal(a, end), start, stepped)
        return self.choose(self.less(bound, a), a, valid)

    def copy_and_clear(self, values, destination):
        rev = list(reversed(self.gates))
        for x, target in zip(values, destination, strict=True):
            self.toggle(x, target)
        self.gates.extend(rev)


def compile_permutation(n, transform):
    """transform(logic, bits, backwards) supplies mutually inverse formulas."""
    source = tuple(range(n))
    target = tuple(range(n, 2*n))
    gates = []
    wires = 2*n
    for backwards in (False, True):
        inputs, outputs = (target, source) if backwards else (source, target)
        logic = Logic(2*n)
        values = tuple(transform(logic, inputs, backwards))
        logic.copy_and_clear(values, outputs)
        wires = max(wires, logic.free)
        gates.extend(logic.gates)
    for x, y in zip(source, target):
        gates.extend(((x, y), (y, x), (x, y)))
    return Circuit(wires, tuple(gates))


def counting_circuit(n, clauses):
    """CNF with signed one-based literals. Orbit from zero has length 2^n+#SAT."""
    if type(n) is not int or n < 1:
        raise ValueError("positive variable count required")
    cnf = tuple(tuple(row) for row in clauses)
    if any(type(x) is not int or not 1 <= abs(x) <= n for row in cnf for x in row):
        raise ValueError("invalid CNF literal")

    def transform(logic, bits, backwards):
        a, wait = bits[:-1], bits[-1]
        if backwards:
            a = logic.choose(wait, a, logic.add_constant(a, -1))
        value = logic.all_of(
            logic.any_of(a[x-1] if x > 0 else logic.flip(a[-x-1]) for x in row)
            for row in cnf
        )
        wait = logic.xor(wait, value)
        if not backwards:
            a = logic.choose(wait, a, logic.add_constant(a, 1))
        return a+(wait,)

    return compile_permutation(n+1, transform)
