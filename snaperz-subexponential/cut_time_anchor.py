"""Ordinary mass projection from a supplied grammar of lower last positions."""

from collections import Counter
from dataclasses import dataclass
from math import gcd, lcm

from controlled_peak import occupancies, positions
from snaperz import height, states, sweep
from two_cut import right_step


@dataclass(frozen=True, eq=False)
class Trace:
    """A concatenation node. Nodes are shared by identity, including in powers."""

    length: int
    last: int
    left: object = None
    right: object = None

    @classmethod
    def letter(cls, value):
        if type(value) is not int or value < 0:
            raise ValueError("expected a nonnegative position")
        return cls(1, value)

    def then(self, other):
        if not self.length:
            return other
        if not other.length:
            return self
        return Trace(self.length + other.length, other.last, self, other)

    def repeat(self, copies):
        if type(copies) is not int or copies < 0:
            raise ValueError("expected a nonnegative repeat count")
        base, word = self, EMPTY
        while copies:
            if copies & 1:
                word = word.then(base)
            copies >>= 1
            if copies:
                base = base.then(base)
        return word

    @classmethod
    def pack(cls, values):
        parts = [cls.letter(x) for x in values]
        while len(parts) >= 2:
            pairs = [a.then(b) for a, b in zip(parts[::2], parts[1::2])]
            parts = pairs + (parts[-1:] if len(parts) % 2 else [])
        return parts[0] if parts else EMPTY

    def count(self, value):
        """Count without expanding any shared nodes."""
        return self._count(value, {})

    def _count(self, value, counts):
        """Share counts across roots for a single target value."""
        todo = [self]
        while todo:
            node = todo.pop()
            if node in counts:
                continue
            if node.length <= 1:
                counts[node] = int(node.length and node.last == value)
            elif node.left in counts and node.right in counts:
                counts[node] = counts[node.left] + counts[node.right]
            else:
                todo.extend((node, node.right, node.left))
        return counts[self]

    def __iter__(self):
        """Expand explicitly for small audits."""
        todo = [self]
        while todo:
            node = todo.pop()
            if node.length == 1:
                yield node.last
            elif node.length:
                todo.extend((node.right, node.left))


EMPTY = Trace(0, -1)


def forest(y):
    """Split at strict descending records of the prefix surplus."""
    blocks = []
    start = surplus = 0
    for i, a in enumerate(y):
        surplus += a - 1
        if surplus < 0:
            blocks.append(y[start:i])
            start, surplus = i + 1, 0
    if surplus:
        raise ValueError("not a parked suffix")
    blocks.append(y[start:])
    return tuple(blocks)


def _active(table, c, v, word):
    """Whole unchanged-anchor run, or None if some event occurs."""
    # The explicit stack avoids recursion limits even on tall input grammars.
    todo = [(c, v, word)]
    while todo:
        key = todo.pop()
        if key in table:
            continue
        _, x, node = key
        if node.length == 1:
            z = right_step(x, int(node.last == c)) if node.last <= c else None
            table[key] = None if z is None else (z, Trace.letter(c + len(z) - height(z)))
            continue
        first = (c, x, node.left)
        if first not in table:
            todo.extend((key, first))
        elif table[first] is None:
            table[key] = None
        else:
            y, prefix = table[first]
            second = (c, y, node.right)
            if second not in table:
                todo.extend((key, second))
            elif table[second] is None:
                table[key] = None
            else:
                z, suffix = table[second]
                table[key] = z, prefix.then(suffix)
    return table[c, v, word]


def _passive(offset, v, ticks):
    """Independent A power with a trace at absolute spatial positions."""
    if not v:
        return v, EMPTY
    lap = []
    z = v
    while len(lap) < ticks:
        z = sweep(z)
        lap.append(offset + len(z) - height(z))
        if z == v:
            break
    copies, rest = divmod(ticks, len(lap))
    for _ in range(rest):
        z = sweep(z)
    return z, Trace.pack(lap).repeat(copies).then(Trace.pack(lap[:rest]))


@dataclass(frozen=True)
class Window:
    """Positive-time trace up to and excluding the first failure, if any."""

    trace: Trace
    tail: tuple  # final k particle positions
    failed: bool
    increases: int
    decreases: int

    def join(self, lower):
        """Use the lower state at trace.length to recover the full endpoint."""
        return occupancies(positions(lower) + self.tail)


def decode(state, mass, driver):
    """Lift positive-time last positions of the ordinary mass-projected source.

    Driver correctness is an input promise. No intermediate lower states are
    required. trace.count(n-1) gives the upper terminal visits before failure.
    """
    particles = positions(state)
    n = len(state)
    if type(mass) is not int or not 1 <= mass < n:
        raise ValueError("the retained mass must define a proper cut")
    c = max(particles[mass-1], particles[mass] - 1)
    y = [1] + [0] * (n - c - 1)
    for p in particles[mass:]:
        y[p-c] += 1
    y = tuple(y)
    increases = decreases = 0
    table = {}
    output = EMPTY
    todo = [driver] if driver.length else []
    while todo:
        node = todo.pop()
        v, *rest = forest(y)
        row = _active(table, c, v, node)
        if row is not None:
            v, trace = row
            cells = list(v)
            for block in rest:
                cells.append(0)
                z, suffix = _passive(c + len(cells), block, node.length)
                cells.extend(z)
                if z:
                    trace = suffix
            y = tuple(cells)
        elif node.length > 1:
            todo.extend((node.right, node.left))
            continue
        else:
            if node.last > c:
                if y[0] > 1:
                    break
                c += 1
                increases += 1
                y = sweep((1 + y[1],) + y[2:])
            else:
                # A pull on a shared pile starts or continues the final fall.
                assert node.last == c - 1 and y[0] > 1
                c -= 1
                decreases += 1
                y = (y[0], 0) + sweep(y[1:])
            trace = Trace.letter(n - height(y))
        output = output.then(trace)
    tail = tuple(i for i, a in enumerate(y, c) for _ in range(a))[1:]
    return Window(output, tail, output.length < driver.length, increases, decreases)


def _active_cycles(c, width, driver):
    """Pairs (lap multiplier, positive-time visits to the active final cell)."""
    table = {}
    seen = set()
    counts = {}
    for x in states(width):
        if x in seen:
            continue
        z = x
        q = target = 0
        while z not in seen:
            seen.add(z)
            row = _active(table, c, z, driver)
            if row is None:
                break
            z, trace = row
            q += 1
            target += trace._count(c + width - 1, counts)
            if z == x:
                yield q, target
                break


def _passive_cycles(width):
    if not width:
        yield 1, 0
        return
    seen = set()
    for x in states(width):
        if x in seen:
            continue
        z = x
        period = terminal = 0
        while z not in seen:
            seen.add(z)
            period += 1
            terminal += z[-1]
            z = sweep(z)
        yield period, terminal


def lift_cycles(mass, added, driver):
    """Histogram (period, terminal visits) for cycles above one lower cycle.

    The supplied trace must cover one *primitive state period* of the lower
    cycle, even if its last positions have a smaller period.
    """
    if any(type(w) is not int or w < 1 for w in (mass, added)) or not driver.length:
        raise ValueError("positive widths and a nonempty lap required")
    c = mass - 1
    while c and not driver.count(c):
        c -= 1
    deficit = mass - 1 - c
    total = added + 1
    out = Counter()
    if deficit == 0:
        for q, visits in _active_cycles(c, total, driver):
            out[q * driver.length, visits] += 1
        return out

    partial = Counter()
    for b in range(1, total + 1):
        for q, _ in _active_cycles(c, b, driver):
            partial[b, q * driver.length] += 1
    return _extend_cycles(partial, total, deficit)


def _extend_cycles(partial, total, deficit):
    """Combine active cycles with a positive number of independent factors."""
    out = Counter()
    ordinary = [Counter(_passive_cycles(w)) for w in range(total)]
    for left in range(deficit, 0, -1):
        following = Counter()
        for (used, period), choices in partial.items():
            room = total - used
            for w in ([room] if left == 1 else range(room + 1)):
                for (p, visits), copies in ordinary[w].items():
                    joined = lcm(period, p)
                    amount = choices * copies * gcd(period, p)
                    if left == 1:
                        out[joined, visits * (joined // p)] += amount
                    else:
                        following[used+w, joined] += amount
        partial = following
    return out
