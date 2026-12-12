"""Lifting a supplied full/stopped lower trajectory through any added mass."""

from dataclasses import dataclass

from controlled_peak import occupancies, positions
from cut_time_anchor import EMPTY, Trace, forest
from mass_prefix import partial_sweep
from snaperz import height, states, sweep
from two_cut import contacts


# STAY is a genuine isolated stay. HOLD is a suppressed isolated rise.
STAY, UP, DOWN, HOLD = range(4)


def letter(u, v):
    """Check a claimed lower step and encode its required control."""
    a = sweep(u)
    if a == v:
        return {0: STAY, 1: UP, -1: DOWN}[height(u) - height(v)]
    if partial_sweep(u) == v:
        return HOLD
    raise ValueError("the rows do not follow a full or stopped sweep")


@dataclass(frozen=True, eq=False)
class Excursion:
    """A closed path starting and ending at its maximum height."""

    length: int
    held: bool
    kind: str
    left: object = None
    right: object = None

    def then(self, other):
        if not self.length:
            return other
        if not other.length:
            return self
        return Excursion(self.length + other.length, self.held or other.held,
                         "concat", self, other)

    def wrap(self):
        return Excursion(self.length + 2, self.held, "wrap", self)


BLANK = Excursion(0, False, "empty")
IDLE = Excursion(1, False, "stay")
BLOCK = Excursion(1, True, "hold")


def _reduce(tokens):
    """Match each rise against the latest pending fall."""
    parts = []
    end = BLANK
    for t in tokens:
        if isinstance(t, Excursion):
            end = end.then(t)
        elif t == UP and parts and parts[-1] == DOWN:
            parts.pop()
            end = parts.pop().then(end.wrap())
        else:
            parts.extend((end, t))
            end = BLANK
    return tuple(parts) + (end,)


def normalize(driver):
    """An alternating list of excursions and at most 2(m-1) unmatched moves."""
    rules = {STAY: (IDLE,), HOLD: (BLOCK,), UP: (BLANK, UP, BLANK),
             DOWN: (BLANK, DOWN, BLANK)}
    forms = {}
    todo = [driver]
    while todo:
        node = todo.pop()
        if node in forms:
            continue
        if not node.length:
            forms[node] = (BLANK,)
        elif node.length == 1:
            if node.last not in rules:
                raise ValueError("unknown control")
            forms[node] = rules[node.last]
        elif node.left in forms and node.right in forms:
            forms[node] = _reduce(forms[node.left] + forms[node.right])
        else:
            todo.extend((node, node.right, node.left))
    return forms[driver]


def _last(v, offset):
    return Trace.letter(offset + len(v) - height(v))


def _mask(v, passive=False):
    # A passive block includes every particle, an active block has a dummy first.
    bits = contacts(v) & ((1 << len(v)) - 1)
    return bits if passive else bits >> 1


@dataclass(frozen=True)
class Result:
    state: tuple
    trace: Trace
    mask: int

    def then(self, other):
        return Result(other.state, self.trace.then(other.trace), self.mask | other.mask)


class Powers:
    """Ordinary powers on passive Catalan factors, including positive-time masks."""

    def __init__(self):
        self.table = {}

    def power(self, v, offset, ticks):
        todo = [(v, ticks)]
        while todo:
            x, t = todo.pop()
            key = x, offset, t
            if key in self.table:
                continue
            if not t or not x:
                self.table[key] = Result(x, EMPTY, 0)
            elif t == 1:
                z = sweep(x)
                self.table[key] = Result(z, _last(z, offset), _mask(z, True))
            else:
                h = t // 2
                first = self.table.get((x, offset, h))
                if first is None:
                    todo.extend(((x, t), (x, h)))
                    continue
                second = self.table.get((first.state, offset, t-h))
                if second is None:
                    todo.extend(((x, t), (first.state, t-h)))
                    continue
                self.table[key] = first.then(second)
        return self.table[v, offset, ticks]


def _merge(v, z):
    # v has head one and at least two cells on this branch.
    return sweep((v[1]+1,) + v[2:] + (0,) + z)


class Tables:
    """Transfers of all closed subexcursions at their starting level."""

    def __init__(self, budget):
        self.budget = budget
        self.maps = {}
        self.powers = Powers()

    def _wrap(self, v, c, child):
        h = child.length
        if v[0] == 1:
            if child.held:
                return None
            if len(v) == 1:
                # A dummy-only factor never supplies a physical output.
                return Result(v, Trace.letter(c).repeat(h+2), 0)
            inner = self.powers.power(v[1:], c+1, h+1)
            y = sweep((1,) + inner.state)
            trace, mask = inner.trace, inner.mask
        else:
            x, z = forest((v[0], 0) + sweep(v[1:]))
            mid = self.maps[child, c-1, x]
            if mid is None or mid.state[0] != 1:
                return None
            if z:
                offset = c + len(x)
                tail = self.powers.power(z, offset, h)
                trace = _last(z, offset).then(tail.trace)
                mask = (_mask(z, True) | tail.mask) << (len(x)-1)
                z = tail.state
            else:
                trace = _last(x, c-1).then(mid.trace)
                mask = 0
            y = _merge(mid.state, z)
        return Result(y, trace.then(_last(y, c)), mask | _mask(y))

    def _entry(self, node, c, v):
        if node.kind == "concat":
            first = self.maps[node.left, c, v]
            if first is None:
                return None
            last = self.maps[node.right, c, first.state]
            return None if last is None else first.then(last)
        if node.kind == "wrap":
            return self._wrap(v, c, node.left)
        if not node.length:
            return Result(v, EMPTY, 0)
        if node.held and v[0] == 1:
            return None
        y = sweep(v)
        return Result(y, _last(y, c), _mask(y))

    def query(self, root, level, source):
        """Fill only dependencies of the requested active input."""
        todo = [(root, level, source)]
        while todo:
            key = todo.pop()
            if key in self.maps:
                continue
            node, c, v = key
            if c < 0:
                raise ValueError("the supplied walk goes below zero")
            needed = None
            if node.kind == "concat":
                first = node.left, c, v
                if first not in self.maps:
                    needed = first
                elif self.maps[first] is not None:
                    needed = node.right, c, self.maps[first].state
            elif node.kind == "wrap" and v[0] > 1:
                x, _ = forest((v[0], 0) + sweep(v[1:]))
                needed = node.left, c-1, x
            if needed is not None and needed not in self.maps:
                todo.extend((key, needed))
            else:
                self.maps[key] = self._entry(node, c, v)
        return self.maps[root, level, source]

    def compile(self, root, level):
        return {v: self.query(root, level, v)
                for b in range(1, self.budget+1) for v in states(b)}

    def closed(self, node, r, c, y):
        """Apply a closed path to a whole forest at an anchor c>=r."""
        if c > r:
            if node.held:
                return None
            cells = [1]
            blocks = forest(y[1:])
            trace = EMPTY
        else:
            active, *rest = forest(y)
            entry = self.query(node, c, active)
            if entry is None:
                return None
            cells = list(entry.state)
            trace = entry.trace
            blocks = ((), *rest)
        for i, block in enumerate(blocks):
            if i:
                cells.append(0)
            if block:
                row = self.powers.power(block, c + len(cells), node.length)
                cells.extend(row.state)
                trace = row.trace
        return tuple(cells), trace


@dataclass(frozen=True)
class Window:
    """All positive-time last positions before the first inconsistent control."""

    trace: Trace
    tail: tuple
    failed: bool

    def join(self, lower):
        """Recover the endpoint using the lower row at trace.length."""
        return occupancies(positions(lower) + self.tail)


def decode(state, mass, driver):
    """Decode a controlled word. Correct lower-state transitions are promised."""
    n = len(state)
    p = positions(state)
    if type(mass) is not int or not 1 <= mass < n:
        raise ValueError("expected a proper mass cut")
    r = p[mass-1]
    c = max(r, p[mass]-1)
    cells = [1] + [0] * (n-c-1)
    for i in p[mass:]:
        cells[i-c] += 1
    y = tuple(cells)
    tables = Tables(n-mass+1)
    trace = EMPTY
    todo = list(reversed(normalize(driver)))
    while todo:
        node = todo.pop()
        if isinstance(node, Excursion):
            if not node.length:
                continue
            outcome = tables.closed(node, r, c, y)
            if outcome is not None:
                y, block = outcome
                trace = trace.then(block)
                continue
            if node.kind == "concat":
                todo.extend((node.right, node.left))
                continue
            if node.kind == "wrap":
                todo.extend((UP, node.left, DOWN))
                continue
            assert node.kind == "hold"
            break

        R = r + (1 if node == UP else -1)
        if R > c:
            if y[0] > 1:
                break
            c += 1
            y = sweep((y[1]+1,) + y[2:])
        elif R == c:
            y = sweep(y)
        elif y[0] == 1:
            y = (1,) + sweep(y[1:])
        else:
            c -= 1
            y = (y[0], 0) + sweep(y[1:])
        r = R
        trace = trace.then(_last(y, c))
    tail = tuple(i for i, a in enumerate(y, c) for _ in range(a))[1:]
    return Window(trace, tail, trace.length < driver.length)
