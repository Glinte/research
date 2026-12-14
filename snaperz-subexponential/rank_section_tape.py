"""Verify endpoint pairs and count periods by coding gaps in units of weight."""

from collections import deque


def _code(weight):
    return (1,) + (0,) * (weight - 1)


def _encode(h, jump, queue):
    return tuple(bit for x in queue for bit in _code(h + jump * x))


def _decode(h, jump, cells):
    starts = [i for i, x in enumerate(cells) if x]
    assert starts[0] == 0
    lengths = [j - i for i, j in zip(starts, starts[1:] + [len(cells)], strict=True)]
    assert set(lengths) <= {h, h + jump}
    return tuple(int(k > h) for k in lengths)


def _apply(action, cells):
    tests, out = action
    if any(cells[i] != value for i, value in tests.items()):
        raise ValueError("incompatible endpoints")
    return tuple(cells[i] if i >= 0 else ~i for i in out)


def _require(tests, source, value):
    actual = tests.setdefault(source, value) if source >= 0 else ~source
    if actual != value:
        raise ValueError("incompatible endpoint tests")


def _compose(left, right):
    tests, mid = left
    checks, out = right
    tests = tests.copy()
    for i, value in checks.items():
        _require(tests, mid[i], value)
    return tests, tuple(mid[i] if i >= 0 else i for i in out)


def _section(h, jump, s, width, rule):
    first, last = h + jump * (rule >> 1), h + jump * (rule & 1)
    cells = deque(range(width))
    tests = {}

    def replace(old, new):
        for value in _code(old):
            _require(tests, cells.popleft(), value)
        _require(tests, cells[0], 1)
        cells.extend(~x for x in _code(new))
        if not h * s <= len(cells) <= (h + jump) * s:
            raise ValueError("impossible queue weight")

    replace(h + jump, first)
    cells.rotate(-(438 - first - last))
    replace(last, h + jump)
    return tests, tuple(cells)


class EndpointTape:
    """A grammar for pairs of endpoint bits, with the last rule as root.

    Terminal 2*a+b indicates a long first gap iff a and a long last gap
    iff b. Other rules are pairs of earlier indices in left-to-right order.
    """

    def __init__(self, h, jump, initial, rules):
        initial = tuple(initial)
        s = len(initial)
        if h not in (3, 4) or jump not in (1, 2) or s < 2:
            raise ValueError("need h=3,4, jump=1,2 and delay at least two")
        if set(initial) - {0, 1}:
            raise ValueError("nonbinary queue")
        self.h, self.jump = h, jump
        self.rules = tuple(rules)
        self.sizes = []
        shifts = []
        for i, rule in enumerate(self.rules):
            if isinstance(rule, int) and 0 <= rule < 4:
                self.sizes.append(1)
                shifts.append(jump * ((rule >> 1) - (rule & 1)))
            elif (
                isinstance(rule, tuple)
                and len(rule) == 2
                and all(isinstance(j, int) and 0 <= j < i for j in rule)
            ):
                a, b = rule
                self.sizes.append(self.sizes[a] + self.sizes[b])
                shifts.append(shifts[a] + shifts[b])
            else:
                raise ValueError(
                    "expected an endpoint pair or two earlier rule indices"
                )
        if not shifts:
            raise ValueError("missing root rule")
        self.size = self.sizes[-1]
        self.initial = _encode(h, jump, initial)
        self.root = len(shifts) - 1, len(self.initial)
        # A rule may be reached with different weights. Propagate only the
        # widths in use, then build the needed actions from the bottom up.
        needed = [set() for _ in shifts]
        needed[-1].add(len(self.initial))
        for i in reversed(range(len(shifts))):
            for w in needed[i]:
                if not h * s <= w <= (h + jump) * s:
                    raise ValueError("impossible queue weight")
                if isinstance(self.rules[i], tuple):
                    a, b = self.rules[i]
                    needed[a].add(w)
                    needed[b].add(w + shifts[a])
        self.actions = {}
        for i, rule in enumerate(self.rules):
            for w in needed[i]:
                if isinstance(rule, int):
                    action = _section(h, jump, s, w, rule)
                else:
                    a, b = rule
                    action = _compose(
                        self.actions[a, w], self.actions[b, w + shifts[a]]
                    )
                self.actions[i, w] = action
        self.final = _decode(h, jump, _apply(self.actions[self.root], self.initial))

    def section(self, k):
        """Actual gap sizes of zero-based section k."""
        if not 0 <= k < self.size:
            raise IndexError(k)
        i, cells = self.root[0], self.initial
        while isinstance(self.rules[i], tuple):
            a, b = self.rules[i]
            if k < self.sizes[a]:
                i = a
            else:
                k -= self.sizes[a]
                cells = _apply(self.actions[a, len(cells)], cells)
                i = b
        q = deque(_decode(self.h, self.jump, cells))
        first = self.rules[i] >> 1
        gaps = []
        total = 0
        while total < 438:
            x = q.popleft()
            if not gaps:
                x = first
            gap = self.h + self.jump * x
            gaps.append(gap)
            total += gap
            q.append(x)
        assert total == 438
        return tuple(gaps)

    def period(self):
        """Least period in whole blocks, rejecting drives that cannot repeat."""
        action = self.actions[self.root]
        cells = self.initial
        if len(action[1]) != len(cells):
            raise ValueError("nonzero drift in repeated block")
        for r in range(1, sum(self.initial) + 1):
            cells = _apply(action, cells)
            if cells == self.initial:
                return r
        raise ValueError("no periodic continuation")
