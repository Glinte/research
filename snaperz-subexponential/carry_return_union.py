"""Grow an unambiguous phase diagram by aliasing previously seen endings."""

from dataclasses import dataclass

from carry_return_basis import Node, conflict, discrepancy, path, totals


def default_tag(word, phase, cut):
    """Use only the minimum suffix to choose a destination."""
    return None


@dataclass(frozen=True)
class Result:
    period: int
    visits: int
    epsilon: int
    pulses: int
    start: Node
    end: Node
    forced: frozenset
    trials: tuple

    def phase(self, word):
        hit = path(self.start, self.end, word)
        return None if hit is None else hit[0]


class Trial:
    def __init__(self, forced, tag):
        self.start = Node((), 0)
        self.end = Node(None, 0)
        self.canonical = {(): self.start}
        self.pool = {}
        self.forced = forced
        self.tag = tag
        self.insertions = 0

    def insert(self, word, phase):
        """Insert a true occurrence, or ask to split a previously aliased branch."""
        self.insertions += 1
        u = self.start
        for i, a in enumerate(word, 1):
            if i == len(word):
                u.connect(a, self.end, phase-u.birth)
                return
            prefix = word[:i]
            if prefix in self.canonical:
                u = self.canonical[prefix]
                continue
            key = word[i:], self.tag(word, phase, i)
            if prefix not in self.forced and key in self.pool:
                u.connect(a, self.pool[key], phase-u.birth)
                return
            if a in u.out:
                # Canonical states always start at the first time of their prefix.
                return prefix
            v = Node(prefix, phase)
            self.pool.setdefault(key, v)
            self.canonical[prefix] = v
            u.connect(a, v, phase-u.birth)
            u = v

    def run(self, root):
        """Finish a correct diagram or give a prefix to split on the next trial."""
        self.insert(root, 0)
        while True:
            collision = conflict(self.start, self.end)
            if collision is not None:
                u, a = collision
                return u.prefix+(a,)

            error = discrepancy(self.start, self.end, root)
            if error is None:
                return None
            x = error.word
            accepted = path(self.start, self.end, x)
            if accepted is None:
                assert not error.excess
                split = self.insert(x, error.phase)
                if split is not None:
                    return split
                continue

            # This path predicts the wrong phase. It must use at least one alias.
            for i, v in enumerate(accepted[1][1:-1], 1):
                if v.prefix != x[:i]:
                    return x[:i]
            raise AssertionError("an all-canonical prediction must be genuine")


def packed(n, tag=default_tag):
    """Compute the packed statistics and a phase diagram from width alone."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    root = (n,)+(0,)*(n-1)
    forced = set()
    trials = []
    while True:
        t = Trial(forced, tag)
        split = t.run(root)
        trials.append((len(t.canonical)+1, t.insertions))
        if split is None:
            period, visits = totals(t.start, t.end)
            epsilon = visits % 2 if n > 1 else 0
            return Result(period, visits, epsilon, (1+epsilon)*period-n+1,
                          t.start, t.end, frozenset(forced), tuple(trials))
        assert split not in forced
        forced.update(split[:i] for i in range(1, len(split)+1))
