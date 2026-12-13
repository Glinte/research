"""Reconcile copies of the inverse Snaperz sweep modulo different integers."""

from fractions import Fraction
from math import gcd, lcm

from local_history import Predictor, Work, inverse
from local_history_words import Words


def moduli(n):
    """Cover more than 2n different roots of unity with small moduli."""
    degree = bound = 1
    while degree <= 2*n:
        bound += 1
        degree += sum(gcd(k, bound) == 1 for k in range(1, bound))
    # Every smaller period divides a period in the upper half.
    return tuple(range(bound//2+1, bound+1))


def weights(n):
    """Integer tables whose sum detects 0 and n..2n on a positive site."""
    qs = moduli(n)
    pairs = [(q, r) for q in qs for r in range(q)]
    rows = [[Fraction(x % q == r) for q, r in pairs] + [Fraction(x == 0 or x >= n)]
            for x in range(2*n+1)]
    pivots = []
    for j in range(len(pairs)):
        rank = len(pivots)
        if rank == len(rows):
            break
        i = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[i], rows[rank] = rows[rank], rows[i]
        pivot = rows[rank][j]
        rows[rank] = [x/pivot for x in rows[rank]]
        for k, row in enumerate(rows):
            if k != rank and row[j]:
                rows[k] = [x-row[j]*y for x, y in zip(row, rows[rank])]
        pivots.append(pairs[j])
    assert len(pivots) == len(rows)
    scale = lcm(*(row[-1].denominator for row in rows))
    out = {q: [0]*q for q in qs}
    for (q, r), row in zip(pivots, rows):
        out[q][r] = int(scale*row[-1])
    return out


class Monitor(Predictor):
    """Each symbol has its site's residue and the two support bits."""

    def __init__(self, words, q):
        super().__init__(words)
        self.q = q
        self.pair = self.own = self.right = self.flow = 0

    def put(self, code):
        w = self.words
        super().put(code)
        x, flags = divmod(code, 4)
        own, right = flags & 1, flags >> 1
        self.pair = w.join(self.pair, w.letter(flags))
        self.own = w.join(self.own, w.letter(own))
        self.right = w.join(self.right, w.letter(right))
        self.flow = w.join(self.flow, w.letter((x*(1-right)-own) % self.q))

    def copy(self, start, length):
        w = self.words

        def append(word):
            return w.join(word, w.slice(word, start, start+length))

        super().copy(start, length)
        self.pair = append(self.pair)
        self.own = append(self.own)
        self.right = append(self.right)
        self.flow = append(self.flow)


def letters(row, qs):
    for i, x in enumerate(row):
        flags = int(x > 0) + 2*int(i+1 < len(row) and row[i+1] > 0)
        for q in qs:
            yield (i, q), 4*(x % q)+flags


class Table:
    def __init__(self, n):
        self.n = n
        self.w = Words()
        self.cost = weights(n)
        self.qs = tuple(self.cost)
        self.histories = {(i, q): Monitor(self.w, q) for i in range(n) for q in self.qs}
        self.lookup = {tuple(x % q for q in self.qs): x for x in range(n)}
        self.sums = {}

    def put(self, row):
        for key, code in letters(row, self.qs):
            self.histories[key].put(code)

    def loss(self, node, q):
        if not node:
            return 0
        key = node, q
        if key not in self.sums:
            w = self.w
            if w.children[node]:
                a, b = w.children[node]
                value = self.loss(a, q) + self.loss(b, q)
            else:
                code = w.value[node]
                value = self.cost[q][code//4] if code & 1 else 0
            self.sums[key] = value
        return self.sums[key]

    def at(self, starts, index):
        h = self.histories
        return tuple(self.lookup[tuple(
            self.w.at(h[i, q].data, starts[i, q]+index)//4 for q in self.qs
        )] for i in range(self.n))

    def agree(self, starts, length, first):
        """Longest correct nonroot interval of true previous copies.

        The source for each modulus must be a segment of a real trajectory.
        Length is positive. first is the next actual nonroot row.
        """
        w, h = self.w, self.histories
        for key, code in letters(first, self.qs):
            if w.at(h[key].data, starts[key]) != code:
                return 0
        good = length
        leader = self.qs[0]
        for i in range(self.n):
            a = starts[i, leader]
            for q in self.qs:
                b = starts[i, q]
                good = w.common(h[i, leader].pair, a, h[i, q].pair, b, good)
                if i+1 < self.n:
                    next_start = starts[i+1, q]
                    if q == leader:
                        good = w.common(h[i, q].right, b, h[i+1, q].own, next_start, good)
                    good = w.common(h[i, q].flow, b, h[i, q].flow, next_start, good-1)+1
                if good == 1:
                    return good

        # Each site is certified only for the prefix surviving all tests
        # on its left. Within that prefix the inferred integers are in 0..2n.
        for i in range(self.n):
            def total(k):
                return sum(self.loss(w.slice(h[i, q].data, starts[i, q], starts[i, q]+k), q)
                           for q in self.qs)

            if total(good):
                lo, hi = 1, good
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    if total(mid):
                        hi = mid
                    else:
                        lo = mid
                good = lo
        return good


class Residues:
    def __init__(self):
        self.work = Work()
        self.table = None

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.table = table = Table(n)
        self.work = work = Work()
        root = x = (n,) + (0,)*(n-1)
        while True:
            first = inverse(x)
            if first == root:
                break
            work.rounds += 1
            trials = {key: h.propose() for key, h in table.histories.items()}
            if all(trials.values()):
                length = min(c.length for c in trials.values())
                starts = {key: c.start for key, c in trials.items()}
                good = table.agree(starts, length, first)
                if good:
                    x = table.at(starts, good-1)
                    for key, h in table.histories.items():
                        h.copy(starts[key], good)
                    work.copied += good
                    work.longest = max(work.longest, good)
                    if good == length:
                        continue
                    first = inverse(x)
                    if first == root:
                        break
                work.conflicts += 1
            table.put(first)
            work.literals += 1
            x = first

        q = table.qs[0]
        period = table.w.size[table.histories[0, q].data]+1
        # The terminal is Boolean. Compute parity by evaluating its grammar.
        parity = [0]
        for j in range(1, len(table.w.size)):
            if table.w.children[j]:
                a, b = table.w.children[j]
                parity.append(parity[a] ^ parity[b])
            else:
                parity.append(table.w.value[j] & 1)
        epsilon = parity[table.histories[n-1, q].own]
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)
