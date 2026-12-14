"""Learn z**t at the first inverse visit of each state, over GF(2)(z).

The grids below are raw monomials at prefixes, suffixes and one gate
between them. We only need orders of monomial determinants, even when
the representation being tested has dense rational intermediate values.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import inf

from arithmetic_return_family import inverse_sweep
from phase_minors import Minors
from snaperz import sweep


def legal(x):
    height = 0
    for a in x:
        height += a - 1
        if height < 0:
            return False
    return height == 0


def grid(data, u, v):
    return tuple(tuple(data.get(p + q) for q in v) for p in u)


def plus_one(t):
    return None if t is None else t + 1


class Probes:
    """A fixed trial's raw entries, gate relations and interpolation tests."""

    def __init__(self, n, pivots):
        self.n = n
        self.u = [defaultdict(list) for _ in range(n + 1)]
        self.v = [defaultdict(list) for _ in range(n + 1)]
        self.u[0][0].append(())
        self.v[n][n].append(())
        for i, p, q in pivots:
            mass = sum(p)
            self.u[i][mass].append(p)
            self.v[i][mass].append(q)

        self.words = set()
        self.lags = set()
        self.checks = set()
        self._grids()
        self._bridges()
        self._closure()

    def _grids(self):
        for i in range(self.n):
            for m, left in self.u[i].items():
                for k, right in self.v[i + 1].items():
                    if m <= k:
                        a = (k - m,)
                        self.words.update(p + a + q for p, q in product(left, right))
            if i:
                for m, left in self.u[i].items():
                    self.words.update(p + q for p, q in product(left, self.v[i][m]))

    def _lag(self, x, y):
        """Here y=I(x). The root has its own initial condition."""
        if y[0] != self.n:
            self.lags.add((x, y))
        self.words.add(x)
        self.words.add(y)

    def _bridges(self):
        n = self.n
        for i in range(n):
            for m, left in self.u[i].items():
                for k, right in self.v[i + 1].items():
                    if m > k:
                        continue
                    b = (k - m,)
                    for p, v in product(left, right):
                        self._lag(p + sweep(b + v), inverse_sweep(p + b) + v)
            if not i:
                continue
            # At the gate between i-1 and i, a,b become c,d in inverse time.
            for m, left in self.u[i - 1].items():
                for k, right in self.v[i + 1].items():
                    for a in range(max(0, i - m), k - m + 1):
                        b = k - m - a
                        c, d = inverse_sweep((a, b))
                        for p, v in product(left, right):
                            x = p + (a,) + sweep((b,) + v)
                            y = inverse_sweep(p + (c,)) + (d,) + v
                            self._lag(x, y)

    def _closure(self):
        """Read each base probe from both ends, retaining its prefix/suffix tests."""
        n = self.n
        self.words.add(sweep((n,) + (0,) * (n - 1)))
        for w in tuple(self.words):
            m = 0
            for i in range(1, n):
                m += w[i - 1]
                self.words.update(w[:i] + v for v in self.v[i].get(m, ()))
                self.words.update(u + w[i:] for u in self.u[i].get(m, ()))
                for v in self.v[i + 1].get(m + w[i], ()):
                    self._check(i, m, w[:i], (w[i],) + v)
                for u in self.u[i - 1].get(m - w[i - 1], ()):
                    self._check(i, m, u + (w[i - 1],), w[i:])

    def _check(self, i, m, p, q):
        u, v = self.u[i].get(m, ()), self.v[i].get(m, ())
        if p in u or q in v:
            return
        self.checks.add((i, m, p, q))
        self.words.add(p + q)
        self.words.update(p + s for s in v)
        self.words.update(t + q for t in u)


class Trial:
    """Matrices for one time prefix. Missing monomials are predicted as zero."""

    def __init__(self, probes, data, oracle):
        self.probes = probes
        self.data = data.copy()
        self.oracle = oracle
        self.matrices = {(i, m): grid(data, u, probes.v[i][m])
                         for i in range(1, probes.n) for m, u in probes.u[i].items()}

    def error(self):
        """Earliest failed relations, with at most one pivot per mass block."""
        t, label, pivots = inf, None, {}
        get = self.data.get
        for x, y in self.probes.lags:
            a, b = plus_one(get(x)), get(y)
            if a != b:
                order = min(a if a is not None else inf, b if b is not None else inf)
                if order < t:
                    t, label = order, y
        for i, m, p, q in self.probes.checks:
            u, v = self.probes.u[i].get(m, ()), self.probes.v[i].get(m, ())
            row = tuple(get(p + s) for s in v)
            col = tuple(get(a + q) for a in u)
            order = self.oracle.residual(row, self.matrices.get((i, m), ()), col, get(p + q))
            if order < t:
                t, label, pivots = order, None, {}
            if order == t and t < inf:
                pivots.setdefault((i, m), (i, p, q))
        return t, label, list(pivots.values())

    def reader(self, limit=inf):
        """Query a word known to have at most one term below limit."""
        n, get = self.probes.n, self.data.get

        @cache
        def read(p):
            if not p:
                return (0,)
            i = len(p) - 1
            prev = p[:-1]
            m = sum(prev)
            v = self.probes.v[i + 1].get(m + p[-1], ())
            if not v:
                return ()
            u = self.probes.u[i].get(m, ())
            if not u:
                return (None,) * len(v)
            row = read(prev)
            if all(x is None for x in row):
                return (None,) * len(v)
            matrix = ((0,),) if not i else self.matrices[i, m]
            ans = []
            for s in v:
                q = p[-1:] + s
                col = tuple(get(a + q) for a in u)
                t = self.oracle.residual(row, matrix, col)
                ans.append(t if t < limit else None)
            return tuple(ans)

        def value(word):
            if not legal(word):
                return None
            return read(word)[0]

        return value


class Phases:
    def __init__(self, n, oracle=None):
        if n < 2:
            raise ValueError("the learner needs at least two cells")
        self.n = n
        self.oracle = Minors() if oracle is None else oracle
        self.work = Counter()
        self.root = (n,) + (0,) * (n - 1)
        self.data = {self.root: 0}
        self.pivots = [(i, self.root[:i], self.root[i:]) for i in range(1, n)]
        self.probes = Probes(n, self.pivots)
        self.time = 0

    def _fill(self, previous, t, words):
        """Infer labels through t using verified predictions strictly before t."""
        value = previous.reader(t)
        before = len(self.data)
        for x in words:
            if x not in self.data:
                e = value(sweep(x))
                if e is not None:
                    self.data[x] = e + 1
        return len(self.data) - before

    def learn(self):
        while True:
            trial = Trial(self.probes, self.data, self.oracle)
            self.work["trials"] += 1
            t, label, witnesses = trial.error()
            if t == inf:
                self.work["pivots"] = len(self.pivots)
                self.work["words"] = len(self.probes.words)
                self.work["labels"] = len(self.data)
                self.work["width"] = max(len(u) for blocks in self.probes.u
                                         for u in blocks.values())
                self.work["checks"] = len(self.probes.checks)
                return trial
            if t < self.time:
                raise AssertionError("an earlier mistake should already be corrected")
            if t > self.time:
                self.time = t
                # There is only one state at time t. A failed gate relation
                # with its source already known identifies it directly.
                if label is not None:
                    self.data[label] = t
                    self.work["new_labels"] += 1
                    continue
                if self._fill(trial, t, self.probes.words):
                    self.work["new_labels"] += 1
                    continue
            if not witnesses:
                raise AssertionError("a true raw transition cannot disagree")
            self.pivots.extend(witnesses)
            old = self.probes
            self.probes = Probes(self.n, self.pivots)
            self._fill(trial, t, self.probes.words - old.words)
            self.work["new_pivots"] += len(witnesses)

def basis_at_one(matrix, oracle):
    """Select rows spanning the matrix over functions regular at one."""
    h, w = len(matrix), len(matrix[0])
    rows, cols = [], []
    while len(cols) < w:
        current = tuple(tuple(matrix[i][j] for j in cols) for i in rows)
        best = inf
        pair = None
        for i in range(h):
            if i in rows:
                continue
            row = tuple(matrix[i][k] for k in cols)
            for j in range(w):
                if j in cols:
                    continue
                column = tuple(matrix[k][j] for k in rows)
                order = oracle.residual(row, current, column, matrix[i][j], at_one=True)
                if order < best:
                    best, pair = order, (i, j)
        if pair is None:
            raise ValueError("the supplied columns are dependent")
        rows.append(pair[0])
        cols.append(pair[1])
    return rows


def terminal_parity(trial):
    """Specialize the exact monomial tensor at one using local row bases."""
    value, oracle = trial.reader(), trial.oracle
    coeff = {(): 1}
    for i in range(1, trial.probes.n):
        next_coeff = {}
        for m, v in trial.probes.v[i].items():
            words = [p + (m - sum(p),) for p in coeff if sum(p) <= m]
            matrix = tuple(tuple(value(p + q) for q in v) for p in words)
            selected = basis_at_one(matrix, oracle)
            basis = tuple(matrix[j] for j in selected)
            order = oracle.order(basis, at_one=True)
            for k, j in enumerate(selected):
                next_coeff[words[j]] = coeff[words[j][:-1]]
            for j, p in enumerate(words):
                if j in selected or not coeff[p[:-1]]:
                    continue
                for k, row in enumerate(selected):
                    replace = basis[:k] + (matrix[j],) + basis[k + 1:]
                    if oracle.order(replace, at_one=True) == order:
                        next_coeff[words[row]] ^= 1
        coeff = next_coeff
    return sum(a for p, a in coeff.items() if a and value(p + (1,)) is not None) % 2


def packed(n, oracle=None):
    if n < 1:
        raise ValueError("positive width required")
    if n == 1:
        return dict(period=1, epsilon=0, pulses=1)
    learner = Phases(n, oracle)
    trial = learner.learn()
    p = trial.reader()(sweep(learner.root)) + 1
    epsilon = terminal_parity(trial)
    return dict(period=p, epsilon=epsilon, pulses=(1 + epsilon) * p - n + 1)
