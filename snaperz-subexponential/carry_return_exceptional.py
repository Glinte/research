"""Finite substring tests for arithmetic lanes. See carry-return-exceptional.md."""

from argparse import ArgumentParser
from bisect import bisect_right
from fractions import Fraction
from warnings import catch_warnings, filterwarnings

from carry_return_strides import Gaps, Parities


def lengths(n):
    k = 1
    while 5*k <= n:
        yield 5*k
        if 7*k <= n:
            yield 7*k
        k *= 2


def history(n, mode, site, cap=1000):
    """Literal trace for one history. Intended only for small diagnostics."""
    if n < 2:
        raise ValueError('need n >= 2')
    if mode in ('V', 'P'):
        spec, key = Parities(n), site if mode == 'V' else ~site
    else:
        spec, key = Gaps(n), (mode, site)
    if site < 0 or key not in spec.keys:
        raise ValueError('invalid site')
    word = bytearray()
    state = spec.initial
    for _ in range(cap):
        record, state = spec.frame(state)
        word.append(record.get(key, 0))
        if state == spec.initial:
            return bytes(word)
    raise ValueError('period exceeds cap')


class Families:
    """One variable per distinct factor at each tested stride and length."""

    def __init__(self, word, q, limit=None):
        if not word or type(q) is not int or q < 1:
            raise ValueError('use a nonempty word and a positive stride bound')
        self.q = q
        self.groups = {}
        self.nodes = []
        if limit is not None and (type(limit) is not int or limit < 1):
            raise ValueError('use a positive span limit')
        limit = len(word) if limit is None else min(limit, len(word))
        self.lengths = list(lengths(limit))
        # Unmodeled root factors can all be paid as exceptional. Every
        # retained root implication descends to an AP with span <= limit.
        larger = next((k for k in lengths(len(word)) if k > limit), None)
        self.tail = Fraction(len(word)-larger+1, larger) if larger else Fraction()
        for d in range(1, min(q, (limit-1)//4)+1):
            for k in self.lengths:
                count = len(word)-(k-1)*d
                if (k-1)*d >= limit:
                    break
                group = self.groups[d, k] = {}
                for start in range(count):
                    u = word[start:start+k*d:d]
                    if u not in group:
                        group[u] = len(self.nodes)
                        self.nodes.append((d, u))
        self.inside, self.choices = [], []
        for d, u in self.nodes:
            self.inside.append(self._subwords(d, u, strict=True))
            options = []
            for m in range(2, q//d+1):
                children = set()
                for a in range(min(m, len(u))):
                    children.update(self._subwords(d*m, u[a::m]))
                options.append(tuple(sorted(children)))
                if not children:
                    break
            self.choices.append(options)

    def _subwords(self, d, u, strict=False):
        at = bisect_right(self.lengths, len(u)-strict)
        if not at:
            return ()
        k = self.lengths[at-1]
        group = self.groups[d, k]
        return tuple(sorted({group[u[i:i+k]] for i in range(len(u)-k+1)}))

    def close(self, active):
        """Add the mandatory word and all tested factors of selected words."""
        active = set(active)
        for i in reversed(range(len(self.nodes))):
            if self.nodes[i][0] == 1 or i in active:
                active.add(i)
                active.update(self.inside[i])
        return active

    def score(self, active):
        """The realized maximum exceptional ratio, with exact comparisons."""
        if active != self.close(active):
            raise ValueError('membership set is not closed')
        answer = self.tail
        for (_, k), group in self.groups.items():
            missing = sum(i in active and
                          not any(all(j in active for j in choice)
                                  for choice in self.choices[i])
                          for i in group.values())
            answer = max(answer, Fraction(missing, k))
        return answer

    def rows(self):
        """Nonzero entries of the LP rows, all with right-hand side zero."""
        n = len(self.nodes)
        y = 2*n+1
        for i, options in enumerate(self.choices):
            if self.nodes[i][0] > 1:
                for j in self.inside[i]:
                    yield ((i, 1), (j, -1))
            for a, choice in enumerate(options):
                for j in choice:
                    yield ((y+a, 1), (j, -1))
            yield ((i, 1), (n+i, -1), *((y+a, -1) for a in range(len(options))))
            y += len(options)
        for (_, k), group in self.groups.items():
            yield ((2*n, -k), *((n+i, 1) for i in group.values()))

    def variables(self):
        return 2*len(self.nodes)+1+sum(map(len, self.choices))

    def dual_bound(self, prices, scale=10**9):
        """Directed integer bound valid for any approximate nonnegative prices."""
        c = [0]*self.variables()
        for row, p in zip(self.rows(), prices, strict=True):
            y = int(max(0, p)*scale)
            for i, a in row:
                c[i] += y*a
        z = 2*len(self.nodes)
        denom = max(scale, -c[z])
        c[z] += denom
        value = sum(min(0, a) for a in c)
        value += sum(max(0, c[i]) for i, (d, _) in enumerate(self.nodes) if d == 1)
        return Fraction(max(value, 0), denom)

    def solve(self):
        """Use SciPy to propose bounds. Recompute both witnesses exactly."""
        import numpy as np
        from scipy.optimize import OptimizeWarning, linprog
        from scipy.sparse import coo_matrix

        if not self.nodes:
            return Fraction(), self.tail
        n, size = len(self.nodes), self.variables()
        cost = np.zeros(size)
        cost[2*n] = 1
        bounds = np.tile([0., 1.], (size, 1))
        bounds[2*n, 1] = np.inf
        for i, (d, _) in enumerate(self.nodes):
            if d == 1:
                bounds[i, 0] = 1
        x, y, data = [], [], []
        for row, entries in enumerate(self.rows()):
            for j, a in entries:
                x.append(row)
                y.append(j)
                data.append(a)
        matrix = coo_matrix((data, (x, y)), shape=(row+1, size))
        with catch_warnings():
            filterwarnings('ignore', 'Unrecognized options.*', OptimizeWarning)
            result = linprog(cost, A_ub=matrix, b_ub=np.zeros(row+1),
                             bounds=bounds, method='highs-ipm', options={'threads': 1})
        if not result.success:
            raise RuntimeError(result.message)
        lo = self.dual_bound(-result.ineqlin.marginals)
        # Each proposed threshold gives a valid integer family after closure.
        upper = min(self.score(self.close(i for i, (d, _) in enumerate(self.nodes)
                                          if result.x[i]+1e-8 >= d**(-a/4)))
                    for a in range(13))
        return lo, upper


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices='ARCVP')
    parser.add_argument('n', type=int)
    parser.add_argument('site', type=int)
    parser.add_argument('q', type=int)
    parser.add_argument('--cap', type=int, default=1000)
    parser.add_argument('--limit', type=int)
    args = parser.parse_args()
    word = history(args.n, args.mode, args.site, args.cap)
    table = Families(word, args.q, args.limit)
    lo, hi = table.solve()
    print(len(word), len(table.nodes), table.variables(), lo, hi)


if __name__ == '__main__':
    main()
