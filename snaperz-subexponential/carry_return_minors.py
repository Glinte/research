"""Matching certificates for monomial determinants over GF(2)."""

from math import gcd, inf

from phase_minors import Minors, determinant, order_one


def assignment(matrix):
    """Minimum assignment price and nonnegative reduced prices, matched diagonal."""
    n = len(matrix)
    left = [0]*(n+1)
    right = [0]*(n+1)
    owner = [0]*(n+1)
    previous = [0]*(n+1)
    for row in range(1, n+1):
        # The dummy column zero points to the new unmatched row.
        owner[0] = row
        j = 0
        reached = [False]*(n+1)
        slack = [inf]*(n+1)
        while owner[j]:
            reached[j] = True
            i = owner[j]
            delta = inf
            for k, price in enumerate(matrix[i-1], 1):
                if reached[k]:
                    continue
                if price is not None:
                    d = price-left[i]-right[k]
                    if d < slack[k]:
                        slack[k] = d
                        previous[k] = j
                if slack[k] < delta:
                    delta = slack[k]
                    dest = k
            if delta == inf:
                return None
            for k in range(n+1):
                if reached[k]:
                    left[owner[k]] += delta
                    right[k] -= delta
                elif slack[k] != inf:
                    slack[k] -= delta
            j = dest
        while j:
            k = previous[j]
            owner[j] = owner[k]
            j = k

    matched = [0]*n
    for j in range(1, n+1):
        matched[owner[j]-1] = j
    reduced = tuple(tuple(None if a[j-1] is None else a[j-1]-left[i]-right[j]
                          for j in matched)
                    for i, a in enumerate(matrix, 1))
    return -right[0], reduced


def components(matrix):
    """Strong components after contracting the chosen diagonal matching."""
    n = len(matrix)
    outgoing = [[] for _ in range(n)]
    incoming = [[] for _ in range(n)]
    for i, row in enumerate(matrix):
        for j, a in enumerate(row):
            if a is not None and i != j:
                outgoing[i].append(j)
                incoming[j].append(i)
    order = []
    seen = set()
    for i in range(n):
        if i not in seen:
            seen.add(i)
            todo = [(i, iter(outgoing[i]))]
            while todo:
                j, edges = todo[-1]
                for k in edges:
                    if k not in seen:
                        seen.add(k)
                        todo.append((k, iter(outgoing[k])))
                        break
                else:
                    order.append(j)
                    todo.pop()

    seen.clear()
    for i in reversed(order):
        if i not in seen:
            seen.add(i)
            part = [i]
            for j in part:
                for k in incoming[j]:
                    if k not in seen:
                        seen.add(k)
                        part.append(k)
            part.sort()
            yield tuple(tuple(matrix[j][k] for k in part) for j in part)


def primitive(matrix):
    """Extract the gcd of directed cycle sums by shortest-path potentials."""
    n = len(matrix)
    dist = [0]+[inf]*(n-1)
    todo = set(range(n))
    while todo:
        i = min(todo, key=dist.__getitem__)
        todo.remove(i)
        if dist[i] == inf:
            raise ValueError("the block must be strongly connected")
        for j, a in enumerate(matrix[i]):
            if a is not None and dist[i]+a < dist[j]:
                dist[j] = dist[i]+a
    scale = 0
    for i, row in enumerate(matrix):
        for j, a in enumerate(row):
            if a is not None:
                scale = gcd(scale, a+dist[i]-dist[j])
                if scale == 1:
                    return 1, matrix
    scale = scale or 1
    return scale, tuple(tuple(None if a is None else (a+dist[i]-dist[j])//scale
                              for j, a in enumerate(row))
                        for i, row in enumerate(matrix))


def full_rank(rows):
    """Independence of binary rows stored as integer masks."""
    basis = {}
    for row in rows:
        while row:
            bit = row.bit_length()
            if bit not in basis:
                basis[bit] = row
                break
            row ^= basis[bit]
        else:
            return False
    return True


def odd(matrix, at_one):
    """Parity of all matchings, or of just those of zero reduced price."""
    return full_rank(sum(1 << j for j, a in enumerate(row)
                         if (a is not None if at_one else a == 0))
                     for row in matrix)


class MatchingMinors(Minors):
    """Single-place certificates with a sparse fraction-free fallback."""

    def __init__(self):
        super().__init__()
        self.values = {}
        self.assigned = {}
        self.solved = {}

    def orders(self, matrix):
        return self.order(matrix), self.order(matrix, True)

    def order(self, matrix, at_one=False):
        if len(matrix) < 3:
            return Minors.orders(self, matrix)[at_one]
        self.work["calls"] += 1
        key = matrix, at_one
        if key not in self.values:
            self.work["matrices"] += 1
            self.work["dimension"] = max(self.work["dimension"], len(matrix))
            self.values[key] = self._order(matrix, at_one)
        return self.values[key]

    def _order(self, matrix, at_one):
        if at_one and odd(matrix, True):
            self.work["odd_support"] += 1
            return 0
        if matrix not in self.assigned:
            self.assigned[matrix] = assignment(matrix)
            self.work["assignments"] += 1
        solution = self.assigned[matrix]
        if solution is None:
            self.work["no_matching"] += 1
            return inf

        shift, reduced = solution
        if not at_one and odd(reduced, False):
            self.work["odd_optimum"] += 1
            return shift

        value = 0 if at_one else shift
        for part in components(reduced):
            n = len(part)
            self.work["component"] = max(self.work["component"], n)
            if n == 1:
                continue
            scale, block = primitive(part)
            if scale > 1:
                self.work["scaled"] += 1
            if (block, at_one) not in self.solved:
                self._solve(block, at_one)
            factor = (scale & -scale) if at_one else scale
            order = self.solved[block, at_one]
            if order == inf:
                return inf
            value += factor*order
        return value

    def _solve(self, block, at_one):
        if len(block) == 2:
            self.solved[block, at_one] = Minors.orders(self, block)[at_one]
        elif odd(block, at_one):
            self.solved[block, at_one] = 0
        else:
            self.work["eliminations"] += 1
            self.work["elimination_size"] = max(self.work["elimination_size"], len(block))
            f = determinant(block, self.work)
            self.solved[block, False] = min(f, default=inf)
            self.solved[block, True] = order_one(f)
