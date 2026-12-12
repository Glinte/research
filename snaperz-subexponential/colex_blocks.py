"""Grammar synthesis for arbitrary products of selected colex corrections."""

from functools import lru_cache

from colex_sweep import Grammar, rank
from depth_layers import depths
from depth_layers import state as occupancy
from rank_contour import move


def apply(x, gates):
    """Apply selected correction layers in chronological order."""
    b = next((j for j, v in enumerate(x) if v >= 2), len(x))
    d = depths(x)
    for i in gates:
        if i-1-d[i-1] > b:
            d = move(d, i)
    return occupancy(d)


class Block(Grammar):
    """Use one grammar layer for all the supplied corrections combined."""

    def __init__(self, n, gates):
        if type(n) is not int or n < 1:
            raise ValueError('bad width')
        gates = tuple(gates)
        if any(not 1 <= i < n for i in gates):
            raise ValueError('bad gate')
        self.n = n
        super().__init__()
        self.gates = gates
        self.observed = sorted({h for i in gates for h in (i, i+1, i+2) if h <= n})
        self.layer = self._compile()
        self.size = self.rules[self.layer][0]
        del self._index

    def _compile(self):
        # The suffix is a representative for the current descent only.
        # All future displacements depend just on the memoization key.
        x = [0]*self.n

        @lru_cache(None)
        def visit(k, t, b, records):
            if k == 0:
                v = tuple(x)
                return self._run(1, rank(apply(v, self.gates))-rank(v))
            children = []
            j = k-1
            for r in ((j, *range(t, j, -1)) if j else (0,)):
                x[j] = t-r
                given = tuple((j, r, t) for i in self.observed if r < i <= t)
                children.append(visit(j, r, j if t-r > 1 else b, given+records))
            return self._join(*children)

        root = visit(self.n, self.n, self.n, ())
        self.calls = visit.cache_info().currsize
        visit.cache_clear()
        return root

    def translation(self, index):
        if not 0 <= index < self.size:
            raise ValueError('bad position')
        return self._read(self.layer, index)

    def successor(self, index):
        return index+self.translation(index)


def binary_sample(n, first, last, bits):
    """Build the independent two-particle examples for a consecutive block."""
    size = min(last//3, (last-first+2)//2)
    if not (1 <= first <= last < n and 0 <= bits < 1 << size):
        raise ValueError('invalid range or bits')
    x = [1]*(last-3*size)+[size+1]
    for j in range(size):
        x.extend((2, 0, 0) if bits >> j & 1 else (1, 1, 0))
    return tuple(x+[1]*(n-last-1))
