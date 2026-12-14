"""Count inverse laps with separate binary masks. See carry-return-actions.md."""

from functools import cache

from carry_return_linear import first_nonzero
from local_history import Predictor, Work, extend
from local_history_words import Words


def balanced(groups):
    """Split a consecutive list into at most four nearly equal pieces."""
    if len(groups) == 1:
        return groups[0]
    n = len(groups)
    return tuple(balanced(groups[j*n//4:(j+1)*n//4]) for j in range(4)
                 if j*n//4 < (j+1)*n//4)


def actions(row):
    """Generate the set of action names at each site of one actual row."""
    support = tuple(x > 0 for x in row) + (False,)
    for i, x in enumerate(row):
        left, right = support[i-1], support[i+1]
        if not x:
            yield '' if right else 'Z'
        elif right:
            yield 'H' if left else 'G'
        else:
            yield 'DF' if left else 'DE'


class BinaryActions:
    """One predictor per size class and action. Tree leaves are pile sizes."""

    def __init__(self, n, tree=None):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.n = n
        self.work = Work()
        self.words = w = Words()
        self.histories = histories = {}
        self.static = static = []
        self.moves = moves = []
        roots = {}

        def add(i, name, sizes=()):
            key = i, name, sizes
            histories[key] = Predictor(w)
            return key

        def visit(i, name, spec):
            if type(spec) is int:
                return add(i, name, (spec,))
            if len(spec) < 2:
                raise ValueError("expected at least two children")
            children = [visit(i, name, part) for part in spec]
            key = add(i, name, tuple(sorted(b for _, _, group in children for b in group)))
            static.append(([key], children))
            return key

        for i in range(n):
            sizes = tuple(range(1, n-i+1))
            for name in 'GHD':
                spec = tree(i, name, sizes) if tree else balanced(sizes)
                key = visit(i, name, spec)
                if key[2] != sizes:
                    raise ValueError("size classes must partition all pile sizes")
                roots[i, name] = key
            for name in 'EFZ':
                roots[i, name] = add(i, name)

        def base(j, names):
            return [roots[j, name] for name in names] if 0 <= j < n else []

        for i in range(n):
            static.append((base(i, 'D'), base(i, 'EF')))
            static.append((base(i, 'HF'), base(i-1, 'GH')))
            static.append(([None], base(i, 'ZD') + base(i+1, 'GHD')))
            for b in range(1, n-i+1):
                old = [(i, 'H', (b,))]
                old += base(i, 'E') if b == 1 else [(i, 'G', (b-1,))]
                if i:
                    old.append((i-1, 'D', (b+1,)))
                moves.append(([(i, name, (b,)) for name in 'GHD'], old))
        static.append((base(n-1, 'GH'), []))  # final site has no right neighbor
        self.terminal = roots[n-1, 'D']

        @cache
        def weight(word):
            if not word:
                return 0
            if not w.children[word]:
                return w.value[word]
            a, b = w.children[word]
            return weight(a) + weight(b)

        @cache
        def negative(word):
            if not w.children[word]:
                return w.letter(-w.value[word])
            a, b = w.children[word]
            return w.join(negative(a), negative(b))

        @cache
        def ones(size):
            if size <= 1:
                return w.letter(1) if size else 0
            return w.join(ones(size//2), ones(size-size//2))

        self.weight = weight
        self.negative = negative
        self.ones = ones

    def labels(self, row):
        names = tuple(actions(row))
        return {(i, op, sizes): int(op in names[i] and (not sizes or row[i] in sizes))
                for i, op, sizes in self.histories}

    def put(self, row):
        for key, bit in self.labels(row).items():
            self.histories[key].put(bit)

    def at(self, starts, index):
        row = [0]*self.n
        for key, h in self.histories.items():
            i, _, sizes = key
            if len(sizes) == 1 and self.words.at(h.data, starts[key]+index):
                row[i] = sizes[0]
        return tuple(row)

    def compare(self, left, right, length):
        """First unequal sum, cancelling identical terms and zero words."""
        left = [a for a in left if self.weight(a)]
        remaining = []
        for b in right:
            if b in left:
                left.remove(b)
            elif self.weight(b):
                remaining.append(b)
        if not left and not remaining:
            return length
        if len(left) == len(remaining) == 1:
            return self.words.common(left[0], 0, remaining[0], 0, length)
        return first_nonzero(self.words, left + [self.negative(b) for b in remaining])

    def agree(self, starts, length, first):
        """Exact prefix under independent source offsets of the binary masks."""
        if not length:
            return 0
        w = self.words
        for key, bit in self.labels(first).items():
            if w.at(self.histories[key].data, starts[key]) != bit:
                return 0
        if length == 1:
            return 1

        @cache
        def tape(key, start, stop):
            if key is None:
                return self.ones(stop-start)
            a = starts[key]
            return w.slice(self.histories[key].data, a+start, a+stop)

        good = length
        for left, right in self.static:
            good = min(good, self.compare([tape(k, 0, length) for k in left],
                                          [tape(k, 0, length) for k in right], length))
            if good <= 1:
                return good
        for new, old in self.moves:
            good = min(good, 1+self.compare([tape(k, 1, length) for k in new],
                                            [tape(k, 0, length-1) for k in old], length-1))
            if good <= 1:
                return good
        return good


def packed(n, tree=None):
    """Discover the histories and count, using optional tree(i, action, sizes)."""
    table = BinaryActions(n, tree)
    extend((n,) + (0,)*(n-1), table, table.histories, table.work, None)
    terminal = table.histories[table.terminal].data
    period = table.words.size[terminal] + 1
    epsilon = table.weight(terminal) % 2
    return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)
