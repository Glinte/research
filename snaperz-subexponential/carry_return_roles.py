"""Linear checks on separate gap-gate roles. See carry-return-roles.md."""

from operator import neg
from typing import NamedTuple


def positive(x):
    return int(x > 0)


def negative_positive(x):
    return -int(x > 0)


def minus_one(x):
    return -1


class Role(NamedTuple):
    i: int
    c: int  # incoming left gap, capped at 2
    b: int  # untouched right gap, capped at 3
    now: int = 0  # consecutive J's to the right in this sweep
    old: int = 0  # consecutive J's diagonally to earlier sweeps

    @property
    def after(self):
        """Left output gap, capped at 2."""
        return 2 if self.c == 2 else int(self.c == 0 and self.b > 0)

    @property
    def out(self):
        """Right output gap, capped at 2."""
        return min(2, self.b + (self.c == 1) - (self.c == 0 and self.b > 0))

    def length(self, depth, label):
        return min(depth, label+1) if self.c == self.b == 0 else 0


def alphabet(i, width, depth):
    for c in range(3 if i else 2):
        for b in (range(4) if i+1 < width else (2,)):
            for now in range(1+depth*(Role(i, c, b).out == 0)):
                for old in range(1+depth*(b == 0)):
                    yield Role(i, c, b, now, old)


class Roles:
    """A circuit for Strides, Nested or Pooled with two idle-run labels."""

    def __init__(self, n, depth=2):
        if type(depth) is not int or depth < 0:
            raise ValueError('use a nonnegative depth')
        self.depth = depth
        self.width = width = n-1
        self.laws = []
        self.keys = [('Z', i) for i in range(width)]
        self.state_keys = self.keys.copy()
        roles = [list(alphabet(i, width, depth)) for i in range(width)]
        for group in roles:
            self.keys.extend(group)
            self.state_keys.extend(r for r in group if r.c != 1)
        self.initial = (0,)*len(self.state_keys)

        def law(left, right=(), shift=0, extra=()):
            terms = [(r, 0, None) for r in left]
            terms.extend((r, shift, neg) for r in right)
            terms.extend(extra)
            if terms:
                self.laws.append((None, terms))

        for i, group in enumerate(roles):
            z = 'Z', i
            # The incoming left class 2 is implicit in the other two.
            if i:
                law((r for r in group if r.c == 1),
                    (r for r in roles[i-1] if r.out == 1))
            else:
                law((r for r in group if r.c == 1),
                    (r for r in group if r.after == 1), -1)
                law((z,))
            if i+1 == width:
                law(group, extra=[(z, 0, minus_one)])
                continue

            nxt, right = roles[i+1], ('Z', i+1)
            for s in range(depth+1):
                # Incoming left 0 at the next gate, split by leading J's.
                law((r for r in group if r.out == 0 and r.now == s),
                    (r for r in nxt if r.c == 0 and r.length(depth, r.now) == s))
                # Untouched right 0, split by leading J's on the old diagonal.
                law((r for r in group if r.b == 0 and r.old == s),
                    (r for r in nxt if r.after == 0 and r.length(depth, r.old) == s), -1)
            law((r for r in group if r.b == 1), (r for r in nxt if r.after == 1), -1)
            # Old F at i+1 is old out=2 here. This avoids summing over
            # both labels of F with b=0 in a single equation.
            law((r for r in group if r.b == 2), (r for r in group if r.out == 2),
                -1, [(right, -1, positive)])
            law((r for r in group if r.b == 3), extra=[(right, -1, negative_positive)])
            law([right] + [r for r in group if r.c == 0 and r.b == 3],
                (r for r in group if r.c == 1 and r.b >= 2), extra=[(right, -1, neg)])

    def decode(self, state):
        """Recover the output row and the capped old diagonal at each site."""
        row = list(state[:self.width])
        old = [0]*self.width
        for r, value in zip(self.state_keys[self.width:], state[self.width:]):
            if value:
                row[r.i] += r.after
                old[r.i] = r.length(self.depth, r.old)
        return row, old

    def terminal(self, state):
        return int(sum(self.decode(state)[0]) == self.width)

    def frame(self, state):
        row, old = self.decode(state)
        result, local = {}, []
        c = row[0]
        for i in range(self.width):
            b = row[i+1] if i+1 < self.width else 2
            r = Role(i, min(c, 2), min(b, 3))
            local.append(r)
            if c > 2:
                result['Z', i] = c-2
            c = b + (c == 1) - (c == 0 and b > 0)
        run = 0
        for r in reversed(local):
            now = run if r.out == 0 else 0
            before = old[r.i+1] if r.b == 0 else 0
            result[Role(r.i, r.c, r.b, now, before)] = 1
            run = r.length(self.depth, now)
        return result, tuple(result.get(k, 0) for k in self.state_keys)
