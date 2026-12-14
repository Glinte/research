"""Support prediction for rank-triple-predict.md. Run directly."""

from itertools import product

from rank_triple_stream import advance, native
from snaperz import states
from test_rank_block_mass import lap
from test_rank_charge_seventeen import inverse


def reading(x, left):
    p = sum(x[:left])
    out = []
    for a in x[left : left + 4]:
        out.append(p + int(a > 0))
        p += a
    return tuple(out)


def audit(x, left, steps, even=False):
    r = left + 3
    bits = tuple(int(a > 0) for a in x[r - 1 : r + 1])
    candidates = {(*head, *bits) for head in product((0, 1), repeat=2)}
    for _ in range(steps):
        y = inverse(x)
        old, new = reading(x, left), reading(y, left)
        candidates = advance(candidates, old, new)
        assert tuple(int(a > 0) for a in y[left : r + 1]) in candidates
        if even:
            assert native(x[r] > 0, old, new) == int(y[r] > 0)
        x = y


def witness(x, y, left, delay, period=None):
    assert [bool(a) for a in x[left:]] == [bool(a) for a in y[left:]]
    start = x, y
    for t in range((period or delay) + 1):
        assert reading(x, left) == reading(y, left)
        if t == delay:
            assert sum(x[:-1]) != sum(y[:-1])
        if t == period:
            assert (x, y) == start
        x, y = inverse(x), inverse(y)


if __name__ == "__main__":
    witness(lap(7)[4], lap(7)[9], 4, 3)
    witness((1, 2, 0, 1, 1), (2, 1, 0, 1, 1), 2, 3, 5)
    witness(lap(4)[0], lap(4)[2], 3, 1, 6)
    for n in range(5, 9):
        for x in states(n):
            for left in range(1, n - 3):
                audit(x, left, 6)
    for n in range(6, 17, 2):
        for left in range(1, n - 3):
            audit(lap(n)[0], left, len(lap(n)), even=True)
    print("Triple predictions and sharp examples passed.")
