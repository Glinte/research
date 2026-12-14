"""Sparse checks of digit groups and lag witnesses in rank-mask-lag-shifts.md."""

from itertools import product

from rank_mask_open import Strip


def build(t):
    d = 2**t
    p = d**t
    base = 4 * d**3
    n = base**t
    scale = 8 * p
    period = 8 * scale * n

    def digits(s):
        x = 0
        for i in range(t):
            s, a = divmod(s, d)
            x += (2 * d * d * a + a * a) * base**i
        return x

    first = [scale * (n + digits(s)) for s in range(p)]
    second = [-a + s for s, a in enumerate(first)]
    pulses = sorted(first + [b + period for b in second])
    assert min(y - x for x, y in zip(pulses, pulses[1:] + [pulses[0] + period])) > 7 * p
    ones = set(pulses)

    class Model(Strip):
        def bit(self, i):
            return (i % period) in ones

    for u in range(t + 1):
        low = d**u
        high = p // low
        for s in range(p):
            a, e = divmod(s, low)
            assert first[s] == first[a * low] + scale * digits(e)
            assert second[s] == second[a * low] - scale * digits(e) + e
        shifts = {}
        sums = {}
        for a, b in product(range(high), repeat=2):
            shift = digits(a) - digits(b)
            assert shifts.setdefault(shift, a - b) == a - b
            key = digits(a) + digits(b)
            sums[key] = sums.get(key, 0) + 1
            assert sums[key] <= 2 ** (t - u)

    return Model(t * t + t), first, second


def check_lags():
    model, first, second = build(3)
    p = len(first)
    i, j = 4, 8 * model.r

    def mask(cut, tick):
        return model.coordinates(cut, tick)[2] >= 2

    initial = set()
    for c in (p // 4, p // 2 - 1):
        forward, backward, ends = set(), set(), set()
        for u, v in product((0, p // 8), repeat=2):
            s = c + u - v
            a = first[s] - u
            assert c - a == second[s] + v
            start = 10 * (a - p)
            x = 10 * p + 5 - i
            y = 10 * (p - c) + j - 8
            forward.add(bytes(mask(i, start + e) for e in range(x)))
            backward.add(bytes(mask(j, -start - e) for e in range(y)))
            ends.add((mask(i, start + x), mask(j, -start - y)))
            initial.add(
                tuple(
                    model.row(tick + e)
                    for tick in (start, -start)
                    for e in (-p, -1, 0, 1, p)
                )
            )
        assert len(forward) == len(backward) == len(initial) == 1
        assert len(ends) == 4


if __name__ == "__main__":
    check_lags()
