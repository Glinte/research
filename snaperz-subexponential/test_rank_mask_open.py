"""Check the local dynamics and the quantitative hidden-current construction."""

from dataclasses import dataclass
from itertools import product

from rank_mask_open import Strip


@dataclass(frozen=True)
class Small(Strip):
    message: tuple

    def bit(self, i):
        return self.message[i % len(self.message)]

    @property
    def period(self):
        return 10 * len(self.message)


def test_all_short_messages():
    for bits in product(range(2), repeat=4):
        strip = Small(2, bits)
        for t in range(strip.period):
            for j in range(1, 8 * strip.r + 1):
                p = strip.prefix(j, t)
                x = strip.pile(j, t)
                y = strip.pile(j - 1, t)
                f = strip.flux(j, t)
                assert j <= p <= strip.n
                assert strip.prefix(j + 1, t) - p == x
                assert p - strip.prefix(j, t + 1) == f == y * (x == 0) - (y > 0)
                assert 0 <= x <= 5
                if (j + t) % 2 == 0:
                    assert (y == 0 and x % 2 == 0) or (y % 2 == x % 2 == 1)
                else:
                    assert p % 2 == 0
                # Both inequalities change only within the narrow range of P.
                mid = 12 + 3 * j
                for rank in range(mid - 6, mid + 4):
                    assert (p >= rank) == (strip.prefix(j, rank - strip.n - t) >= rank)


def test_current_frames():
    words = ((4, 0, -1, -1, 2, 0, -1, -1, -1, -1), (2, 0, -1, -1, 4, 0, -1, -1, -1, -1))
    a, b = words
    assert a not in [b[i:] + b[:i] for i in range(len(b))]
    for r in (1, 2, 3, 7, 30):
        u = Strip(r)
        s = u.size
        d = u.spacing
        assert u.period < 2**u.n
        for i in sorted({0, 1, s // 2, s - 1}):
            for h in sorted({0, s // 2, s - 1}):
                for b in (d // 4, d // 2):
                    for adjust in (-1, 0, 1):
                        frame = h * d + b + 2 * s * i + adjust
                        assert 0 <= frame < u.window
                        start = u.start(i) + 10 * frame
                        expected = words[d // 4 <= (frame - 2 * s * i) % d < d // 2]
                        assert (
                            tuple(u.flux(u.edge, start + t) for t in range(10))
                            == expected
                        )
                        for j in (u.edge - r - 2, u.edge, u.edge + r):
                            assert all(
                                bool(u.pile(j, start + t))
                                == bool(u.pile(j, u.start(0) + 10 * frame + t))
                                for t in range(10)
                            )


def test_separated_runs():
    for r in (2, 3):
        u = Strip(r)
        s = u.size
        for i in range(s):
            for j in range(i + 1, s):
                for h in range(s):
                    x = h * u.spacing + u.spacing // 4 + 2 * s * i
                    assert 10 * x > 2 * u.n + 2
                    assert 10 * (u.window - x - 2 * s) > 2 * u.n + 2
                    a = (u.flux(u.edge, u.start(i) + 10 * x + t) for t in range(20 * s))
                    b = (u.flux(u.edge, u.start(j) + 10 * x + t) for t in range(20 * s))
                    assert sum(val == 4 for val in a) == 2 * s
                    assert sum(val == 4 for val in b) == 2 * s
                    assert all(
                        u.flux(u.edge, u.start(i) + 10 * k) == 2
                        and u.flux(u.edge, u.start(j) + 10 * k) == 4
                        for k in range(x, x + 2 * s)
                    )


def test_completed_rows():
    from itertools import accumulate

    from arithmetic_return_family import inverse_sweep
    from defect_front import front

    for r in (3, 8, 12):
        u = Strip(r)
        ticks = {-1, 0, 1, u.period - 1}
        for i in (0, u.size // 2, u.size - 1):
            t = u.start(i) + 10 * (u.spacing // 4 + 2 * u.size * i)
            ticks.update(range(t - 5, t + 12))
            ticks.update(range(-t - 6 * r, -t + 6 * r))
        for t in ticks:
            x = u.row(t)
            assert len(x) == sum(x) == u.n
            assert front(x) is None
            sums = list(accumulate(x))
            assert all(y >= i for i, y in enumerate(sums, 1))
            assert all(sums[j - 1] == u.prefix(j, t) for j in range(4, 8 * r + 1))
            assert inverse_sweep(x)[4 : 8 * r] == u.row(t + 1)[4 : 8 * r]


def test_both_parities_of_cut():
    for r in (3, 8, 20):
        u = Strip(r)
        s = u.size
        d = u.spacing
        for ell in range(2 * r, 6 * r + 1):
            e = ell % 2
            z = (ell - 4 * r + e) // 2
            for i, h in product((0, s // 2, s - 1), repeat=2):
                k = h * d + d // 4 + 2 * s * i + z
                for a in range(k - 2, k + 2):
                    t = 10 * (i * u.window + a) + 1 - ell
                    expected = [4 - 2 * ((a >= k) ^ e), 2 + 2 * ((a + e >= k) ^ e)]
                    assert [u.flux(ell, t + j) for j in (0, 4)] == expected


def test_distinct_completion():
    from itertools import accumulate

    from arithmetic_return_family import inverse_sweep
    from defect_front import front

    for r in (16, 20, 45):
        u = Strip(r)
        for t in (0, -1, u.period // 2, -(u.period**3) + 123456789):
            row = u.distinct_row(t)
            assert sum(row) == len(row) == u.n and front(row) is None
            sums = list(accumulate(row))
            assert all(y >= i for i, y in enumerate(sums, 1))
            end = 8 * r + 1 + int(row[0] == 1)
            phase = 0
            for i in reversed(range(2 * r + 6)):
                a = end + 4 * i
                word = row[a : a + 4]
                assert sorted(word) == [1, 1, 1, 3]
                phase = phase * 4 + word.index(3)
            assert phase == t % u.period
            assert inverse_sweep(row)[4 : 8 * r] == u.distinct_row(t + 1)[4 : 8 * r]
