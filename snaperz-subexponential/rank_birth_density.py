"""Verify the pile potential and the paired positive birth budgets."""

from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from rank_birth_positive import episodes
from snaperz import states
from test_rank_block_mass import lap


def potential(row):
    return sum(2 * i * x + (x - 1) * (x - 2) // 2 for i, x in enumerate(row) if x)


def cost(row):
    value = 0
    for left, x, right in zip((0,) + row, row, row[1:] + (0,)):
        if x:
            value += 3 * bool(left) + (x == 1 and not right)
            if left and right:
                value += x - 1
    return value


def credit(h):
    assert h % 2 == 0
    return 0 if not h else 13 if h == 2 else -5


def check_packed(n):
    rows = lap(n)
    p = len(rows)
    even = n % 2 == 0
    phi = list(map(potential, rows))
    for t, row in enumerate(rows):
        assert 0 <= phi[t] <= n * (n - 1)
        assert cost(row) == n + phi[t] - phi[(t + 1) % p]

    positive = [0] * p
    balance = [0] * p
    total = used = 0
    for i in range(1, n):
        terms = episodes(rows, i)
        scores = {}
        for t, e, h, b in terms:
            a = e - t - b
            pile = rows[e][i]
            assert all(rows[v][i] == pile for v in range(e - b + 1, e + 1))
            extra = (b - 1) * (pile - 1) + (pile == 1)
            score = 3 * (3 * b + extra)
            if even:
                outgoing = credit(pile - 1)
                incoming = credit(h) if a else 0
                balance[e] += outgoing
                balance[t] -= incoming
                score += outgoing - incoming
            assert score >= 0
            scores[t] = score
            total += score

        for t, e, h, b in terms:
            if h >= b:
                continue
            positive[t] += 1
            s = sum(rows[e][:i]) - n - e
            end = sum(rows[t][:i]) - n - t - 1
            assert -1 - e - n <= s <= end <= -1 - t
            d = b - h
            bound = 52 + 9 * max(0, d - 4) if even else 21 + 9 * d
            assert scores[t] + scores[s % p] >= bound
            used += bound

    assert not any(balance)
    assert used <= total <= 3 * n * p

    # Every start, including windows crossing one or several lap boundaries.
    prefix = list(accumulate(positive, initial=0))

    def before(t):
        laps, tail = divmod(t, p)
        return laps * prefix[-1] + prefix[tail]

    def budget(a, b):
        return n * (b - a + n) + phi[(a - n) % p] - phi[b % p]

    for length in (n, 2 * n, 8 * n, p):
        for a in range(p):
            b = a + length
            hits = before(b) - before(a) + before(-a) - before(-b)
            supply = 3 * (budget(a, b) + budget(-b, -a))
            assert (52 if even else 30) * (hits - 2 * n) <= supply + (
                36 * n if even else 0
            )


if __name__ == "__main__":
    for width in range(1, 11):
        for x in states(width):
            y = inverse_sweep(x)
            assert 0 <= potential(x) <= width * (width - 1)
            assert cost(x) == width + potential(x) - potential(y)
    for width in range(2, 31):
        check_packed(width)
    print("Pile potential through width 10 and packed birth budgets through 30 passed.")
