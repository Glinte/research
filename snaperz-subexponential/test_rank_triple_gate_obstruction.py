"""Check the cost-one diagonal conflicts on general and packed odd rows."""

from arithmetic_return_family import inverse_sweep
from test_rank_block_mass import lap


def triples(row):
    return tuple(all(row[i - 1 : i + 2]) for i in range(1, len(row) - 1))


def mass(row, i):
    return sum(row[:i]) + bool(row[i])


def check_diagonal(rows, t, i, pair, opened):
    j = i + 1
    row = rows[t]
    assert row[i : j + 1] == pair
    assert not triples(row)[j - 1]
    stay = mass(row, j)
    diagonal = mass(row, i) + 1
    assert diagonal == stay - 1
    assert mass(rows[t + 1], j) == (diagonal if opened else stay)


def test_period_three():
    for radius in (1, 2, 5, 10, 23, 50):
        m = 4 * radius + 7
        root = (2, 3, 0) * m + (0,) * (2 * m)
        assert len(root) == sum(root) == 5 * m
        assert all(sum(root[:k]) >= k for k in range(len(root)))
        rows = [root]
        for _ in range(4 * radius + 4):
            rows.append(inverse_sweep(rows[-1]))
        i = 6 * radius + 9
        s = 3 * radius
        for row in rows[s - radius :]:
            assert not any(triples(row)[i - radius - 1 : i + radius + 1])
        check_diagonal(rows, s, i, (2, 3), False)
        check_diagonal(rows, s + 4, i, (3, 0), True)


def test_packed_conflict():
    rows = lap(25)
    s, t = 1379, 2317
    for d in range(-2, 3):
        assert triples(rows[s + d]) == triples(rows[t + d])
    for u in (s, t):
        assert (mass(rows[u], 21), mass(rows[u], 22)) == (22, 24)
    check_diagonal(rows, s, 21, (3, 0), True)
    check_diagonal(rows, t, 21, (2, 1), False)
