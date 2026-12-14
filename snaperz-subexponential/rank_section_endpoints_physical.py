"""Verify the extra marker comparison where physical propagation stops."""

from itertools import pairwise

from rank_birth_positive import episodes
from rank_section_binary import markers
from rank_section_endpoints import step
from test_rank_birth_mixed import catalan_cycles
from test_rank_block_mass import lap


def stopped(rows, checks):
    p = len(rows)
    n = len(rows[0])
    for i in range(1, n - 1):
        first = next((t for t, row in enumerate(rows) if not row[i]), None)
        if first is None:
            continue
        data = rows[first:] + rows[:first]
        terms = episodes(data, i)
        following = None
        previous = -2
        skipped = False
        for lap_number in range(2):
            for t, e, h, b in terms:
                if t + p * lap_number != previous + 1:
                    following = None
                previous = e + p * lap_number
                m = e - t
                if m - b != 1 or data[t + 1][i + 1]:
                    following = None
                    continue
                assert (h > 1) == (m > 2)
                assert not data[e][i + 1] and not data[(e + 1) % p][i + 1]
                if h == 1:
                    skipped = True
                    continue
                assert data[t + 2][i + 1] == h - 1
                assert all(data[v][i + 1] for v in range(t + 2, e))
                if following is not None:
                    assert following == (m > 3)
                    checks.add((following, skipped))
                following = h > 2
                skipped = False


def second_test(words, s):
    z, y = markers(words, 3, 1)
    assert z[s:] == y[:-s]
    starts = set()
    height = 0
    for word in words:
        starts.add(height)
        height += len(word)
    active = (i for i in range(s, len(z)) if z[i])
    return all((k - s + 1 in starts) == (l in starts) for k, l in pairwise(active))


if __name__ == "__main__":
    checks = set()
    for n in range(3, 10):
        for rows in catalan_cycles(n):
            stopped(rows, checks)
    for n in range(3, 31):
        stopped(lap(n), checks)
    assert len(checks) == 4
    print("All four combinations of next bit and skipped runs passed.")
    for loop in ("011", "1"):
        q = tuple(map(int, "1001001001"))
        sequence = []
        for choice in map(int, loop * 5):
            w, q = step(q, 3, 1, choice)
            sequence.append(w)
        assert not second_test(sequence, 10)
    assert second_test([[3] * 146] * 5, 147)
    assert second_test([[4, 4] + [3] * 142 + [4]] * 5, 145)
