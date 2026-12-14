"""Audit one-cut propagation, including pairs with unspecified initial states."""

from itertools import product

from rank_triple_stream import crossing, encode, replay_strip, step
from test_rank_birth_mixed import catalan_cycles
from test_rank_block_mass import lap


def check(rows):
    for i in range(1, len(rows[0]) - 1):
        for t, x in enumerate(rows):
            j = i + 1
            v, w = crossing(x, i), crossing(x, j)
            state = encode(x[i], x[j])
            y = rows[(t + 1) % len(rows)]
            assert step(state, v, w > 0) == (encode(y[i], y[j]), w)


def test_physical():
    for n in range(3, 10):
        for rows in catalan_cycles(n):
            check(rows)
    for n in range(10, 25):
        check(lap(n))


def test_all_input_lengths():
    # Explore the entire pair graph with an integer cap, ignoring physical
    # compatibility between copies. A counter reaches four iff the bound fails.
    size = 25
    states = [s for s in range(-size, size + 1) if s != -1]
    trans = {}
    for s in states:
        trans[s] = {}
        for v, bit in product(range(-size, 2), range(2)):
            try:
                new, w = step(s, v, bit)
            except ValueError:
                continue
            if abs(new) <= size:
                trans[s][v, bit] = new, w
    pending = [(a, b, 0) for a, b in product(states, repeat=2)]
    seen = set()
    while pending:
        a, b, count = pending.pop()
        assert count <= 3
        if a == b or (a, b, count) in seen:
            continue
        seen.add((a, b, count))
        for letter in trans[a].keys() & trans[b].keys():
            x, first = trans[a][letter]
            y, second = trans[b][letter]
            pending.append((x, y, count + (first != second)))
    assert max(count for a, b, count in seen) == 2


def test_three_disagreements_on_packed_lap():
    rows = lap(27)
    for t, answer in ((446, [0, 0, -1, 0]), (1483, [-1, 0, 0, -2])):
        block = rows[t : t + 4]
        assert [crossing(x, 19) for x in block] == [0, -2, 0, 0]
        assert [crossing(x, 20) for x in block] == answer


def test_replay_across_the_seam():
    for n in (*range(4, 14), 21, 22, 27, 28):
        rows = lap(n)
        period = len(rows)
        k = 2 * n + 5

        def triple(t, i, lap_rows=rows, size=period, limit=n):
            row = lap_rows[t % size]
            return int(i + 1 < limit and all(row[i - 1 : i + 2]))

        for width in (4,) if n % 2 else (2, 4):
            for a in range(1, n - width + 1):
                left = a + width - 1
                rights = range(left + 1, n + 1) if n < 14 else {left + 1, n}
                for r in rights:
                    for s in (period - n, (a * r + 37) % period):
                        row = rows[s % period]
                        direct = [
                            [triple(t, i) for i in (*range(a, left + 1), r)]
                            for t in range(s, s + k)
                        ]
                        reflected = [triple(-2 - s - u, a) for u in range(k + n)]
                        replay = replay_strip(
                            n,
                            sum(row[:a]),
                            row[a:r],
                            r < n and row[r] > 0,
                            triple(s - 1, a),
                            direct,
                            reflected,
                        )
                        for t, result in zip(range(s, s + k + 1), replay, strict=True):
                            actual = rows[t % period]
                            assert result == (sum(actual[:left]), actual[left:r])
