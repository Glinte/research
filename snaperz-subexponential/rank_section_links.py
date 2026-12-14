"""Verify the second gap-state table for pairs of opposite doubles."""

from rank_birth_positive import episodes
from test_rank_block_mass import lap


def links(rows, i):
    def state(t, j):
        x = rows[t]
        return 2 if x[j + 1] else int(x[j + 2] > 0)

    chain = []
    previous = -2
    for t, e, h, b in episodes(rows, i):
        if t != previous + 1 or e - t - b != 3:
            chain = []
        previous = e
        if e - t - b != 3:
            continue
        entry = (t, e, h, b)
        if state(t, i) == 1:  # Q
            if not chain:
                continue
            p = chain[-1]
            assert state(p[1] + 1, i) == 1
            assert not rows[p[1] - 1][i + 2] and not rows[e - 1][i + 2]
            assert rows[p[1]][i + 2] == p[2]
            assert e - 1 - p[1] == b + 3
            if len(chain) > 1:
                length = len(chain) - 2
                first, last = chain[1][2], p[3]
                c = state(chain[1][1] - 1, i + 2)
                assert c == state(p[1] - 1, i + 2)
                assert (first == 2) == (last == 2)
                if first == 2:
                    assert length <= 2 and (c < 2) == (length == 1)
                elif c < 2:
                    assert c == int(length > 1)
                    if length == 1:
                        assert (first > 4) == (last > 4)
                    elif length == 2:
                        assert first == last == 4
                    else:
                        assert length == 3 and min(first, last) > 4
                yield length, first > 2, c
            chain = [p, entry]
        elif chain or state(e + 1, i) == 1:
            chain.append(entry)


if __name__ == "__main__":
    seen = set()
    for n in range(6, 39, 2):
        data = lap(n)
        for site in range(1, n - 4):
            seen.update(links(data, site))
    assert {
        (1, False, 0),
        (1, False, 1),
        (2, False, 2),
        (1, True, 0),
        (1, True, 2),
        (2, True, 1),
    } <= seen
    print("Opposite double comparisons passed through width 38.")
