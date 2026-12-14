"""Check the two-sample witness in rank-spread-visit.md on the literal lap."""

from itertools import accumulate, product

from snaperz import sweep

N = 35
DELAY = 24000
STARTS = (
    ((23027, 45067), (45571, 50619), (24067, 39603), (22995, 23307)),
    ((129507, 138411), (125099, 156891), (124819, 131619), (129787, 154091)),
)


def lap():
    root = (N,) + (0,) * (N-1)
    rows = [root]
    while True:
        rows.append(sweep(rows[-1]))
        if rows[-1] == root:
            return rows


def collision_words(rows):
    for i in range(N):
        yield bytes((int(i > 0 and x[i-1] > 0) + 2 * int(i+1 < N and x[i+1] > 0))
                    if x[i] else 0 for x in rows[1:])


def rounds(rows, t):
    """Earliest two disjoint round ends with 100 steps trimmed each side."""
    begin = t + 100
    for _ in range(2):
        cut = 1
        sites = set()
        for v in range(begin+1, t + DELAY - 99):
            x = rows[v]
            sites.update(i for i, a in enumerate(x) if a)
            delta = [a-b for a, b in zip(accumulate(rows[v-1]), accumulate(x))]
            if cut > 0 and delta[cut-1] > 0:
                cut = cut+1 if cut < N-1 else 1-N
            elif cut < 0 and delta[-cut-1] < 0:
                cut += 1
            if cut == 0 and len(sites) == N:
                # Covering every site in the full row covers every rank cut.
                yield v
                begin = v+1
                break
        else:
            raise AssertionError("incomplete round")


def check():
    rows = lap()
    assert len(rows) == 201662
    words = list(collision_words(rows))
    count = 0
    for side, sample in enumerate(STARTS):
        for (a, b), times in zip(product(range(2), repeat=2), sample, strict=True):
            for t in times:
                assert t % 8 == 3
                assert (t > 100830) == (t+DELAY > 100830) == bool(side)
                x, y = rows[t], rows[t+DELAY]
                assert x[:2]+x[-2:] == (3, 1, 0, 0)
                assert y[:2]+y[-2:] == (2, 1, 0, 0)
                assert (x[8], y[12]) == (a, b)
                word = words[-1][t-1:t+DELAY]
                assert len(word) == DELAY + 1 and len(set(word)) > 1
                for j, text in enumerate(words):
                    start = text.find(word)
                    if j == N-1:
                        assert start == t-1
                    else:
                        assert start == -1 or start > t-1
                assert len(list(rounds(rows, t))) == 2
                count += 1
    print(count, "fresh samples, delay", DELAY)


if __name__ == "__main__":
    check()
