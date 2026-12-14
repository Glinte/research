"""Finite checks for the pair-sum counterexample in rank-sum-words.md."""

from itertools import combinations


def words(n, p, arity, binary):
    q = p + 1
    columns = [[] for _ in range(n)]
    for v in sorted(range(n), key=lambda i: i % 2):
        for t in range(4 * p * q):
            a = int(t % (2 * p) == 0)
            b = int(t % (2 * q) == 1)
            for i, column in enumerate(columns):
                if binary:
                    value = a + b if i == v else 1 - a
                elif i == v:
                    value = (arity - 1) * (a - 1) + b
                else:
                    value = int(i % 2 == v % 2) - a
                column.append(value)
    return list(map(tuple, columns))


def check_ratio(word, bound):
    """Refine the classes of cyclic starts until no class splits."""
    labels = [0] * len(word)
    count = 1
    for k in range(1, len(word) + 1):
        ids = {}
        letters = word[k - 1 :] + word[: k - 1]
        labels = [
            ids.setdefault(key, len(ids)) for key in zip(labels, letters, strict=True)
        ]
        assert len(ids) <= bound * k
        if len(ids) == count:
            return
        count = len(ids)


def check_phase_pairs(word, v, n, p):
    q = p + 1
    rank = sorted(range(n), key=lambda i: i % 2).index(v)
    offset = rank * 4 * p * q
    assert (
        len({word[t : t + 2 * q] for t in range(offset, offset + 2 * p * q, 2)})
        == p * q
    )


def check(n, p, arity, binary):
    columns = words(n, p, arity, binary)
    if not binary:
        for tick in zip(*columns, strict=True):
            assert len({i % 2 for i, value in enumerate(tick) if value}) <= 1

    sums = {}
    for sites in combinations(range(n), arity):
        value = tuple(map(sum, zip(*(columns[i] for i in sites), strict=True)))
        check_ratio(value, 2 * arity + 10)
        sums[frozenset(sites)] = value
    for s, t in combinations(sums, 2):
        pair = tuple(zip(sums[s], sums[t], strict=True))
        check_phase_pairs(pair, min(s ^ t), n, p)

    for i, word in enumerate(columns):
        check_phase_pairs(word, i, n, p)
        for j in range(i):
            difference = tuple(a - b for a, b in zip(word, columns[j], strict=True))
            check_phase_pairs(difference, i, n, p)
        if not binary:
            total = 0
            for value in word:
                for letter in (value, 0, -value, 0):
                    total += letter
                    assert abs(total) <= arity - 1
            assert total == 0


if __name__ == "__main__":
    check(6, 4, 2, True)
    for size in (2, 3, 4):
        check(6, 4, size, False)
    print("All cyclic sum bounds and aligned phase counts passed.")
