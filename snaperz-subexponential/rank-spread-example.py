"""Verify the three-level collision cover tree of rank-spread-period.md."""

from itertools import islice, pairwise

from rank_cover import contacts
from rank_window_arcs import packed


def collisions(row):
    occupied = set(row)
    return tuple(int(j-1 in occupied)+2*int(j+1 in occupied) if j in occupied else 0
                 for j in range(len(row)))


def fresh(rows, site, k, start):
    """Test candidates at one site against every earlier occurrence on any site."""
    words = list(map(bytes, zip(*map(collisions, rows))))
    candidates = {}
    for t in range(len(rows)-k, start-1, -1):
        block = words[site][t:t+k]
        if len(set(block)) > 1:
            candidates[block] = t
    for j, word in enumerate(words):
        for t in range(len(rows)-k+1):
            block = word[t:t+k]
            if block in candidates and (t, j) < (candidates[block], site):
                del candidates[block]
    return set(candidates.values())


def witness():
    n, d, site, k = 37, 4, 20, 32
    root = 85000, 105000, 122900
    branches = [(90100, 92600, 95000, 98800, 102800),
                (109800, 112900, 116900, 120500, 122900)]
    start, _, stop = root
    rows = list(islice(packed(n), stop))
    marked = fresh(rows, site, k, start)
    assert len(marked) == 12721 >= 4**d*k and stop-start >= 8**d
    assert len(set(rows[start:stop])) == stop-start

    def label(low, high, width, span):
        count = sum(low <= t <= high-k for t in marked)
        assert count*2**d >= len(marked) and (high-low)*2**d >= stop-start
        assert span > site and max(n-width, n-span) <= d
        hits = 0
        used = set()
        for row in rows[low:high]:
            hits |= contacts(row)
            used.update(row[:width])
        assert hits & ((1 << (width+1))-1) == (1 << width)-2
        assert used == set(range(span))
        return (high-low).bit_length(), count.bit_length(), count

    for a, b in pairwise(root):
        print(a, b, label(a, b, n, n)[2])
    prefixes = set()
    for (low, high), branch in zip(pairwise(root), branches):
        assert low <= branch[0] and branch[-1] <= high
        suffix = []
        for row in rows[branch[0]:branch[-1]]:
            assert row[:34] not in prefixes
            prefixes.add(row[:34])
            suffix.append(row[34:])
        assert len(set(suffix[:5])) == 5 and suffix[5:] == suffix[:-5]
        assert all(t % 5 == 0 for t in branch)

    for step in (4, 2, 1):
        labels = [label(a, b, 34, 33) for v in branches for a, b in pairwise(v[::step])]
        assert len({item[:2] for item in labels}) == 1
        print(step, *[item[2] for item in labels])


if __name__ == "__main__":
    witness()
