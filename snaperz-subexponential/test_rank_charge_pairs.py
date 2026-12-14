"""Finite checks for the all-length charge-pair criterion."""

from collections import defaultdict, deque
from itertools import permutations, product
from random import Random

from test_rank_clock_predict import adjusted, cycle


def verify_cover(word, k):
    p = len(word)
    graph = defaultdict(list)

    def window(t):
        return tuple(word[(t + i) % p] for i in range(-5 * k, 7 * k))

    for t in range(p):
        a, b = window(t), window(t + 1)
        graph[a].append((b, 1))
        graph[b].append((a, -1))

    covered = set()
    centers = 0
    for center in graph:
        if center in covered:
            continue
        centers += 1
        queue = deque([(center, 0, 0)])
        seen = {center}
        while queue:
            v, dist, offset = queue.popleft()
            covered.add(v)
            a, b = 2 * k, 10 * k
            assert v[a:b] == center[a + offset : b + offset]
            if dist < 2 * k:
                for w, step in graph[v]:
                    if w not in seen:
                        seen.add(w)
                        queue.append((w, dist + 1, offset + step))
    assert centers * k <= max(k, len(graph))


def test_cyclic_cover():
    rows = cycle((16,) + (0,) * 15)
    masses = [adjusted(rows, i) for i in (4, 9)]
    pair = [tuple(w[t] - w[t - 1] for w in masses) for t in range(len(rows))]
    random = Random(881)
    blocks = [[random.randrange(2) for _ in range(50)] for _ in range(3)]
    spliced = [x for _ in range(10) for x in random.choice(blocks)]
    for word in (pair, spliced, [0] * 40, [1, 0, 1] * 20):
        for k in (1, 2, 4, 9):
            verify_cover(word, k)


def test_separating_triples():
    # A comparison of letters reduces to their difference vector.
    for delta in product(range(-4, 5), repeat=3):
        if not any(delta):
            continue

        changed = {
            (i, j) for i, j in permutations(range(3), 2) if delta[i] + 2 * delta[j]
        }

        assert any(
            (i, j) in changed
            and (j, i) in changed
            and delta[i]
            and ((i, k) in changed or (k, i) in changed)
            for i, j, k in permutations(range(3))
        )


def lists(n, m, h, x):
    for a in range(3):
        left = h - (a + 1) * m + x if h >= 3 * m + 7 else 0
        right = h + 1 + a * m + x if h + 3 * m < n else n
        assert 0 <= left <= h < right <= n
        assert right - left <= 6 * m + 7
        sites = list(range(left - 6, left + 1)) if left else []
        if right < n:
            sites.append(right)
        assert 1 <= len(sites) <= 8
        assert 1 <= min(sites) <= max(sites) < n
        yield sites


def test_spatial_gaps():
    for n, m in [(160, 16), (173, 17), (451, 18)]:
        for h in range(n):
            base = list(lists(n, m, h, 0))
            for x in range(1, m):
                shifted = list(lists(n, m, h, x))
                assert shifted == [[i + x for i in sites] for sites in base]
            for first, second in permutations(base, 2):
                for i, j in product(first, second):
                    assert min(abs(abs(i - j) - a * m) for a in range(1, 5)) <= 7
