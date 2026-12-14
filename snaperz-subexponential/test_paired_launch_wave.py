"""Finite checks for the packed-prefix attachment construction."""

from itertools import pairwise
from random import Random

from paired_launch import dyck, endpoints
from paired_layers import masks, step


def inspect(word, phase, limit):
    """First joins and last endpoints, including the input at the limit."""
    schedule = masks((word.bit_length()+limit+6)//3)
    times = [limit+1]*(word.bit_count()-1)
    right = []
    for t in range(limit+1):
        ep = tuple(endpoints(word, phase))
        right.append(ep[-1])
        for j, (a, b) in enumerate(pairwise(ep)):
            if b-a <= 2:
                times[j] = min(times[j], t)
        word = step(word, schedule[phase])
        phase ^= 1
    return times, right


def test_front_through_arbitrary_extensions():
    for k in range(2, 9):
        schedule = masks(2*k)
        for tail in range(1 << k):
            word = (tail << k) | ((1 << k)-1)
            for t in range(2*k-1):
                assert word >> (k-1+t) & 1
                word = step(word, schedule[(k-1+t) % 2])


def check_tree(horizon, levels, depth, width):
    rng = Random(87)
    limit = horizon+depth*(levels+3*width)
    k = 1+(limit+1)//2
    phase = (k-1) % 2
    sides = [
        [v for j in range(1, width+1) for v in dyck(j)
         if max(inspect(v, p, horizon)[0], default=0) <= horizon]
        for p in (0, 1)
    ]
    seen = set()

    def extend(word, chain, bound):
        times, right = inspect(word, phase, limit)
        large = [(times[j], j+1) for j in range(len(times)) if times[j] > horizon]
        assert large == chain
        assert chain == sorted(chain)
        assert max(times) <= limit
        if len(chain) < depth:
            peak = max(right[:max(max(times), horizon+1)])
            for level in range(1, levels+1):
                site = peak+2+level
                tick = next(t for t, u in enumerate(right) if u+2 >= site)
                for v in sides[(phase-site) % 2]:
                    extend(word | (v << site), [*chain, (tick, word.bit_count())],
                           bound-levels+level)
            return
        assert max(times) <= bound
        assert word.bit_length() <= k+bound
        assert word not in seen
        seen.add(word)

        # Embed between unrelated tails. Fill the suffix guard from
        # right to left, sometimes taking every third bit at equality.
        start = 3*limit+11
        left = rng.getrandbits(7)
        count = 0
        for size in range(1, 3*limit+4):
            if 3*(count+1) <= size and (len(seen) % 2 or rng.randrange(2)):
                left |= 1 << (start-1-size)
                count += 1
        tail = 1 | rng.getrandbits(7)
        ambient = left | (word << start) | (tail << (start+k+bound+3))
        exterior, _ = inspect(ambient, (phase+start) % 2, limit)
        first = left.bit_count()
        last = first+word.bit_count()-1
        assert exterior[first:last] == times
        assert min(exterior[first-1], exterior[last]) > max(times)

    extend((1 << k)-1, [], limit)
    assert len(seen) >= levels**depth


def test_attachment_trees():
    check_tree(0, 3, 3, 1)
    check_tree(0, 2, 2, 2)
    check_tree(4, 2, 2, 3)
    check_tree(10, 4, 1, 3)


def test_packed_occurrences():
    # H=0, K=2, d=r=1 gives k=4. Both choices occur on one input.
    m = 25
    root = word = (1 << m)-1
    phase = 0
    schedule = masks(m)
    for _ in range(47767):
        word = step(word, schedule[phase])
        phase ^= 1
        assert (word, phase) != (root, 0)
    for level, site, first in [(1, 24, 8), (2, 46, 16)]:
        assert (phase-site) % 2 == 1
        assert (word % (1 << site)).bit_count() == first
        head = 6+level
        assert (word >> site) % (1 << (head+1)) == 15+(1 << head)
        times, _ = inspect(word, phase, level)
        assert times[first:first+4] == [0, 0, 0, level]
        assert min(times[first-1], times[first+4]) > level
