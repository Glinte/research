"""Sections with arbitrary endpoints in a delayed binary marker word."""

from itertools import pairwise, product

from rank_section_binary import markers


def step(queue, h, jump, first_short, weight=438):
    """Read one section, requiring a new section to begin after it."""
    future = list(queue)
    if not future[0]:
        return None
    word = []
    while weight > 0:
        z = future.pop(0)
        long = z if word else 1 - first_short
        x = h + jump * long
        weight -= x
        word.append(x)
        future.append(int(long or weight == 0))
    if weight or not future[0]:
        return None
    return tuple(word), tuple(future)


def branching_queue(h, jump, s, weight=438):
    """Find a queue with two possible next sections, or certify none."""
    if (h * s + jump) * ((h + jump - 1) // jump) > weight:
        return None
    lengths = [
        (k, (weight - k * h) // jump)
        for k in range((weight + h + jump - 1) // (h + jump), weight // h + 1)
        if (weight - k * h) % jump == 0
    ]
    for m, longs in lengths:
        r, u = divmod(m, s)
        for n, other in lengths:
            t, v = divmod(n, s)
            if n <= m or not v:
                continue
            for p in range(1, s + 1):
                points = sorted(
                    {(0, 0), (s, p), (u, longs - r * p), (v, other - t * (p - 1) + 1)}
                )
                queue = []
                for (i, a), (j, b) in pairwise(points):
                    if not 1 <= b - a <= j - i:
                        break
                    queue.extend([1] * (b - a) + [0] * (j - i - b + a))
                else:
                    return tuple(queue)
    return None


def check_small():
    for h, jump, w in ((2, 1, 21), (3, 1, 47), (3, 5, 65), (4, 2, 76)):
        for s in range(2, 10):
            exists = any(
                all(step(q, h, jump, a, w) for a in range(2))
                for q in product(range(2), repeat=s)
            )
            assert exists == bool(branching_queue(h, jump, s, w))


def check_delays(h, jump, expected):
    found = set()
    for s in range(2, 438 // h + 1):
        q = branching_queue(h, jump, s)
        if q:
            assert all(step(q, h, jump, a) for a in range(2))
            found.add(s)
    assert found == expected


def check_loops(h, jump, initial, loops):
    q = tuple(map(int, initial))
    for loop in loops:
        state = q
        words = []
        for short in map(int, loop):
            w, state = step(state, h, jump, short)
            words.append(w)
        assert state == q
        z, y = markers(words, h, jump)
        assert z + list(q) == list(q) + y


if __name__ == "__main__":
    check_small()
    check_delays(3, 1, set(range(7, 24)) | set(range(29, 49)))
    check_delays(4, 2, {3} | set(range(9, 53)))
    check_loops(3, 1, "1001001001", ["011", "1"])
    check_loops(4, 2, "1" * 13, ["0", "1000"])
    print("All local branching ranges and the four loops passed.")
