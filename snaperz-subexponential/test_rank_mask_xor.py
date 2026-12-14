"""Recover an unpaired mask from three or five parity readings."""

from itertools import pairwise, product
from random import Random

from test_rank_block_mass import lap


def recover(rows, start, k, a, b, i, z, direction):
    n, p = len(rows[0]), len(rows)

    def mask(s, t):
        x = rows[t % p]
        return bool(x[s - 1] and x[s])

    def parity(u, v, t):
        return mask(u, t) ^ mask(v, direction * t)

    def update(x, collision):
        interior = [pile * (not right) - bool(pile) for pile, right in pairwise(x)]
        tail = x[-1] * (not collision) - bool(x[-1])
        flows = [0, *interior, tail]
        return [v + flows[j] - flows[j + 1] for j, v in enumerate(x)]

    def prefix_oracle(t):
        return rows[t % p][:b]

    def known(x):
        return bool(x[a - 1] and x[a])

    if direction == -1:
        # Reverse the two short parities to get the missing head bits.
        x = prefix_oracle(-start - n + 1)
        initial = {}
        for t in reversed(range(start, start + n)):
            initial[t] = known(x)
            far = initial[t] ^ parity(z, a, t) ^ parity(z, b, t)
            x = update(x, far)
            assert tuple(x) == prefix_oracle(-t + 1)

    prefix = prefix_oracle(start)
    mass = []
    for d in range(k):
        t = start + d
        mass.append(sum(prefix[:a]))
        if direction == 1:
            inner = known(prefix)
        elif d < n:
            inner = initial[t]
        else:

            def retimed(j):
                return sum(mass[j - n + h] >= h for h in range(1, n + 1))

            inner = retimed(d - 1) == retimed(d) + 1
        assert inner == mask(a, direction * t)
        far = inner ^ parity(b, a, t)
        prefix = update(prefix, far)
        assert tuple(prefix) == prefix_oracle(t + 1)
        assert parity(i, a, t) ^ inner == mask(i, t)
        assert parity(i, a, t) ^ parity(i, b, t) == inner ^ mask(b, direction * t)


def test_bootstrap():
    rng = Random(197)
    for n in (10, 16, 21, 22):
        rows = lap(n)
        for _ in range(12):
            i, z, s, t = rng.sample(range(1, n), 4)
            start = rng.randrange(len(rows))
            for direction in (1, -1):
                recover(rows, start, 6 * n + 1, min(s, t), max(s, t), i, z, direction)


def test_neighborhoods():
    # 0..2 are the left triple, 3 the spare left edge, 4 the right.
    for sign, has_right in product((1, -1), (False, True)):
        vertices = range(4 + has_right)
        for same_edge in product((0, 1), repeat=len(vertices)):
            for center, own in enumerate(same_edge):
                directions = {(center, 1)}
                others = {3} if center < 3 else {0, 1, 2}
                if has_right and center != 4:
                    others.add(4)
                if center == 4:
                    others.add(3)
                directions.update((v, sign) for v in others)
                if own:
                    directions.add((center, -1))
                else:
                    directions.add((3 if center < 3 else 0, -sign))

                def both(v, seen=directions):
                    return (v, 1) in seen and (v, -1) in seen

                forward = any(
                    both(v)
                    and (not has_right or (4, sign) in directions or center == 4)
                    for v in range(4)
                )
                backward = both(4) and all((v, sign) in directions for v in range(3))
                assert forward or backward
