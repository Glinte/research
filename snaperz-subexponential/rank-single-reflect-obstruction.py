"""One accepted column with two simple masks on independent clocks."""

from math import gcd

from gap_transfer import blocks, pieces


def check(p):
    q = p+2
    assert p >= 3 and gcd(p, q) == 1
    n = p*q
    incoming, outgoing, piles = [], [], []
    masks, pairs, timing, mass = [], [], [], []
    for i in range(-n//2+1, n//2+1):
        a = 9 if i % p == 0 else 5
        double = int(i % q == 0)
        pairs.append((a, double))
        b = h = 13-a
        u = [1]*12+[0]
        if double:
            u[(a-1)//2] = 0

        left = [-h]+[0]*a+[1]*b
        right = [0]
        incoming.extend(left)
        piles.append(0)
        masks.append((0, 0))

        x, gains, gap = h, 0, 0
        for t, bit in enumerate(u):
            piles.append(x)
            masks.append((int(t >= a), bit))
            assert x % 2 == int(t >= a or t % 2)
            right.append(1-x*(1-bit))
            if bit:
                gains += int(t < a)
                gap += 1
            else:
                assert x > 1
                timing.append((int(t >= a), gains, gap))
                mass.append((int(t < a or not double), gains, x-1))
                gains = gap = 0
            x = 1-int(t >= a)+x*bit
        assert x == 0
        assert right in pieces((h, a, b, 1), 0, 0)
        outgoing.extend(right)

    assert timing == mass[::-1]
    assert len(pairs) == n
    assert len(blocks(tuple(incoming))[1]) == n
    left, right = 8, 7
    low, high = [left], [right]
    for x, u, v in zip(piles, incoming, outgoing):
        assert right == left+x-1
        left += u
        right += v
        low.append(left)
        high.append(right)
    assert (left, right) == (8, 7) and min(low) == min(high) == 0

    # Ordinary factors. Each length-q factor spans both residue clocks.
    count = len({tuple(pairs[i:i+q]) for i in range(n-q+1)})
    assert count == n-q+1
    assert len({tuple(masks[14*i:14*(i+q)]) for i in range(count)}) == count
    print(p, q, count, max(low), max(high))


if __name__ == '__main__':
    print('p q distinct_factors max_in max_out')
    for p in (3, 5, 9, 17, 33):
        check(p)
