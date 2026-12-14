"""Label bounds from alternating mass increments of two and one."""

from math import comb

from prefix_blocks import BLOCK, FIRST


def extensions(k, spare):
    """Count tuples a_1,...,a_k >= 0 with S_i <= spare-1+floor(i/2)."""
    if k < 0 or spare < 2:
        raise ValueError("need a nonnegative extension length and at least two spare units")
    # At level i each new total j admits all old totals through j.
    counts = [1]
    for i in range(1, k+1):
        next_counts = []
        partial = 0
        for a in range(spare+i//2):
            if a < len(counts):
                partial += counts[a]
            next_counts.append(partial)
        counts = next_counts
    return sum(counts)


def labels(h, d):
    """Use as many complete blocks as the hidden width allows."""
    if type(h) is not int or type(d) is not int or h < 1 or d < 2:
        raise ValueError("need a positive wall height and at least two hidden cells")
    r = (-h) % BLOCK
    upper = h+r
    depth = min(upper-FIRST, BLOCK*((d-r-2)//(BLOCK//2)))
    if depth <= r:
        return 1
    return extensions(depth-r, d-r-depth//2)


def excursions(q):
    """The subset with k=2q, all S_i <= floor(i/2), and S_k=q."""
    return comb(3*q, q)//(2*q+1)


if __name__ == "__main__":
    for h in (192, 224, 256, 320, 640):
        d = 2+(h-FIRST)//2
        print(h, d, labels(h, d), excursions(d-2))
