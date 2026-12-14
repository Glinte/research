"""Choose a cut for left and right factor bounds on a literal packed lap."""

from typing import NamedTuple

from pruned_forest import positions
from rank_follower import cut, free_bits, tagged
from rank_fringes import exceptions, plateaus


class Cost(NamedTuple):
    omitted: int
    symbols: int


ZERO = Cost(0, 0)


def edge(paths, i, radius):
    """Costs from cut i+1 to i, and from i to i+1, in that order."""
    n = len(paths)
    if not 1 <= i < n or radius < 1:
        raise ValueError("need a cut between ranks and a positive radius")
    y, split = cut(paths, i+1)
    x = paths[i]
    left = right = ZERO
    if i > 1:
        omit = exceptions(x, y, split, radius)
        words = {x[s+1:e].tobytes(): e-s-1
                 for s, e in plateaus(y) if e-s-1 > radius}
        left = Cost(len(omit), sum(words.values()))
    if i+1 < n and (n % 2 or (i+1) % 2):
        _, j = tagged(paths, i+1)
        bits = free_bits(y, j, split)
        omit = exceptions(bits, y, j, radius)
        words = {bytes(bits[s+1:e]): e-s-1
                 for s, e in plateaus(y) if not j[s+1] and e-s-1 > radius}
        right = Cost(len(omit), sum(words.values()))
    return left, right


def anchors(costs):
    """Matching endpoints and pooled literal sizes for each single anchor."""
    for j in range(len(costs)+1):
        chosen = [left if i < j else right for i, (left, right) in enumerate(costs)]
        yield sum(c.omitted for c in chosen), max((c.symbols for c in chosen), default=0), j+1


def census(paths, radius):
    n = len(paths)
    costs = [edge(paths, i, radius) for i in range(1, n)]
    table = list(anchors(costs))
    return len(paths[1])-1, table[-1][0], table[0][0], *min(table)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--multiple", type=int, default=1)
    args = parser.parse_args()
    print("n p all_left all_right selected sizes anchor")
    for n in args.width:
        print(n, *census(positions(n), args.multiple*n), flush=True)
