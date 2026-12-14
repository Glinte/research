"""Sample a single support observation on disjoint pairs of time blocks."""

import argparse
from collections import defaultdict
from itertools import islice

from rank_cover import contacts
from rank_gap_escape import mirror
from rank_window_arcs import packed


def sample(rows, block, offset=0):
    """Yield the first-component rows for whole aligned pairs, in order."""
    if block < 1:
        raise ValueError("positive block length required")
    size = 2*block
    it = islice(rows, (-offset) % size, None)
    while True:
        group = tuple(islice(it, size))
        if len(group) < size:
            return
        seen = 0
        for row in group:
            seen |= contacts(row)
        b = ((seen+2) & ~seen).bit_length()-1
        if b >= 2:
            yield tuple(row[:b] for row in group)


def factors(word, k):
    return {word[t:t+k] for t in range(len(word)-k+1)}


def select(words, k, allowance):
    """Keep actual examples until every word has at most k*allowance new factors."""
    if k < 1 or allowance < 0:
        raise ValueError("invalid factor length or allowance")
    covered = set()
    for word in words:
        new = factors(word, k)-covered
        if len(new) > k*allowance:
            covered.update(new)
            yield word


def census(rows, block, site, k, allowance):
    groups = defaultdict(dict)
    samples = distinct = high = 0
    for part in sample(rows, block):
        b = len(part[0])
        if b <= site:
            continue
        samples += 1
        word = bytes(mirror(r)[site] for r in part)
        if word not in groups[b]:
            groups[b][word] = None
            distinct += 1
            high += len(factors(word, k)) > k*allowance
    sizes = [sum(1 for _ in select(words, k, allowance)) for words in groups.values()]
    return samples, distinct, high, sum(sizes), max(sizes, default=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("block", type=int)
    parser.add_argument("site", type=int)
    parser.add_argument("length", type=int)
    parser.add_argument("allowance", type=int)
    parser.add_argument("widths", nargs="+", type=int)
    args = parser.parse_args()
    print("n pairs distinct high selected worst_width_count")
    for n in args.widths:
        print(n, *census(packed(n), args.block, args.site, args.length, args.allowance),
              flush=True)
