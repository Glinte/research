"""Independent choices of local rank histories at productive prefix events."""

import argparse
from collections import defaultdict
from itertools import combinations
from typing import NamedTuple

from rank_cover import contacts, step
from rank_gap_root import graph
from rank_gap_word import previous


class Choice(NamedTuple):
    start: int  # zero based
    histories: tuple


def observe(event, ticks, mode="end"):
    """Read ticks+1 rows from a chosen point inside the witness.

    Only ranks through w-ticks are kept. Their actual futures agree
    with the isolated futures even if the exterior immediately closes.
    """
    if ticks < 0 or mode not in ("start", "middle", "end"):
        raise ValueError("invalid horizon or sample")
    a, x = event
    if mode != "end":
        backward = [x]
        row = previous(x)
        while not (contacts(row) >> a & 1):
            backward.append(row)
            row = previous(row)
        x = backward[-1 if mode == "start" else len(backward)//2]
    width = max(0, len(x)-ticks)
    result = [x[:width]]
    for _ in range(ticks):
        x = step(x)
        result.append(x[:width])
    return tuple(result)


def section_distance(left, right, threshold):
    """Minimum clipped gap distance, sampling the two histories independently."""
    m = len(left)
    cost = [[0]*m for _ in range(m)]
    for j in range(1, len(left[0])):
        # Current times u,v have predecessor times u or u+1, v or v+1.
        cost = [[min(cost[s][t]+(min(threshold, left[u][j]-left[s][j-1]) !=
                                  min(threshold, right[v][j]-right[t][j-1]))
                     for s in range(u, min(m, u+2))
                     for t in range(v, min(m, v+2)))
                 for v in range(m)] for u in range(m)]
    return min(map(min, cost))


def separated(left, right, threshold, difference):
    """At every frame enough internal gaps differ after clipping."""
    def clipped(row):
        return tuple(min(threshold, y-x) for x, y in zip(row, row[1:]))

    return all(sum(i != j for i, j in zip(clipped(x), clipped(y))) >= difference
               for x, y in zip(left, right))


def find(samples, cut, block, *, border=1, threshold=2, difference=1, copies=1,
         staggered=False):
    """Largest number of disjoint blocks supporting a binary product.

    Each entry of samples is a nonempty history from one productive event
    of this fixed width and cut. Return the choices and one list of sample
    indices for each binary combination in lexicographic order.
    """
    if not samples or not (block > 2*border >= 2 and
                           min(threshold, difference, copies) >= 1):
        raise ValueError("need histories and positive feasible parameters")
    width = len(samples[0][0])
    columns = {}
    for j in range(width-block+1):
        if j < cut < j+block:
            continue
        profiles = defaultdict(dict)
        for i, history in enumerate(samples):
            local = tuple(x[j:j+block] for x in history)
            anchors = tuple(x[:border]+x[-border:] for x in local)
            table = profiles[anchors]
            table[local] = table.get(local, 0) | 1 << i
        columns[j] = tuple(table for table in profiles.values() if len(table) >= 2)

    best = ()
    winners = ()

    def extend(chosen, groups, low):
        nonlocal best, winners
        if len(chosen) > len(best):
            best, winners = chosen, groups
        need = len(best)-len(chosen)+1
        if min(g.bit_count() for g in groups) < copies << need:
            return
        for j in range(low, width-block+1):
            need = len(best)-len(chosen)+1
            if j+need*block > width:
                break
            for table in columns.get(j, ()):
                viable = [x for x, mask in table.items()
                          if all((g & mask).bit_count() >= copies for g in groups)]
                for pair in combinations(viable, 2):
                    if not separated(*pair, threshold, difference):
                        continue
                    if staggered and section_distance(*pair, threshold) < difference:
                        continue
                    split = tuple(g & table[x] for g in groups for x in pair)
                    extend(chosen+(Choice(j, pair),), split, j+block)

    extend((), ((1 << len(samples))-1,), 0)
    return best, tuple(tuple(i for i in range(len(samples)) if mask >> i & 1)
                       for mask in winners)


def scan(events, block, ticks, mode="end", **options):
    """Use one sample per distinct productive vertex, grouped by cut and width."""
    grouped = defaultdict(list)
    for event in events:
        grouped[event.cut, len(event.row)].append(event)
    result = (), None, ()
    for key, group in grouped.items():
        cut, width = key
        if len(group) < 2**(len(result[0])+1) or width-ticks < block:
            continue
        samples = [observe(e, ticks, mode) for e in group]
        choices, indices = find(samples, cut, block, **options)
        if len(choices) > len(result[0]):
            result = choices, key, tuple(tuple(group[i] for i in hits) for hits in indices)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("block", type=int)
    parser.add_argument("ticks", type=int)
    parser.add_argument("--mode", default="end", choices=("start", "middle", "end"))
    parser.add_argument("--staggered", action="store_true")
    for name, default in (("border", 1), ("threshold", 2), ("difference", 1), ("copies", 1)):
        parser.add_argument("--"+name, type=int, default=default)
    args = vars(parser.parse_args())
    vertices, _ = graph(args.pop("n"))
    blocks, label, hits = scan(vertices, **args)
    print("M", len(vertices), "blocks", len(blocks), "cut and width", label)
    print("counts", [len(h) for h in hits])
    for choice in blocks:
        print(choice)
