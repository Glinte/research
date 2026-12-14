"""Prediction of ordered parent suffixes on the productive event graph."""

import argparse
from collections import defaultdict
from math import comb
from typing import NamedTuple

from rank_gap_root import graph


class Stats(NamedTuple):
    paths: int
    misses: int
    worst: int


def suffix(parent):
    """Mark the end of the parent row, keeping the sites in sorted order."""
    return tuple(2*x+int(i == len(parent.row))
                 for i, x in enumerate(parent.row[parent.cut:], parent.cut+1))


class Trie:
    """One local prediction problem, weighted by continuations to the target."""

    def __init__(self, parents, weights):
        self.end = {}
        self.default = {}
        counts = defaultdict(dict)
        for parent in parents:
            codes = suffix(parent)
            assert codes not in self.end
            self.end[codes] = parent
            for i, x in enumerate(codes):
                options = counts[codes[:i]]
                options[x] = options.get(x, 0)+weights[parent]
        for prefix, options in counts.items():
            self.default[prefix] = max(options, key=options.get)

    def errors(self, parent):
        codes = suffix(parent)
        return tuple((parent.cut+i+1, x) for i, x in enumerate(codes)
                     if self.default[codes[:i]] != x)

    def recover(self, width, supplied):
        word = ()
        while word not in self.end:
            word += (supplied.get(width+len(word)+1, self.default[word]),)
        return self.end[word]


class Predictor:
    """Use one top vertex, or all sinks for the packed period."""

    def __init__(self, children, top=None):
        self.children = children
        width = max(len(x.row) for x in children)
        self.tops = (top,) if top is not None else tuple(
            x for x in children if len(x.row) == width)
        self.parents = defaultdict(list)
        self.weight = {x: 1 for x in self.tops}
        by_width = sorted(children, key=lambda x: len(x.row))
        for v in reversed(by_width):
            if v in self.weight:
                for x in children[v]:
                    self.parents[x].append(v)
                    self.weight[x] = self.weight.get(x, 0)+self.weight[v]
        self.starts = [x for x in self.weight if x.cut == 1]

    def trie(self, v):
        return Trie(self.parents[v], self.weight)

    def encode(self, path):
        return tuple(e for x, v in zip(path, path[1:]) for e in self.trie(x).errors(v))

    def decode(self, start, errors):
        supplied = dict(errors)
        path = [start]
        while self.parents[path[-1]]:
            x = path[-1]
            path.append(self.trie(x).recover(len(x.row), supplied))
        return tuple(path)

    def statistics(self):
        # Process one trie at a time. No expansion of paths is needed.
        total = 0
        down = {}
        for v in sorted(self.weight, key=lambda x: len(x.row)):
            down[v] = sum(down[x] for x in self.children[v]) or 1
        greatest = {}
        for x in sorted(self.weight, key=lambda x: -len(x.row)):
            greatest[x] = 0
            trie = self.trie(x)
            for v in self.parents[x]:
                cost = len(trie.errors(v))
                greatest[x] = max(greatest[x], cost+greatest[v])
                total += down[x]*self.weight[v]*cost
        worst = max(greatest[x] for x in self.starts)
        return Stats(sum(self.weight[x] for x in self.starts), total, worst)


def codes(n, misses):
    """Number of possible lists at the given length by two sorted lists."""
    return (1 << misses)*comb(n, misses)*comb(n+misses-1, misses)


def peak(n):
    """Measure all paths to one vertex attaining the hidden-piece maximum."""
    from rank_gap_tapes import scanned

    layout, groups = scanned(n)
    if not groups:
        return None
    h, v = max((sum(1 for _ in part.rows(layout.span[x])), x)
               for x, pieces in groups.items() for part in pieces)
    model = Predictor(layout.children, v)
    total, errors, worst = model.statistics()
    return h, v.cut, len(v.row), total, len(model.starts), errors/total, worst


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--peak", action="store_true")
    args = parser.parse_args()
    print("n H cut width paths starts mean worst" if args.peak else
          "n period M starts misses mean worst")
    for n in args.width:
        if args.peak:
            data = peak(n)
            if data:
                print(n, *data[:-2], f"{data[-2]:.4f}", data[-1], flush=True)
            continue
        children, _ = graph(n)
        model = Predictor(children)
        p, total, worst = model.statistics()
        print(n, p, len(children), len(model.starts), total, f"{total/p:.4f}",
              worst, flush=True)
