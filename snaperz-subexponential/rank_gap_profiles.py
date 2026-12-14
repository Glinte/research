"""Uniform branching levels in the forest of first marked contacts."""

import argparse
from collections import Counter
from math import prod
from typing import NamedTuple

from rank_gap_forest import Forest


class Label(NamedTuple):
    left: int
    cut: int
    right: int
    site: int
    scale: int


def band(profile):
    """Integer d allowed by the local test, or the empty range."""
    top = profile[0][0]
    bottom = profile[-1][0]
    if not top.cut or top.left != bottom.left:
        return range(0)
    drop = top.right-bottom.right+top.scale-bottom.scale
    return range(drop+1, 1+bottom.scale//2)


def leaves(profile):
    """Profiles run from top to bottom. Only the terminal arity is zero."""
    return prod(m for label, m in profile[:-1])


class Profiles:
    """Represent all allowed choices of uniform branching levels.

    An omitted vertex passes to one child. A selected vertex forks into
    at least two children, or stops with a terminal label. The artificial
    root can only fork or pass through.
    """

    def __init__(self, forest, minimum=1):
        if type(minimum) is not int or minimum < 1:
            raise ValueError("use a positive lower bound on witness length")
        self.forest = forest
        n = forest.n
        self.labels = {None: Label(0, 0, n, 0, 2*n)}
        self.at = {}
        order = sorted(forest.span, key=lambda v: len(v.row))
        for v in order + [None]:
            options = set()
            if v is not None:
                t, a, site = forest.first[v]
                scale = forest.span[v].bit_length()-1
                self.labels[v] = Label(a, a+v.cut, a+len(v.row), site, scale)
                if forest.span[v] >= minimum:
                    options.add(((self.labels[v], 0),))
            counts = Counter(p for link in forest.children[v] for p in self.at[link.event])
            for p, count in counts.items():
                options.add(p)
                for m in range(2, count+1):
                    options.add(((self.labels[v], m),)+p)
            self.at[v] = options
        self.all = self.at[None]

    def realize(self, profile):
        """One sequence of actual branching marks per terminal, in time order."""
        if profile not in self.all:
            raise ValueError("profile is absent")

        def visit(v, p, path):
            label, m = p[0]
            match = self.labels[v] == label
            if match:
                path += (v,)
                if not m:
                    yield path
                    return
                p = p[1:]
            count = m if match else 1
            for link in reversed(self.forest.children[v]):
                if p in self.at[link.event]:
                    yield from visit(link.event, p, path)
                    count -= 1
                    if not count:
                        return
            raise AssertionError("not enough realizations")

        yield from sorted(visit(None, profile, ()), key=lambda p: self.forest.first[p[-1]][0])

    def common(self):
        """Most immediate children at one parent with a common label."""
        return max((max(Counter(self.labels[e.event] for e in group).values())
                    for group in self.forest.children.values() if group), default=0)

    def local(self, depth):
        """Largest rounded terminal span of a local binary tree at fixed depth."""
        if type(depth) is not int or depth < 1:
            raise ValueError("use a positive branching depth")
        return max((1 << p[-1][0].scale for p in self.all
                    if len(p) == depth+1 and band(p)), default=1)

    def best(self):
        return max(self.all, key=lambda p: (leaves(p), len(p), p), default=())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--minimum", type=int, default=1)
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--bands", action="store_true")
    parser.add_argument("--prefix", action="store_true")
    args = parser.parse_args()
    print("n p types eligible largest_fork levels product interior_product")
    for n in args.width:
        forest = Forest(n, prefix=args.prefix)
        profiles = Profiles(forest, args.minimum)
        best = profiles.best()
        inner = max((leaves(p) for p in profiles.all if p[0][0].cut), default=0)
        print(n, forest.period, len(forest.span), len(profiles.all),
              max((m for p in profiles.all for _, m in p), default=0),
              max((len(p)-1 for p in profiles.all), default=0),
              leaves(best) if best else 0, inner, flush=True)
        if args.bands:
            maxima = {}
            for p in profiles.all:
                if len(p) > 1:
                    for d in band(p):
                        maxima[d] = max(maxima.get(d, 1), leaves(p))
            print("B_d above one", sorted(maxima.items()), flush=True)
            print("G T_1 T_2", profiles.common(), profiles.local(1), profiles.local(2),
                  flush=True)
        if args.show:
            for label, count in best:
                print(count, label)
