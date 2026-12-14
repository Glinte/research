"""Search all gate orders and ordered binary trees for a narrow phase table."""

from functools import cache
from math import inf
from typing import NamedTuple

from phase_trees import Oracle, Result, Tree, combine


class Plan(NamedTuple):
    i: int
    j: int
    first: int
    last: int
    left: object = None
    right: object = None

    def cuts(self):
        if self.left is None:
            return ()
        return self.left.cuts() + (self.left.last,) + self.right.cuts()


def choose(n, excluded):
    """Find a profile and tree avoiding all forbidden interval endpoints."""
    @cache
    def visit(i, j, first, last):
        if (i, j, first, last) in excluded:
            return None
        if j == i+1:
            if j < n and last-first not in range(1+int(i > 0)):
                return None
            return Plan(i, j, first, last)
        for k in sorted(range(i+1, j), key=lambda k: abs(i+j-2*k)):
            lo = max(first, last-(j-k)) if j < n else first
            hi = min(k-1, first+(k-i))
            if j < n:
                hi = min(hi, last)
            for m in range(lo, hi+1):
                a = visit(i, k, first, m)
                if a is not None:
                    b = visit(k, j, m, last)
                    if b is not None:
                        return Plan(i, j, first, last, a, b)
        return None

    plan = visit(0, n, 0, 0)
    visit.cache_clear()
    return plan


def initial(plan, n):
    i, j = plan.i, plan.j
    row = ((n,) if i == 0 else (0,)) + (0,)*(j-i-1)
    if plan.left is None:
        return Tree(i, j, (row,), {row[0]: (0, 0)})
    return Tree(i, j, (row,), {(0, 0): (0, 0)}, initial(plan.left, n), initial(plan.right, n))


class TooWide(Exception):
    pass


def trial(plan, bound):
    """Return a certified diagram or four values ruling out this subtree."""
    n = plan.j
    h = plan.cuts()
    right_first = {i for i in range(1, n-1) if h[i] > h[i-1]}
    prediction = initial(plan, n)
    errors = [0]

    def train(node):
        a = b = None
        if node.left is not None:
            a = train(node.left)
            b = train(node.right)
        result = combine(oracle, t+1, bound, node.i, node.j, a, b)
        if result is None:
            raise TooWide(node[:4])
        return result

    while True:
        oracle = Oracle(prediction, right_first)
        try:
            t = oracle.error()
            if t == inf:
                p, = prediction.count()
                hits, = prediction.count(1)
                eps = hits % 2 if n > 1 else 0
                return Result(p, hits, eps, (1+eps)*p-n+1, tuple(errors), prediction)
            errors.append(t)
            prediction = train(plan)
        except TooWide as e:
            return e.args[0]
        finally:
            oracle.clear()


class Search(NamedTuple):
    plan: Plan
    result: Result
    attempts: int


def packed(n):
    if n < 1:
        raise ValueError("positive width required")
    # The first cell takes all n positive values in every profile.
    bound = n
    attempts = 0
    while True:
        excluded = set()
        while (plan := choose(n, excluded)) is not None:
            attempts += 1
            r = trial(plan, bound)
            if isinstance(r, Result):
                return Search(plan, r, attempts)
            excluded.add(r)
        bound += 1
