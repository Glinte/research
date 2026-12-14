"""Check completion image and exact-clock recovery throughout small erasures."""

from collections import defaultdict

from arithmetic_return_family import inverse_sweep
from erasure_marginal_clock import marginal
from eroding_prefix import ErasureClassifier, erase_step
from snaperz import states, sweep


def test_recovery_and_marginals():
    classifier = ErasureClassifier()
    for n in range(1, 10):
        endpoints = set()
        clocks = defaultdict(set)
        positive = 0
        for x in states(n):
            core, h = classifier.classify(x)
            if core:
                continue
            full = shortened = x
            route = []
            for t in range(h + 1):
                r = len(shortened)
                assert full[:r] == shortened
                if r < n:
                    assert full[r] > 0
                assert classifier.classify(full[:r]) == (0, h - t)
                route.append(full)
                if t < h:
                    full = sweep(full)
                    shortened = erase_step(shortened)
            assert full not in clocks[h]
            clocks[h].add(full)
            endpoints.add(full)
            positive += marginal(classifier, x) > 0
            for z in reversed(route[:-1]):
                full = inverse_sweep(full)
                assert full == z
            assert full == x
        assert positive == len(endpoints)
