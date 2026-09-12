from itertools import product
from random import Random

import pytest

from guard_index import GuardIndex


@pytest.mark.parametrize("n", (1, 2, 3, 4))
def test_index_matches_latest_box_by_exhaustive_query(n):
    rng = Random(43 + n)
    index, boxes = GuardIndex(n), []
    for node in range(50):
        bounds = [sorted((rng.randrange(n + 1), rng.randrange(n + 1)))
                  for _ in range(n)]
        lower, upper = tuple(a for a, _ in bounds), tuple(b for _, b in bounds)
        boxes.append((lower, upper))
        index.add(node, lower, upper)
        if node in (0, 1, 2, 3, 7, 15, 31, 49):
            for state in product(range(n + 1), repeat=n):
                expected = next((j for j in reversed(range(len(boxes)))
                                 if all(lo <= v <= hi for v, lo, hi in
                                        zip(state, boxes[j][0], boxes[j][1]))), None)
                assert index.find(state) == expected


def test_wildcards_endpoints_empty_index_and_recency():
    index = GuardIndex(3)
    assert index.find((0, 0, 0)) is None
    index.add(10, (0, 0, 0), (3, 3, 3))
    index.add(20, (0, 1, 3), (0, 2, 3))
    assert index.find((0, 1, 3)) == 20
    assert index.find((0, 2, 3)) == 20
    assert index.find((0, 0, 3)) == 10
    assert index.find((3, 3, 3)) == 10
    assert index.stats()["boxes"] == 2
    assert index.stats()["posting_bits"] > 0


def test_invalid_boxes_and_queries_are_rejected_before_insertion():
    index = GuardIndex(2)
    for lower, upper in (((1, 0), (0, 2)), ((0,), (2,)), ((0, 0), (2, 3)),
                         ((False, 0), (2, 2))):
        with pytest.raises(ValueError):
            index.add(0, lower, upper)
    assert index.nodes == []
    for state in ((0,), (-1, 0), (0, 3), (True, 0)):
        with pytest.raises(ValueError):
            index.find(state)
