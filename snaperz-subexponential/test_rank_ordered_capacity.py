"""Cross-check the stopped record using literal output contacts."""

from collections import Counter

from carry_return_activation import positions
from defect_front import front
from rank_ordered_capacity import decode, encode
from snaperz import states, sweep
from test_rank_block_mass import lap


def check(row, bands, limit, hits):
    outputs = []
    x = row
    for _ in range(limit):
        x = sweep(x)
        outputs.append(positions(x))
    for a, j in bands:
        target = j-1
        finish = None
        for t, y in enumerate(outputs, 1):
            if y[target] - y[target-1] <= 1:
                target -= 1
                if target < a:
                    finish = t
                    break
        for paired in range(1 + int(front(row) is None)):
            if finish is None:
                assert encode(row, a, j, limit, paired=paired) is None
                continue
            assert encode(row, a, j, finish-1, paired=paired) is None
            code = encode(row, a, j, finish, paired=paired)
            assert decode(code) == row
            d = len(code.suffix)
            assert len(code.runs) - 1 <= d
            assert len(code.residual) <= sum(code.residual) < a
            assert sum(code.suffix) <= d
            hits[paired, len(code.runs) > 1] += 1
            if paired:
                for run in code.runs:
                    hits["pair"] += len(run.gaps)
                    hits["trim"] += len(run.left + run.right)
                    hits["wait"] += run.waits


def test_all_bands():
    hits = Counter()
    for n in range(2, 9):
        bands = [(a, j) for j in range(2, n+1) for a in range(1, j)]
        for row in states(n):
            check(row, bands, 2*n, hits)
    for paired in (0, 1):
        for push in (False, True):
            assert hits[paired, push]
    assert hits["pair"] and hits["trim"] and hits["wait"]


def test_root_cycles():
    hits = Counter()
    for n in range(4, 21):
        for row in lap(n):
            check(row, [(1, n), (2, n-1)], 3*n, hits)
