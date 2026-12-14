"""Audit path records, clocks and the exact lifetime of a decoding error."""

from arithmetic_return_family import inverse_sweep
from defect_front import front
from rank_mask_transport import excess_ages, record, recover
from rank_strip_entropy import advance, collisions
from snaperz import states
from test_rank_block_mass import lap


def check(row, steps):
    x = row
    paths = {i: i for i, size in enumerate(row) if size}
    estimate = (0,)*len(row)
    ages = [0 if a > 1 else -1 for a in row]
    for t in range(1, steps+1):
        estimate = advance(estimate, collisions(x))
        ages = excess_ages(x, ages)
        paths = {i: j+int(not x[j+1]) for i, j in paths.items()
                 if j+1 < len(x) and (x[j+1] or x[j] > 1)}
        x = inverse_sweep(x)
        assert [a >= t for a in ages] == [e < a-1 for a, e in zip(x, estimate)]
        assert len(set(paths.values())) == len(paths)
        for i, j in paths.items():
            assert t == j-i+sum(x[:j+1])-sum(row[:i+1])
    for i, size in enumerate(row):
        if not size:
            continue
        for paired in range(1+int(front(row) is None)):
            code = record(row, i, steps, paired)
            assert (code is not None) == (i in paths)
            if code:
                j = paths[i]
                assert len(code.runs)-1 == sum(x[:j])-j-sum(row[:i])+i
                assert len(row)-len(code.prefix)-len(code.suffix) == j-i
                assert recover(code) == (row, x)


def test_all_rows():
    for n in range(2, 9):
        for row in states(n):
            for steps in (1, 3, n):
                check(row, steps)


def test_long_paths():
    for n in range(4, 33, 2):
        rows = lap(n)
        for row in rows[::max(1, len(rows)//50)]:
            check(row, n//2)
            check(row, 2*n)
    for n in range(4, 64):
        row = (2,) + (1,)*(n-2) + (0,)
        check(row, 2*n-4)
        assert record(row, 0, 2*n-4) is not None


def test_certificates():
    from rank_mask_transport import certify, witness

    outcomes = set()
    for n in range(2, 9):
        for row in states(n):
            x = row
            masks = [collisions(x)]
            for t in range(1, 2*n+3):
                y = inverse_sweep(x)
                masks.append(collisions(y))
                if t >= 2:
                    for i in range(n):
                        flag = witness(*masks[-3:], i)
                        assert int(flag) <= x[i] <= 1 + flag*n
                        value = certify(masks, i)
                        outcomes.add(value)
                        if value is not None:
                            assert value == max(y[i]-1, 0)
                        elif t >= 2*n+1:
                            raise AssertionError("an uncertified history is too long")
                x = y
    assert {None, 0, 1, 2} <= outcomes
