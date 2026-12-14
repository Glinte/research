"""Audit the right-hand test on native cycles and the packed lap."""

from collections import Counter

from arithmetic_return_family import inverse_sweep
from defect_front import front
from rank_mask_relay import CyclicMask, audit, measure, read
from snaperz import states
from test_rank_block_mass import lap


def test_native_cycles():
    for n in range(4, 13, 2):
        seen = set()
        for x in states(n):
            if x in seen or front(x) is not None:
                continue
            rows = [x]
            while (y := inverse_sweep(rows[-1])) != x:
                rows.append(y)
            seen.update(rows)
            for l in range(1, n-2):
                start = next((t for t, row in enumerate(rows) if not row[l]), None)
                if start is not None:
                    audit(rows[start:] + rows[:start], l)


def test_late_discharge():
    rows = lap(40)
    mask = CyclicMask(bool(x[23] and x[24]) for x in rows)
    # e is the first zero after the hits, and e+2 is the next hit.
    assert mask[10423] == mask[10424] == 0
    assert mask[10425] == mask[10426] == 1
    assert read(mask, 10417, 10421, 10425, 3) is None
    assert audit(rows, 21)["open", False] == 1
    assert measure(42) == Counter({"old": 29364, ("open", True): 31, ("open", False): 12})

def test_matching_exteriors():
    branches = []
    for block in ("1135110233001300", "1153110231020202"):
        x = (12,) + (0,)*10 + tuple(map(int, block)) + (0,)*9
        assert sum(x) == len(x) == 36 and front(x) is None
        assert all(sum(x[:j]) >= j for j in range(1, len(x)))
        rows = [x]
        for _ in range(21):
            rows.append(inverse_sweep(rows[-1]))
        mask = CyclicMask(bool(y[18] and y[19]) for y in rows)
        assert read(mask, 4, 8, 12, 3) is None
        word = "".join(format(sum(1 << i for i, j in enumerate((19, 16, 15, 14))
                                  if y[j-1] and y[j]), "x") for y in rows)
        assert word == "fd81751d91067d82312275"
        branches.append((rows[4][16], bool(rows[8][17])))
    assert branches == [(3, True), (1, False)]
