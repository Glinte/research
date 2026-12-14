"""Verify the finite charge windows and compare their clocks to complete inverse laps."""

from pathlib import Path
from runpy import run_path

from test_rank_clock_predict import adjusted, cycle

proof = run_path(str(Path(__file__).with_name("rank-duration-charges.py")))
contacts = proof["contacts"]
scan = proof["scan"]


def test_certificate():
    proof["certify"]()


def test_both_ends_against_inverse_laps():
    for n in range(2, 26):
        rows = cycle((n,) + (0,) * (n - 1))
        p = len(rows)
        expected = scan(n, p - n + 1)
        for r in range(1, n):
            m = adjusted(rows, r)
            births = [(t, x - m[t - 1]) for t, x in enumerate(m) if x != m[t - 1]]
            for i, (tau, offset, u) in enumerate(expected[r]):
                assert births[i] == (r + offset, -u)
                assert births[-1 - i] == (p - n + 1 - tau, u)
            assert len(expected[r]) == min(3, len(births))


def test_reduction():
    for n in (129, 188, 269):
        actual = scan(n, 2778)
        for r in range(1, n - 14):
            if r != 48:
                assert contacts(n, r) == actual[r]
    n = 2**4000
    assert contacts(n, 48)[0] == (435, 0, n - 50)
    assert contacts(n, n - 32) == contacts(128, 96)
