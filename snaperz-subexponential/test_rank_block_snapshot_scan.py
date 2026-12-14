"""Compare interval snapshot scores with literal cyclic factor sets."""

import math
import shutil
import subprocess
from fractions import Fraction
from itertools import pairwise
from pathlib import Path

import pytest

from test_rank_block_mass import lap


def samples(rows, bound):
    # Locate visits from the sixteen sites, independently of the head marker.
    visits = [t for t, row in enumerate(rows) if not any(row[1:17])]
    visits.append(len(rows))
    for start, end in pairwise(visits):
        for t in range(start, end, bound):
            yield rows[t], min(bound, end - t)


def peak(word):
    doubled = word * 2
    size = len(word)
    d, k = 0, 1
    for length in range(1, size + 1):
        if size * k <= d * length:
            break
        count = len({doubled[t : t + length] for t in range(size)})
        if count * k > d * length:
            d, k = count, length
    return d, k


@pytest.fixture(scope="module")
def scanner(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++17 compiler required")
    exe = tmp_path_factory.mktemp("snapshots") / "scan"
    source = Path(__file__).with_name("rank_block_snapshots.cpp")
    subprocess.run(["g++", "-std=c++17", "-O3", source, "-o", exe], check=True)
    return exe


@pytest.mark.parametrize(
    "n,bounds",
    [
        (17, (1, 200, 467, 932)),
        (18, (4, 117, 234, 467, 469)),
        (19, (13, 468, 932)),
        (23, (111, 470, 932)),
        (27, (126, 234, 467, 932)),
        (29, (468, 932)),
    ],
)
def test_snapshot_scores(scanner, n, bounds):
    rows = lap(n)
    for bound in bounds:
        lines = subprocess.check_output(
            [scanner, str(n), str(bound)], text=True
        ).splitlines()
        shots = list(samples(rows, bound))
        expected = []
        for left in range(n):
            for right in range(left + 1, n + 1):
                if (left, right) == (0, n):
                    continue
                word = tuple((gap, sum(row[left:right])) for row, gap in shots)
                expected.append((left, right, *peak(word)))
        assert [tuple(map(int, line.split())) for line in lines[:-1]] == expected

        summary = lines[-1].split()
        assert summary[:5] == [
            "summary",
            str(n),
            str(bound),
            str(len(rows)),
            str(len(shots)),
        ]
        mean = math.fsum(math.log2(2 * d / k) for _, _, d, k in expected) / len(
            expected
        )
        assert float(summary[5]) == pytest.approx(mean, abs=1e-12)
        best = max(expected, key=lambda row: Fraction(*row[2:]))
        assert tuple(map(int, summary[6:])) == best


def test_invalid_arguments(scanner):
    for args in ([], ["16", "7"], ["17", "0"], ["17", "-1"], ["17", "3x"]):
        result = subprocess.run([scanner, *args], capture_output=True, check=False)
        assert result.returncode == 2
