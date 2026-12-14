"""Check joint exterior and prefix powers against all lags on small packed laps."""

import shutil
import subprocess
from itertools import pairwise
from math import isqrt
from pathlib import Path

import pytest

from snaperz import sweep
from test_rank_block_mass import lap


@pytest.fixture(scope="module")
def scanner(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++17 compiler required")
    source = Path(__file__).with_name("rank_mask_exterior.cpp")
    exe = tmp_path_factory.mktemp("binaries") / "exterior"
    subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
    return exe


def scan(exe, n, m, *, prefix=False):
    mode = ["--prefix"] if prefix else []
    line = subprocess.check_output([exe, *mode, str(n), str(m)], text=True)
    width, extent, ticks, exponent, start, length, period = map(int, line.split())
    assert (width, extent) == (n, m)
    assert 0 <= start < start+length <= ticks
    assert 1 <= period <= length and length//period == exponent
    return ticks, (exponent, start, length, period)


def brute(word):
    # For every period and end position keep the longest valid suffix.
    # Among equal integer exponents prefer the shortest period, then
    # earliest start, extending that witness fully to the right.
    best = (1, -1, 0, 1)
    for p in range(1, len(word)//2+1):
        length = p
        for end in range(p, len(word)):
            if word[end] != word[end-p]:
                length = p
            else:
                length += 1
                if length >= 2*p:
                    best = max(best, (length//p, -p, length-end-1, length))
    score, neg_period, neg_start, length = best
    return score, -neg_start, length, -neg_period


@pytest.mark.parametrize("prefix", [False, True])
def test_all_small_laps(scanner, prefix):
    for n in range(1, 21):
        rows = lap(n)
        for m in range(n+1):
            word = [row[:m] if prefix else row[:m]+row[n-m:] for row in rows]
            assert scan(scanner, n, m, prefix=prefix) == (len(rows), brute(word)), (n, m)


def test_common_period_on_actual_sizes(scanner):
    rows = lap(16)
    front = [x[0] for x in rows]
    back = [x[-1] for x in rows]
    assert scan(scanner, 16, 1, prefix=True) == (466, (4, 1, 128, 32))
    assert brute(front)[0] == 4
    assert brute(back)[0] == 435
    assert brute([(bool(x[0]), bool(x[-1])) for x in rows])[0] == 435
    assert scan(scanner, 16, 1) == (466, (3, 16, 113, 32))


def test_long_witness(scanner):
    ticks, result = scan(scanner, 42, 3)
    assert (ticks, result) == (185444, (7, 48371, 3740, 468))
    _, start, length, p = result
    # Read the inverse interval backwards with the reference forward sweep.
    row = (42,)+(0,)*41
    seen = []
    for t in range(ticks-start+2):
        if t >= ticks-start-length:
            seen.append(row[:3]+row[-3:])
        row = sweep(row)
    assert seen[1:-1-p] == seen[1+p:-1]
    assert seen[0] != seen[p] and seen[-1] != seen[-1-p]


def test_head_template():
    fixed = [row[0] for row in lap(17)[1:451]]
    assert max(fixed) == 14
    assert brute(fixed + list(range(1, 17))) == (4, 0, 128, 32)
    for n in range(17, 32):
        rows = lap(n)
        heads = [x[0] for x in rows]
        visits = [i for i, x in enumerate(rows) if x[0] >= 17 and not any(x[1:17])]
        assert visits == [i for i, h in enumerate(heads) if h >= 17 and heads[(i+1) % len(rows)] == 1]
        heads.append(n)
        for i, j in zip(visits, visits[1:]+[len(rows)], strict=True):
            assert heads[i+1:j+1] == fixed + list(range(1, heads[j]+1))


def test_head_sections(scanner):
    for n in [*range(17, 33), 37, 42, 45, 50]:
        line = subprocess.check_output([scanner, "--head", str(n)], text=True)
        width, m, ticks, exponent, start, length, p = map(int, line.split())
        direct, result = scan(scanner, n, 1, prefix=True)
        assert (width, m, ticks, exponent) == (n, 1, direct, result[0])
        assert 0 < start < start+length <= ticks and length == p*exponent
        if n <= 32:
            word = [row[0] for row in lap(n)[start:start+length]]
            assert word == word[:p]*exponent


def test_last_rise_can_continue(scanner):
    # At width 31 the maximizing block ends before the next section.
    # The interval has six copies even though only five gaps equal 467.
    line = subprocess.check_output([scanner, "--head", "31"], text=True)
    _, _, _, exponent, start, length, p = map(int, line.split())
    assert (exponent, start, length, p) == (6, 48263, 2802, 467)
    rows = lap(31)
    assert [rows[start+j*p][0] for j in range(7)] == [1]*6 + [18]


def test_sampled_sections(scanner):
    for n in [17, 18, 19, 21, 27, 31, 32, 42]:
        rows = lap(n)
        starts = [i for i, x in enumerate(rows) if x[0] >= 17 and not any(x[1:17])]
        starts.append(len(rows))
        rows.append(rows[0])
        step = isqrt(n-1)+1
        out = subprocess.check_output([scanner, "--sample", str(n)], text=True)
        for line, i in zip(out.splitlines(), range(step, n, step), strict=True):
            mask = bytes(bool(x[i-1] and x[i]) for x in rows)
            symbols = [mask[a+1:b+1] for a, b in pairwise(starts)]
            labels = {s: j for j, s in enumerate(set(symbols))}
            word = tuple(map(labels.get, symbols))
            count = len(word)
            doubled = word*2
            best, k = len(labels), 1
            for d in range(2, count+1):
                if count*k <= best*d:
                    break
                distinct = len({doubled[t:t+d] for t in range(count)})
                if distinct*k > best*d:
                    best, k = distinct, d
            assert list(map(int, line.split())) == [n, i, count, len(labels), best, k]


@pytest.mark.parametrize("args", [
    [], ["3"], ["0", "0"], ["3", "4"], ["3", "-1"], ["3", "1a"],
    ["--prefix", "3"], ["--prefix", "3", "4"], ["--other", "3", "1"],
    ["--head", "16"], ["--head", "17", "1"], ["--sample", "16"],
])
def test_bad_arguments(scanner, args):
    proc = subprocess.run([scanner, *args], capture_output=True, text=True, check=False)
    assert proc.returncode == 2 and "usage:" in proc.stderr
