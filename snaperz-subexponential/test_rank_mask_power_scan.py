"""Verify the one-mask power scan against all intervals and periods."""

import shutil
import subprocess
from itertools import product
from pathlib import Path
from random import Random

import pytest

from rank_mask_diagonals import diagonal_word
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def period(word, p):
    return word[:-p] == word[p:]


def projection(x, inner):
    return tuple(v if inner and x[(j+1) % len(x)] else int(v > 0)
                 for j, v in enumerate(x))


def brute(x, inner):
    best = 1
    xx = x*2
    cc = projection(x, inner)*2
    n = len(x)
    for start in range(n):
        for p in range(1, n//4+1):
            end = start+4*p
            if not period(cc[start:end], p):
                continue
            while end < start+n and cc[end] == cc[end-p]:
                end += 1
            s = 1
            while s*s*p <= end-start and not period(xx[start:end], s*p):
                best = max(best, s)
                s += 1
    return best


def check(line, edge, x, inner):
    j, n, s, q, k, p = map(int, line.split())
    assert (j, n, s) == (edge, len(x), brute(x, inner)), (line, x)
    if s > 1:
        assert 0 <= q < n and 1 <= p <= k//(s*s) and k <= n
        word = (x*2)[q:q+k]
        c = (projection(x, inner)*2)[q:q+k]
        assert period(c, p)
        assert not any(period(c, d) for d in range(1, p))
        assert not any(period(word, p*e) for e in range(1, s+1))


@pytest.fixture(scope="module")
def scanner(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++17 compiler required")
    exe = tmp_path_factory.mktemp("binaries") / "scan"
    source = Path(__file__).with_name("rank_mask_powers.cpp")
    subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
    return exe


@pytest.mark.parametrize("inner", [False, True])
def test_cyclic_words(scanner, inner):
    rng = Random(23)
    words = [x for n in range(1, 9) for x in product(range(3), repeat=n)]
    for _ in range(480):
        n = rng.randrange(9, 100)
        p = rng.randint(1, n//4)
        c = [rng.randrange(2) for _ in range(p)]
        x = tuple(c[j % p]*rng.randint(1,3) for j in range(n))
        q = rng.randrange(n)
        words.append(x[q:]+x[:q])
    data = "\n".join("".join(map(str, x)) for x in words)
    args = [scanner, "--keep-inner"] if inner else [scanner]
    out = subprocess.check_output([*args, "--words"], text=True, input=data)
    for line, x in zip(out.splitlines(), words, strict=True):
        check(line, 0, x, inner)


@pytest.mark.parametrize("inner", [False, True])
def test_packed_power_scan(scanner, inner):
    for n in range(2, 15):
        masks = list(map(collisions, lap(n)))
        args = [scanner, "--keep-inner"] if inner else [scanner]
        out = subprocess.check_output([*args, str(n)], text=True)
        for line, j in zip(out.splitlines(), range(1,n), strict=True):
            check(line, j, diagonal_word(masks, j, 0), inner)


def paired_projection(x):
    y = projection(x, True)
    return tuple((a, y[-i]) for i, a in enumerate(y))


def packable(x, y, p, s):
    # Dynamic programming over possible ends, trying every subinterval.
    count = [0]
    for end in range(1, len(x)+1):
        best = count[-1]
        for j in range(end-s*p):
            if count[j] <= best-1:
                continue
            if all(not period(word[j:end], e*p) for word in (x, y) for e in range(1, s+1)):
                best = count[j]+1
        if best == s:
            return True
        count.append(best)
    return False


def check_paired(line, edge, x):
    j, n, s, q, k, p = map(int, line.split())
    assert (j, n) == (edge, len(x))
    c = paired_projection(x)
    y = tuple(x[-i] for i in range(n))
    if s > 1:
        assert 0 <= q < q+k <= n and 1 <= p <= k//(s*s)
        assert period(c[q:q+k], p)
        assert not any(period(c[q:q+k], d) for d in range(1, p))
        assert packable(x[q:q+k], y[q:q+k], p, s)
    for a in range(n):
        for d in range(1, (n-a)//((s+1)**2)+1):
            b = a+d
            while b < n and c[b] == c[b-d]:
                b += 1
            if b-a >= d*(s+1)**2:
                assert not packable(x[a:b], y[a:b], d, s+1), (line, x)


def test_paired_scan(scanner):
    rng = Random(14)
    words = [x for n in range(1, 9) for x in product(range(3), repeat=n)]
    for _ in range(200):
        n = rng.randint(8, 24)
        words.append(tuple(v for _ in range(n) for v in (rng.randint(1, 2), 0)))
    data = "\n".join("".join(map(str, x)) for x in words)
    out = subprocess.check_output([scanner, "--paired", "--words"], text=True, input=data)
    for line, x in zip(out.splitlines(), words, strict=True):
        check_paired(line, 0, x)
    for n in range(2, 15):
        masks = list(map(collisions, lap(n)))
        out = subprocess.check_output([scanner, "--paired", str(n)], text=True)
        for line, j in zip(out.splitlines(), range(1,n), strict=True):
            check_paired(line, j, diagonal_word(masks, j, 0))
