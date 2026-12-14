"""Compare the suffix array scan with direct paths and explicit cyclic factors."""

import shutil
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

from rank_mask_diagonals import paired_word, path_values
from rank_mask_endings import end_words
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def cyclic_score(word):
    p = len(word)
    two = tuple(word)*2
    best = Fraction(1)
    for k in range(1, p+1):
        if k*best >= p:
            break
        best = max(best, Fraction(len({two[j:j+k] for j in range(p)}), k))
    return best


def scores(line):
    a, b, c, d, e, f = map(int, line.split()[3:])
    return Fraction(a,b), Fraction(c,d), Fraction(e,f)


@pytest.mark.skipif(not shutil.which("g++"), reason="C++17 compiler required")
def test_cyclic_measurements(tmp_path):
    exe = tmp_path / "measure"
    source = Path(__file__).with_name("rank_mask_diagonals.cpp")
    subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", exe], check=True)
    for n in range(3, 16):
        rows = lap(n)
        masks = list(map(collisions, rows))
        for l in sorted({1, n//2, n-1}):
            i = 1 if l > 1 else n-1
            w = n//2+1
            args = [exe, *map(str, (n, l, i, w, min(w-1, 3)))]
            base, *readings = subprocess.check_output(args, text=True).splitlines()
            x = [(m >> i) & 1 for m in masks]
            y = [(m >> l) & 1 for m in masks]
            assert base.split()[:3] == ["base", str(len(rows)), str(y.count(0))]
            assert scores(base) == (cyclic_score(x), cyclic_score(list(zip(x,y))),
                                    cyclic_score(list(zip(y,y[:1]+y[:0:-1]))))
            for b, line in enumerate(readings):
                ends = end_words(rows, l, b, w)
                active = sum(path_values(rows, l, t, b) is not None
                             for t in range(len(rows)))
                assert list(map(int, line.split()[:3])) == [b, active, sum(map(bool, ends))]
                assert scores(line) == (cyclic_score(paired_word(rows, l, b)),
                                        cyclic_score(ends), cyclic_score(list(zip(x,ends))))
