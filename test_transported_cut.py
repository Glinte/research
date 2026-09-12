import json
from pathlib import Path

import pytest

from cut_reflection import (
    certify_transported_cut,
    contact_conjugator,
    inverse_sweep,
    reflection,
    transported_reflection,
    triangle,
)
from sixteen_section import advance
from snaperz import states


@pytest.mark.parametrize("n", range(2, 10))
def test_every_small_catalan_cut(n):
    for m in range(1, n):
        for prefix in states(m):
            for tail in states(n - m):
                actual = advance(reflection(prefix + tail), len(tail) - 1)
                assert actual == transported_reflection(prefix, tail)


@pytest.mark.parametrize("n", range(2, 25))
def test_word_split_without_catalan_or_boundary_assumptions(n):
    # Mass and Catalan constraints are unnecessary for the gate-word theorem.
    inputs = [tuple((i * i + 3 * j) % 7 for i in range(n)) for j in range(7)]
    for m in range(1, n):
        r = n - m
        for x in inputs:
            actual = advance(triangle(x, inverse=True), r - 1)
            left = inverse_sweep(triangle(x[:m], inverse=True))
            right = advance(triangle(x[m:], inverse=True), r - 1)
            assert actual == left + right


@pytest.mark.parametrize("n", range(1, 65))
def test_root_anchor_closed_form(n):
    root = (n,) + (0,) * (n - 1)
    expected = (2,) * (n // 2) + ((1,) if n % 2 else ()) + (0,) * (n // 2)
    assert contact_conjugator(root) == expected
    assert triangle(root) == expected
    assert reflection(root) == root


def recovered_prefix():
    path = Path(__file__).parent / "results/round44-phase69.summary.json"
    return tuple(json.loads(path.read_text())["prefix"])


@pytest.mark.parametrize("r", [1, 13, 388])
def test_length_dependent_shift_repairs_the_padding_counterexample(r):
    prefix = recovered_prefix()
    tail = (1,) * r
    assert transported_reflection(prefix, tail, 81) == advance(
        reflection(prefix + tail), r + 80
    )


def test_extra_sweep_must_respect_the_boundary():
    assert certify_transported_cut((1,), 0)["final_prefix"] == (1,)
    with pytest.raises(ValueError, match="couple"):
        certify_transported_cut((1,), 1)


@pytest.mark.parametrize("prefix,extra", [((), 0), ((0,), 0), ((1,), -1), ((1,), True)])
def test_invalid_certificates(prefix, extra):
    with pytest.raises(ValueError):
        certify_transported_cut(prefix, extra)


def test_invalid_tail():
    with pytest.raises(ValueError):
        transported_reflection((2, 0), (0,))
