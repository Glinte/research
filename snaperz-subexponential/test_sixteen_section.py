import pytest

from sixteen_section import certify_prefix_identity, is_catalan, return16
from snaperz import states, sweep


def test_universal_affine_prefix_certificate():
    proof = certify_prefix_identity()
    assert proof["checkpoints"] == 112
    assert proof["response_boundary"] == [0] * 29 + [1]
    assert proof["affine_trace"][-1] == [(1, 1)] + [(0, 1)] * 15


@pytest.mark.parametrize("n", range(1, 7))
def test_first_return_formula_against_every_small_tail(n):
    for tail in states(n):
        expected, weight = return16(tail)
        assert is_catalan(expected)
        x = (1,) * 16 + tail
        for t in range(1, weight + 1):
            x = sweep(x)
            assert (x[:16] == (1,) * 16) == (t == weight)
        assert x == (1,) * 16 + expected


@pytest.mark.parametrize("tail", [(), (0,), (2,), (1, -1), (True,)])
def test_return_rejects_non_catalan_tail(tail):
    with pytest.raises(ValueError):
        return16(tail)
