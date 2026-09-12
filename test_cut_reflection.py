import pytest

from cut_reflection import (
    certify_cut, contact_conjugator, inverse_sweep, opposite, reflection, triangle,
)
from sixteen_section import advance
from snaperz import height, states, sweep


@pytest.mark.parametrize("n", range(1, 8))
def test_reconstructed_conjugacies_on_small_domains(n):
    for x in states(n):
        assert inverse_sweep(sweep(x)) == x
        assert triangle(sweep(x)) == opposite(triangle(x))
        assert contact_conjugator(inverse_sweep(x)) == opposite(contact_conjugator(x))
        k = reflection(x)
        assert reflection(sweep(x)) == inverse_sweep(k)
        assert reflection(k) == x
        assert height(k) == height(x)


def test_cut_certificate_against_all_small_tails():
    checked = rejected = 0
    for m in range(1, 6):
        for prefix in states(m):
            for r in range(1, 4):
                for d in range(4):
                    try:
                        proof = certify_cut(prefix, r, d)
                    except ValueError:
                        rejected += 1
                        continue
                    for tail in states(r):
                        left = advance(reflection(prefix + tail), d)
                        right = proof["final_prefix"] + advance(reflection(tail), d)
                        assert left == right
                        checked += 1
    assert checked > 100 and rejected > 100
