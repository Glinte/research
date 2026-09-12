import pytest

from prefix_certificate import certify_prefix, trimmed_sweep
from sixteen_section import is_catalan
from snaperz import states, sweep


@pytest.mark.parametrize('m', range(1, 7))
def test_prefix_claim_for_all_small_prefixes_and_suffixes(m):
    for prefix in states(m):
        for r in range(0, 5):
            tails = [()] if r == 0 else states(r)
            for tail in tails:
                known, full = prefix, prefix + tail
                for _ in range(12):
                    if not known:
                        break
                    known = trimmed_sweep(known)
                    full = sweep(full)
                    assert full[:len(known)] == known
                    assert not known or is_catalan(known)


def test_zero_boundary_preserves_the_known_cell():
    assert trimmed_sweep((1, 1)) == (2, 0)


def test_active_boundary_discards_the_uncertain_cell():
    assert trimmed_sweep((2, 0)) == (1,)


def test_certificate_failure_is_explicit():
    with pytest.raises(ValueError, match='insufficient'):
        certify_prefix(16, 1)
    with pytest.raises(TimeoutError):
        certify_prefix(64, 780, max_sweeps=10)


def test_first_section_count_against_full_evolution():
    proof = certify_prefix(32, 1)
    full = (1,) * 32
    visits = []
    for t in range(1, proof['sweeps'] + 1):
        full = sweep(full)
        if full[:16] == (1,) * 16:
            visits.append(t)
    assert visits == [proof['sweeps']]
    assert full[:proof['known_length']] == tuple(proof['prefix'])
