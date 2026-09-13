import pytest

from boundary_ancestry import ancestry, predecessor
from test_transposed_caps import admissible_lassos
from transposed_caps import Lasso, canonical_lassos, extend, is_catalan


def test_inverse_round_trips_all_small_admissible_lassos():
    for parent in admissible_lassos():
        assert predecessor(extend(parent).child) == parent
        earlier = predecessor(parent)
        if earlier is None:
            assert parent.cycle == (1,) and is_catalan(parent.prefix)
        else:
            assert extend(earlier).child == parent
            assert earlier.mu <= parent.mu + 1
            assert parent.rho in (earlier.rho, 2 * earlier.rho)


def test_canonical_predecessors_include_birth_and_period_doubling():
    previous = None
    for current in canonical_lassos(1000):
        assert predecessor(current) == previous
        previous = current
    state = list(canonical_lassos(436))[-1]
    assert ancestry(state, 436) == dict(status='canonical', steps=436, seed=())
    assert ancestry(state, 435)['status'] == 'budget exhausted'


def test_noncanonical_seed_can_have_the_canonical_unrooted_bulk():
    seed = Lasso((3, 1, 0, 0), (1,))
    parent = extend(seed).child
    assert parent == Lasso((4, 0, 0), (0, 2))
    assert extend(parent).child.mu == 2
    assert ancestry(parent, 1) == dict(status='other seed', steps=1,
                                      seed=(3, 1, 0, 0))


def test_cycles_and_budget_exhaustion_are_separate_outcomes():
    # The three-cycle 1300 -> 2200 -> 3100 is zero-terminal; its
    # periodic repetitions are also a three-cycle of infinite streams.
    periodic = Lasso((), (1, 3, 0, 0))
    assert ancestry(periodic, 2)['status'] == 'budget exhausted'
    assert ancestry(periodic, 3) == dict(status='cycle', steps=3, cycle_length=3)
    assert ancestry(Lasso((), (1,)), 0)['status'] == 'canonical'
    assert ancestry(Lasso((2, 0), (1,)), 0)['status'] == 'other seed'


def test_inverse_rejects_unnormalized_and_inadmissible_inputs():
    for lasso in (Lasso((), (2, 0, 2, 0)), Lasso((0,), (1,)),
                  Lasso((2, 0), (0, 2))):
        with pytest.raises(ValueError):
            predecessor(lasso)
    with pytest.raises(ValueError):
        ancestry(Lasso((), (1,)), -1)
