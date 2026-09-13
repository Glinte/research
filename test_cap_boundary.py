import pytest

from cap_boundary import adversarial_parent, erosion_trace
from snaperz import states
from transposed_caps import extend, opposite_inverse


@pytest.mark.parametrize('n', range(1, 9))
def test_admissible_power_of_two_tails_force_erasure(n):
    for cap in states(n):
        parent = adversarial_parent(cap)
        step = extend(parent)
        assert step.sync_delay == 0
        assert parent.prefix[-1] > 0 and parent.cycle[-1] == 0
        assert parent.normalized() == parent
        assert parent.rho & (parent.rho - 1) == 0
        assert parent.h == parent.cycle_depth
        if step.entry_carry == 0:
            assert step.child.cap == opposite_inverse(cap)
            assert next(a for a in reversed(step.child.cap) if a) >= 2
            next_parent = adversarial_parent(step.child.cap)
            assert extend(next_parent).entry_carry > 0
        trace = erosion_trace(cap)
        assert len(trace) <= 2 * n
        assert trace[-1]['child_cap'] == ()


def test_zero_terminal_cycle_is_not_by_itself_a_cap_contact_certificate():
    from transposed_caps import Lasso

    p = (1, 3, 0, 0)
    orbit = [p, opposite_inverse(p), opposite_inverse(opposite_inverse(p))]
    assert opposite_inverse(orbit[-1]) == p and all(x[-1] == 0 for x in orbit)
    lasso = Lasso(p, (1,))
    lasso = extend(extend(lasso).child).child
    assert lasso.cap == (3, 0, 0)
    assert tuple(lasso.at(i) for i in range(4)) == orbit[2]
    # The actual infinite stream retains the prefix, while its finite cap
    # has already lost contact 4. These are different invariance assertions.
