import pytest

from boundary_ancestry import ancestry, high_carry_sector, predecessor
from boundary_ancestry_audit import independent_seed_prefix, rooted_cycles, three_cell_lassos
from cut_reflection import opposite
from snaperz import catalan_number, states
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


def test_complete_normal_form_on_all_small_admissible_lassos():
    decreases = survives = 0
    for parent in admissible_lassos():
        if not high_carry_sector(parent.cycle):
            continue
        caps = set() if parent.mu == 1 else {
            opposite(w + (1,) * (parent.h + 2)) for w in states(parent.mu - 2)}
        assert len(caps) == (0 if parent.mu == 1 else catalan_number(parent.mu - 2))
        drops = extend(parent).child.mu == parent.mu - 1
        assert drops == (parent.cap in caps)
        decreases += drops
        survives += not drops
    assert decreases > 10 and survives > 10


def test_constructed_normal_forms_work_for_every_small_primitive_bulk():
    checked = 0
    for cycle in rooted_cycles(7):
        if not high_carry_sector(cycle):
            continue
        h = Lasso((), cycle).cycle_depth
        for mu in range(2, 7):
            for w in states(mu - 2):
                cap = opposite(w + (1,) * (h + 2))
                parent = Lasso(cap[:mu], cycle)
                assert parent.cap == cap and parent.normalized() == parent
                assert extend(parent).child.mu == mu - 1
                checked += 1
    assert checked > 1000


def test_three_cell_necessity_through_period_eight():
    checked = 0
    for cycle in rooted_cycles(8):
        if high_carry_sector(cycle):
            for parent in three_cell_lassos(cycle):
                assert (extend(parent).child.mu == 2) == (parent.prefix == (parent.h + 3, 0, 0))
                checked += 1
    assert checked > 1000


@pytest.mark.parametrize('width', (436, 437))
def test_actual_rooted_bulk_and_finite_histories_do_not_select_the_canonical_cap(width):
    canonical = list(canonical_lassos(width))[-1]
    assert high_carry_sector(canonical.cycle)
    candidates = tuple(three_cell_lassos(canonical.cycle))
    decreasing = [p for p in candidates if extend(p).child.mu == 2]
    assert len(decreasing) == 1
    witness = decreasing[0]
    assert witness.prefix == (canonical.h + 3, 0, 0)
    certificate = ancestry(witness, width)
    assert certificate['status'] == 'other seed' and certificate['steps'] == width
    assert len(certificate['seed']) == 32
    replay = Lasso(certificate['seed'], (1,))
    for _ in range(width):
        replay = extend(replay).child
    assert replay == witness
    count = witness.mu + 2 * witness.rho
    assert independent_seed_prefix(certificate['seed'], width, count) == tuple(
        witness.at(i) for i in range(count))


def test_sector_is_not_preserved_at_all_canonical_widths():
    current = list(canonical_lassos(441))[-1]
    assert current == Lasso((6, 0, 0, 0),
                           (0, 2, 0, 0, 2, 0, 2, 2, 2, 2, 0, 0, 0, 0, 2, 2))
    assert not high_carry_sector(current.cycle)
