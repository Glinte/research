from itertools import product
import random

import pytest

from boundary_input_blocks import Word
from reset_history_blocks import (
    PairedResetHistory, ResetHistory, ThirdColumnLift, canonical_five_windows,
    canonical_history, canonical_window_certificate, five_zero_window,
)
from snaperz import sweep
from weighted_return import return_step, within_return


def expanded_payloads(history):
    return tuple(history.payload(i) for i in range(history.period_intervals))


def test_first_two_cell_relation_exhaustive():
    for length in range(1, 5):
        for values in product(range(1, 4), repeat=length):
            history = ResetHistory(Word.symbols(values), 3)
            outgoing = [0, 0]
            for time in range(history.length):
                demand = history.third_demand(time)
                supplied = 7 if demand is None else demand
                before = history.first_two(time)
                after = sweep(before + (supplied,))
                assert after[:2] == history.first_two(time + 1)
                assert after[-1] - supplied == history.flux(1, time)
                assert before[0] - after[0] == history.flux(0, time)
                for edge in (0, 1):
                    outgoing[edge] += history.flux(edge, time)
                    assert outgoing[edge] == history.prefix_flux(edge, time + 1)


def test_reset_times_and_ordered_payloads():
    history = ResetHistory(Word(((2, 3), (5, 2))), 4)
    for index in range(history.period_intervals * history.repetitions):
        time = history.interval_start(index)
        located, offset, value, following = history.locate(time)
        assert (located, offset, value, following) == (
            index, 0, history.payload(index), history.payload(index + 1))
        assert history.interval_start(index + 1) - time == value + 1


def test_third_column_lift_against_physical_gate_chain():
    rng = random.Random(12039)
    for _ in range(300):
        length = rng.randrange(1, 8)
        values = tuple(rng.randrange(2, 7) for _ in range(length))
        choices = tuple(rng.randrange(2) for _ in range(length))
        history = ResetHistory(Word.symbols(values), 2)
        lift = ThirdColumnLift(history, Word.symbols(choices))
        outgoing = 0
        for time in range(history.length):
            assert lift.third(time) == (history.third_demand(time)
                                        if history.third_demand(time) is not None
                                        else lift.third(time))
            demand = lift.fourth_demand(time)
            supplied = rng.randrange(8) if demand is None else demand
            after = sweep(lift.state(time) + (supplied,))
            assert after[:3] == lift.state(time + 1)
            assert after[3] - supplied == lift.flux(time)
            outgoing += lift.flux(time)
            assert outgoing == lift.prefix_flux(time + 1)


def test_alternating_payload_one_class():
    for values in ((1,), (1, 1), (1, 2), (1, 5, 1, 3), (4, 1, 7, 1)):
        history = ResetHistory(Word.symbols(values), 2)
        lift = ThirdColumnLift(history, Word(((0, len(values)),)))
        for time in range(history.length):
            demand = lift.fourth_demand(time)
            after = sweep(lift.state(time) + (0 if demand is None else demand,))
            assert after[:3] == lift.state(time + 1)
    for values in ((1, 1, 2), (1, 2, 2), (1, 3, 1, 4, 2)):
        with pytest.raises(ValueError, match="two-interval"):
            ThirdColumnLift(ResetHistory(Word.symbols(values)), Word(((0, len(values)),)))


def test_zero_payload_demand_cannot_be_discarded_with_zero_flux():
    lift = ThirdColumnLift(ResetHistory(Word.symbols((1, 3))), Word.symbols((0, 0)))
    time = 4
    assert lift.flux(time) == 0
    assert lift.fourth_demand(time) == 0
    assert sweep(lift.state(time) + (0,))[:3] == lift.state(time + 1)
    assert sweep(lift.state(time) + (1,))[:3] != lift.state(time + 1)


def test_two_locally_legal_branches_really_differ():
    history = ResetHistory(Word.symbols((2,)))
    carry = ThirdColumnLift(history, Word.symbols((1,)))
    split = ThirdColumnLift(history, Word.symbols((0,)))
    assert [carry.flux(t) for t in range(3)] == [1, 0, -1]
    assert [split.flux(t) for t in range(3)] == [0, 0, 0]
    assert [split.fourth_demand(t) for t in range(3)] == [0, None, 0]


def test_multiscale_random_access_does_not_expand_reset_count():
    huge = 10**100
    history = ResetHistory(Word(((2, huge), (7, huge + 1))), huge)
    lift = ThirdColumnLift(history, Word(((0, huge), (1, huge + 1))))
    assert lift.history.length == huge * (11 * huge + 8)
    for time in (0, 1, 2, 3 * huge - 1, 3 * huge, history.length - 1):
        demand = lift.fourth_demand(time)
        supplied = 9 if demand is None else demand
        after = sweep(lift.state(time) + (supplied,))
        assert after[:3] == lift.state(time + 1)
        assert after[3] - supplied == lift.flux(time)


@pytest.mark.parametrize("mass", range(3, 20))
def test_terminal_three_column_closure(mass):
    for value in range(1, mass):
        history = ResetHistory(Word.symbols((value, mass - value)), 3)
        assert history.closed_three_mass() == mass
        for time in range(history.length):
            assert sweep(history.closed_three(time)) == history.closed_three(time + 1)
    assert ResetHistory(Word.symbols((1, mass - 1, 1))).closed_three_mass() is None


def test_four_column_relation_has_exact_physical_wiring():
    rng = random.Random(13418)
    for _ in range(250):
        values = tuple(rng.randrange(4, 12) for _ in range(rng.randrange(1, 6)))
        history = PairedResetHistory(Word.symbols(values), 2)
        total = 0
        for time in range(history.length):
            demand = history.fifth_demand(time)
            supplied = rng.randrange(10) if demand is None else demand
            after = sweep(history.state(time) + (supplied,))
            assert after[:4] == history.state(time + 1)
            assert after[4] - supplied == history.flux(time)
            total += history.flux(time)
            assert total == history.prefix_flux(time + 1)


def test_paired_relation_agrees_with_all_split_third_lift():
    values = (5, 8, 6, 4)
    paired = PairedResetHistory(Word.symbols(values), 3)
    payloads = tuple(item for value in values for item in (value - 1, 1))
    first = ResetHistory(Word.symbols(payloads), 3)
    third = ThirdColumnLift(first, Word(((0, len(payloads)),)))
    for time in range(paired.length):
        assert paired.state(time)[:3] == third.state(time)
        demand = third.fourth_demand(time)
        assert demand is None or demand == paired.state(time)[3]


@pytest.mark.parametrize("mass", range(5, 25))
def test_terminal_five_column_root_closure(mass):
    history = PairedResetHistory(Word.symbols((mass, 4)), 3)
    assert history.closed_five_mass() == mass
    root = (mass, 0, 0, 0, 0)
    assert history.closed_five(1) == root
    state = root
    for step in range(1, mass + 9):
        state = sweep(state)
        assert state == history.closed_five(step + 1)
        assert (state == root) == (step == mass + 8)


def test_invalid_terminal_and_parity_conditions_remain_failures():
    assert PairedResetHistory(Word.symbols((4, 5, 4, 7))).fifth_parity_compatible()
    assert not PairedResetHistory(Word.symbols((4, 5, 5))).fifth_parity_compatible()
    assert PairedResetHistory(Word.symbols((4, 5, 4, 7))).closed_five_mass() is None


def test_guarded_five_window_families():
    rng = random.Random(92711)
    for length in range(3, 16):
        for _ in range(50):
            tail = tuple(rng.randrange(8) for _ in range(length - 3))
            for prefix in ((1, 1, rng.randrange(1, 9)), (3, rng.randrange(2), 0)):
                state = prefix + tail
                result = five_zero_window(state)
                expected = state
                for _ in range(5):
                    expected = sweep(expected)
                assert result["endpoint"] == expected
                assert result["kind"] != "unclassified"
                assert sum(result["fluxes"]) == state[0] - expected[0]
    for tail in product(range(3), repeat=3):
        assert five_zero_window((1, 1, 1, 1) + tail)["target_first"] == 2


def test_five_window_does_not_silently_generalize_past_its_guards():
    assert five_zero_window((1, 1))["pattern"] == "RFRFR"
    assert five_zero_window((1, 1, 0))["kind"] == "unclassified"
    assert five_zero_window((3, 2, 0))["kind"] == "unclassified"


@pytest.mark.parametrize("width", range(4, 17))
def test_canonical_history_matches_but_is_not_discovered_arithmetically(width):
    result = canonical_history(width)
    assert result["status"] == "verified_literal_lap"
    assert result["carry_choices"] == 0


def test_canonical_windows_and_small_boundary_exception():
    assert canonical_five_windows(6)["patterns"] == {"RFRFR": 1}
    for width in (7, 8, 12, 20):
        result = canonical_five_windows(width)
        assert set(result["patterns"]) == {"RFRFF", "FFRFR"}
        assert result["guard_counterexamples"] == []


def test_canonical_window_certificate_is_uniform():
    certificate = canonical_window_certificate()
    assert certificate["status"] == "universal_for_canonical_width_at_least_nine"
    assert [window["window_kind"] for window in certificate["windows"]] == ["RFRFF", "FFRFR"]


def test_certified_windows_for_arbitrary_suffix_and_huge_head():
    rng = random.Random(27410)
    for _ in range(200):
        height = rng.choice((9, 10, 10**30))
        tail = tuple(rng.randrange(20) for _ in range(rng.randrange(17)))
        physical = (height,) + (0,) * 8 + tail
        section = (height - 2,) + physical[2:]
        first = within_return(section, height - 1)
        assert first[4:8] == (1, 1, 1, 1)
        assert five_zero_window(first[4:])["kind"] == "RFRFF"
        for _ in range(4):
            section, _ = return_step(section)
        assert section[0] == 4
        second = within_return(section, 5)
        assert second[4:8] == (3, 1, 0, 0)
        assert five_zero_window(second[4:])["kind"] == "FFRFR"


def test_work_limits_are_reported_without_a_period():
    assert canonical_history(20, 2)["status"] == "work_limit"
    assert canonical_five_windows(20, 2)["status"] == "work_limit"
