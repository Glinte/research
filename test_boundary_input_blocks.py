from itertools import product
import random

import pytest

from boundary_input_blocks import (
    PeriodicStream, Word, carry_tick, constant_run, literal_stream,
    guarded_drive, positive_drive, process_stream, process_word,
)
from snaperz import sweep


def expand(word):
    return tuple(value for value, count in word.runs for _ in range(count))


def stream_values(stream):
    return tuple(stream.at(time) for time in range(stream.length))


def pair_reference(a, b):
    return sweep((a, b))


def independent_tick(state, incoming):
    row = sweep((incoming,) + state)
    return row[:-1], row[-1]


@pytest.mark.parametrize("width", range(6))
def test_carry_tick_is_exact_ordered_gate_chain(width):
    for state in product(range(3), repeat=width):
        for incoming in range(5):
            assert carry_tick(state, incoming) == independent_tick(state, incoming)


@pytest.mark.parametrize("width", range(6))
def test_constant_runs_exhaustive(width):
    for state in product(range(3), repeat=width):
        for incoming in range(4):
            for steps in (0, 1, width, width + 1, 3 * width + 7):
                actual, output = constant_run(state, incoming, steps)
                expected, symbols = literal_stream(state, (incoming,) * steps)
                assert actual == expected
                assert expand(output) == symbols
                assert len(output.runs) <= width + 1


@pytest.mark.parametrize("width", range(1, 6))
def test_periodic_streams_against_literal(width):
    rng = random.Random(14091 + width)
    for _ in range(120):
        state = tuple(rng.randrange(7) for _ in range(width))
        motif = Word(tuple((rng.randrange(5), rng.randrange(1, 6))
                           for _ in range(rng.randrange(1, 7))))
        repeats = rng.randrange(0, 3 * width + 8)
        stream = PeriodicStream.power(motif, repeats)
        actual, output = process_stream(state, stream)
        expected, symbols = literal_stream(state, expand(motif) * repeats)
        assert actual == expected
        assert stream_values(output) == symbols
        assert len(output.prefix) <= width
        assert output.length == stream.length
        assert output.stored_runs <= (width + 1)**2 * len(motif.runs)
        assert sum(state) + stream.total == sum(actual) + output.total


def test_both_repeat_levels_are_arithmetic():
    huge = 10**100
    motif = Word(((1, huge), (2, huge + 1), (0, huge + 3)))
    state = tuple(range(12))
    work = {"gates": 0}
    endpoint, output = process_stream(state, PeriodicStream.power(motif, huge), work)
    assert work["gates"] <= 3 * 12 * 13 * 13
    assert output.stored_runs <= 3 * 13 * 13
    assert output.length == huge * motif.length
    assert sum(state) + huge * motif.total == sum(endpoint) + output.total
    for event in (0, 1, 11, huge - 1, huge, output.length - 1):
        assert output.prefix_sum(event + 1) - output.prefix_sum(event) == output.at(event)


def test_work_is_independent_of_both_repeat_lengths():
    counts = []
    for huge in (1000, 10**30, 10**100):
        work = {"gates": 0}
        process_stream((1, 2, 3, 4, 5), PeriodicStream.power(
            Word(((1, huge), (0, huge + 1), (2, huge + 2))), huge), work)
        counts.append(work["gates"])
    assert len(set(counts)) == 1


@pytest.mark.parametrize("width", range(2, 11))
def test_spatial_composition_with_timing(width):
    rng = random.Random(791 * width)
    for _ in range(20):
        state = tuple(rng.randrange(10) for _ in range(width))
        split = rng.randrange(1, width)
        motif = Word(tuple((rng.randrange(4), rng.randrange(1, 100)) for _ in range(5)))
        stream = PeriodicStream.power(motif, 10**20 + 19)
        direct_state, direct_output = process_stream(state, stream)
        left, middle_stream = process_stream(state[:split], stream)
        right, composed_output = process_stream(state[split:], middle_stream)
        assert direct_state == left + right
        assert direct_output == composed_output


def test_temporal_composition_after_a_changed_driver():
    state = (2, 0, 7, 1, 4)
    first = PeriodicStream.power(Word(((1, 19), (3, 21))), 100)
    second = PeriodicStream.power(Word(((2, 3), (0, 12))), 100)
    after_first, out_first = process_stream(state, first)
    actual, out_second = process_stream(after_first, second)
    expected, all_output = literal_stream(state, stream_values(first) + stream_values(second))
    assert actual == expected
    assert stream_values(out_first) + stream_values(out_second) == all_output


def test_period_affine_regime_is_proved_after_width_periods():
    rng = random.Random(7181)
    for _ in range(250):
        width = rng.randrange(1, 10)
        state = tuple(rng.randrange(20) for _ in range(width))
        motif = Word(tuple((rng.randrange(5), rng.randrange(1, 7)) for _ in range(8)))
        for _ in range(width):
            state, _ = process_word(state, motif)
        next_state, stable_word = process_word(state, motif)
        delta = tuple(b - a for a, b in zip(state, next_state))
        assert all(d in (0, motif.length) for d in delta)
        for iteration in range(2, 6):
            next_state, output = process_word(next_state, motif)
            assert output == stable_word
            assert next_state == tuple(a + iteration * d for a, d in zip(state, delta))


def test_order_is_essential():
    assert literal_stream((0,), (1, 2)) == ((1,), (0, 2))
    assert literal_stream((0,), (2, 1)) == ((2,), (1, 0))


def test_open_memory_cannot_be_identified_with_canonical_memory():
    root = (3, 0, 0)
    retained, outgoing = carry_tick(root[1:], root[0])
    assert retained + (outgoing,) == sweep(root)
    wrong_state, wrong_out = carry_tick(retained, retained[0])
    assert wrong_state + (wrong_out,) == (1, 2, 2)
    assert sweep(sweep(root)) == (1, 1, 1)


@pytest.mark.parametrize("width", range(1, 10))
def test_physical_positive_drive(width):
    rng = random.Random(4081 + width)
    for _ in range(30):
        state = tuple(rng.randrange(5) for _ in range(width))
        word = Word(tuple((rng.randrange(1, 5), rng.randrange(1, 7)) for _ in range(6)))
        stream = PeriodicStream.power(word, 5)
        current = state
        for tick in range(stream.length + 1):
            assert positive_drive(state, stream, tick) == current
            if tick < stream.length:
                current = sweep((current[0] + stream.at(tick),) + current[1:])


def test_physical_positive_drive_huge_stream():
    huge = 10**80
    stream = PeriodicStream.power(Word(((1, huge), (3, huge))), huge)
    state = (0,) * 30
    endpoint = positive_drive(state, stream)
    assert endpoint == (1 + 2 * huge**2,) + (1,) * 28 + (2 * huge**2 - 29,)
    assert sum(endpoint) == stream.total


def test_word_and_stream_validation_and_prefix_queries():
    word = Word(((3, 0), (1, 2), (1, 3), (0, 4)))
    assert word.runs == ((1, 5), (0, 4))
    stream = PeriodicStream((Word.symbols((2,) * 9),), word, 2)
    values = stream_values(stream)
    for length in range(stream.length + 1):
        assert stream.prefix_sum(length) == sum(values[:length])
        minimum = min((sum(values[:i]) - i for i in range(1, length + 1)), default=None)
        assert stream.prefix_min_excess(length) == minimum
    with pytest.raises(ValueError):
        Word(((-1, 3),))
    with pytest.raises(ValueError):
        PeriodicStream.power(Word(()), 1)
    with pytest.raises(ValueError):
        PeriodicStream.power(word, -1)
    with pytest.raises(ValueError):
        positive_drive((1, 0), stream)
    with pytest.raises(IndexError):
        stream.at(stream.length)


def test_guarded_physical_drive_including_zeros():
    rng = random.Random(8512)
    for _ in range(150):
        width = rng.randrange(2, 10)
        motif = Word(tuple((rng.randrange(4), rng.randrange(1, 5)) for _ in range(6)))
        stream = PeriodicStream.power(motif, rng.randrange(1, 10))
        state = ((max(0, 1 - stream.prefix_min_excess()) + rng.randrange(3)),
                 *tuple(rng.randrange(4) for _ in range(width - 1)))
        current = state
        for time in range(stream.length + 1):
            assert guarded_drive(state, stream, time) == current
            if time < stream.length:
                current = sweep((current[0] + stream.at(time),) + current[1:])


def test_balanced_burst_family_and_temporal_composition():
    huge = 10**60
    motif = Word(((0, huge), (2, huge)))
    first = PeriodicStream.power(motif, huge)
    second = PeriodicStream.power(motif, huge + 1)
    combined = PeriodicStream.power(motif, 2 * huge + 1)
    state = (huge + 1,) + (0,) * 11
    actual = guarded_drive(state, combined)
    assert actual == guarded_drive(guarded_drive(state, first), second)
    assert actual == (huge + 1,) + (1,) * 10 + (combined.length - 10,)
    assert first.prefix_min_excess() == -huge
    assert combined.prefix_min_excess() == -huge


def test_all_prefix_guard_cannot_be_replaced_by_final_balance():
    state = (1, 0, 0)
    stream = PeriodicStream.power(Word.symbols((0, 2)), 10**20)
    assert stream.total == stream.length
    with pytest.raises(ValueError, match="all-prefix"):
        guarded_drive(state, stream)
    # Reversing those same two inputs makes every prefix legal.
    reverse = PeriodicStream.power(Word.symbols((2, 0)), 10**20)
    assert guarded_drive(state, reverse) == (1, 1, reverse.length - 1)


def test_guarded_drive_accepts_zero_initial_first_cell_when_first_burst_fills_it():
    stream = PeriodicStream.power(Word.symbols((2,)), 100)
    assert guarded_drive((0, 0), stream) == (100, 100)


def test_zero_drive_expires_at_the_original_reset():
    stream = PeriodicStream.power(Word.symbols((0,)), 10**10)
    root = (12,) + (0,) * 11
    assert guarded_drive(root, stream, 11)[0] == 1
    with pytest.raises(ValueError, match="all-prefix"):
        guarded_drive(root, stream, 12)


def test_prefix_guard_negative_period_drift_uses_final_period():
    stream = PeriodicStream.power(Word(((0, 5), (3, 1))), 10**30)
    assert stream.prefix_min_excess() == -5 - 3 * (10**30 - 1)
    stream2 = PeriodicStream.power(Word(((0, 5), (8, 1))), 10**30)
    assert stream2.prefix_min_excess() == -5
