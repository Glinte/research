import pytest

from root_flux_relations import (first_column_history, paired_at, paired_count, paired_decode,
                                 paired_return, root_two_column_count,
                                 triple_decode, triple_return,
                                 two_column_heights_valid, two_column_witness)
from snaperz import reference_count, states, sweep


def gate(left, right):
    if left == 0:
        return left, right
    if left == 1:
        return right + 1, 0
    return left - 1, right + 1


def catalan(state):
    return sum(state) == len(state) and all(sum(state[:i]) >= i
                                           for i in range(1, len(state) + 1))


@pytest.mark.parametrize("width", range(3, 8))
def test_raw_first_column_indices_and_catalan_obstruction(width):
    for parts in ((), (1,), (2,), (2, width - 1, 2)):
        result = first_column_history(width, parts)
        occupancy = result["occupancies"]
        assert len(occupancy) == result["sweeps"] + 1
        assert occupancy[0] == occupancy[-1] == width
        assert width not in occupancy[1:-1]
        assert sum(result["flux"]) == 0
        for t, requirement in enumerate(result["next_cell_requirements"]):
            neighbor = max(0, 2 - occupancy[t]) if requirement == -1 else requirement
            assert gate(occupancy[t], neighbor)[0] == occupancy[t + 1]
            if requirement == 0:
                assert occupancy[t] + neighbor < 2
        assert result["catalan_feasible"] == (1 not in parts)


@pytest.mark.parametrize("width", range(3, 8))
def test_complete_two_gate_relation_and_matrix_count(width):
    expected = [0] * 31
    pending = [(width,)]
    while pending:
        heights = pending.pop()
        duration = sum(heights)
        if duration > 30:
            continue
        if two_column_heights_valid(width, heights):
            expected[duration] += 1
            witness = two_column_witness(width, heights)
            assert len(witness) == duration + 1
            assert all(catalan(row) for row in witness)
            assert witness[0] == witness[-1] == (width,) + (0,) * (width - 1)
            for before, after in zip(witness, witness[1:]):
                first, carry = gate(before[0], before[1])
                second, _ = gate(carry, before[2])
                assert (first, second) == after[:2]
        for following in range(2, width):
            if 5 <= heights[-1] + following <= width + 2:
                pending.append(heights + (following,))
    for duration, count in enumerate(expected):
        assert root_two_column_count(width, duration) == count
        assert root_two_column_count(width, duration, modulus=7) == count % 7


def test_partial_relation_is_not_a_canonical_return_test():
    assert root_two_column_count(4, 6) == 1
    assert root_two_column_count(4, 11) == 1
    witness = two_column_witness(4, (4, 2, 3, 2))
    assert any(sweep(before) != after for before, after in zip(witness, witness[1:]))
    assert reference_count(4)["period"] == 6


@pytest.mark.parametrize("reduced_width", range(1, 8))
def test_paired_map_is_a_complete_first_return_on_catalan_section(reduced_width):
    images = set()
    for reduced in states(reduced_width):
        physical = paired_decode(reduced)
        following, duration = paired_return(reduced)
        assert catalan(following)
        images.add(following)
        state = physical
        assert paired_at(reduced, 0) == physical
        for time in range(1, duration + 1):
            state = sweep(state)
            assert paired_at(reduced, time) == state
            in_section = state[0] >= 3 and state[1:3] == (0, 0)
            assert in_section == (time == duration)
        assert state == paired_decode(following)
    assert images == set(states(reduced_width))


@pytest.mark.parametrize("reduced_width", range(1, 8))
def test_triple_zero_invariant_and_reduced_state_space(reduced_width):
    images = set()
    for reduced in states(reduced_width):
        physical = triple_decode(reduced)
        following, duration = triple_return(reduced)
        assert duration == reduced[0] + 5
        assert catalan(physical) and catalan(following)
        images.add(following)
        state = physical
        for _ in range(duration):
            state = sweep(state)
        assert state == triple_decode(following)
    assert images == set(states(reduced_width))


@pytest.mark.parametrize("width", range(3, 21))
def test_canonical_counts_and_honest_budget(width):
    result = paired_count(width)
    assert result["status"] == "complete"
    assert all(result[key] == value for key, value in reference_count(width).items())
    if result["paired_blocks"] > 1:
        assert paired_count(width, max_blocks=1)["status"] == "block_limit"


def test_induced_permutation_does_not_close_as_a_power_of_original_sweep():
    # A_3 has one five-cycle, so every power has only cycles of size one or five.
    root = (3, 0, 0)
    other, _ = paired_return(root)
    assert other == (2, 0, 1)
    assert paired_return(other)[0] == root
    assert other != root
