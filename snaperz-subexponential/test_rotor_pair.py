import pytest

from arrival_threshold import SwitchGraph
from rotor_pair import fixed_mass_gate, invoke
from snaperz import sweep


@pytest.mark.parametrize('mass', range(2, 129))
def test_every_memory_mask_performs_the_pair_gate(mass):
    gate = fixed_mass_gate(mass)
    assert len(gate.graph.even) == (mass - 1).bit_length()
    decoded = set()
    for phase in range(1 << len(gate.weights)):
        before = gate.decode(phase)
        decoded.add(before)
        sink, after = invoke(gate.graph, phase)
        assert sink == -1
        assert gate.decode(after) == sweep(before)
    assert decoded == {(a, mass - a) for a in range(1, mass + 1)}


@pytest.mark.parametrize('mass', [2, 3, 5, 6, 7, 8, 9, 16, 23, 31, 32, 65])
def test_initialization_and_repeated_calls_without_reset(mass):
    gate = fixed_mass_gate(mass)
    for a in range(1, mass + 1):
        pair = (a, mass - a)
        phase = gate.encode(*pair)
        assert gate.decode(phase) == pair
        for _ in range(2 * mass + 1):
            pair = sweep(pair)
            sink, phase = invoke(gate.graph, phase)
            assert sink == -1
            assert gate.decode(phase) == pair


def test_reset_branch_can_change_the_encoding_on_return():
    gate = fixed_mass_gate(5)
    phase = 0
    masks = [phase]
    pairs = [gate.decode(phase)]
    for _ in range(5):
        sink, phase = invoke(gate.graph, phase)
        assert sink == -1
        masks.append(phase)
        pairs.append(gate.decode(phase))
    assert masks == [0, 1, 6, 7, 5, 3]
    assert pairs == [(1, 4), (5, 0), (4, 1), (3, 2), (2, 3), (1, 4)]


@pytest.mark.parametrize('bits', [10, 32, 64, 127, 256])
def test_large_binary_initialization_without_enumeration(bits):
    from random import Random

    rng = Random(bits)
    for mass in [1 << bits, (1 << bits) - 1, (1 << (bits - 1)) + 1,
                 rng.randrange(1 << (bits - 1), 1 << bits)]:
        gate = fixed_mass_gate(mass)
        for a in [1, 2, mass // 2, mass - 1, mass, rng.randrange(1, mass + 1)]:
            assert gate.decode(gate.encode(a, mass - a)) == (a, mass - a)


def test_reference_invocation_detects_a_trap():
    assert invoke(SwitchGraph((0,), (0,)), 0) == (None, 0)


@pytest.mark.parametrize('mass', [0, 1, -1, 2.5, True])
def test_invalid_mass(mass):
    with pytest.raises(ValueError):
        fixed_mass_gate(mass)


def test_invalid_pair_and_memory():
    gate = fixed_mass_gate(5)
    for pair in [(0, 5), (1, 3), (6, -1), (1.0, 4)]:
        with pytest.raises(ValueError):
            gate.encode(*pair)
    for phase in [-1, 8, 1.0, True]:
        with pytest.raises(ValueError):
            gate.decode(phase)
        with pytest.raises(ValueError):
            invoke(gate.graph, phase)
