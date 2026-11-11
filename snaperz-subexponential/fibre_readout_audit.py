"""Reproducible physical witnesses for the hidden-fibre information bound."""

import hashlib
from itertools import product
import json

from fibre_readout import PackedFibre, profile_bound
from mass_prefix import partial_sweep, project
from snaperz import sweep


def digest(value):
    return hashlib.sha256(repr(value).encode()).hexdigest()


def observed_readout(packed):
    """Replay the real dynamics; use formulas only as comparison oracles."""
    current = packed.physical_at(0)
    history, decisions = [], []
    for time in range(packed.length + 1):
        retained = project(current, packed.retained)
        assert current == packed.physical_at(time)
        assert retained == packed.projected_at(time)
        history.append((current[0], retained))
        if time == packed.length:
            break
        ordinary, held = sweep(retained), partial_sweep(retained)
        assert ordinary != held
        current = sweep(current)
        following = project(current, packed.retained)
        assert following in (ordinary, held)
        decisions.append(int(following == ordinary))
    assert tuple(decisions) == tuple(packed.control(i) for i in range(packed.length))
    return tuple(history), tuple(decisions), current


def exhaustive(length):
    retained, removed = length + 2, length
    groups = [{} for _ in range(length + 1)]
    endpoints = set()
    for bits in product((0, 1), repeat=length):
        packed = PackedFibre.from_bits(retained, removed, bits)
        history, decisions, final = observed_readout(packed)
        assert decisions == bits
        endpoints.add(history[-1][1])
        for time in range(length + 1):
            group = groups[time].setdefault(history[:time + 1], [])
            group.append(bits)
    multiplicities = []
    for time, histories in enumerate(groups):
        sizes = {len(words) for words in histories.values()}
        assert len(histories) == 1 << time
        assert sizes == {1 << (length - time)}
        both_next = time < length and all(
            {bits[time] for bits in words} == {0, 1} for words in histories.values())
        if time < length:
            assert both_next
        multiplicities.append({"time": time, "observed_histories": len(histories),
                               "completions_per_history": next(iter(sizes)),
                               "both_next_choices_for_every_history": both_next})
    assert len(endpoints) == 1 << length
    return {**profile_bound(retained, removed),
            "enumerated_completions": 1 << length,
            "distinct_literal_endpoints": len(endpoints),
            "history_multiplicities": multiplicities,
            "literal_physical_sweeps": length * (1 << length),
            "literal_physical_gates": length * (1 << length) * (retained + removed - 1)}


def sample(retained, removed):
    bound = profile_bound(retained, removed)
    length = bound["readout_steps"]
    bits = tuple(int((i * i + 3 * i + 1) % 7 < 3) for i in range(length))
    packed = PackedFibre.from_bits(retained, removed, bits)
    history, decisions, final = observed_readout(packed)
    assert decisions == bits
    ones = PackedFibre(retained, removed, (1 << length) - 1)
    canonical = (packed.width,) + (0,) * (packed.width - 1)
    for _ in range(removed + 1):
        canonical = sweep(canonical)
    assert canonical == ones.physical_at(0)
    return {**bound, "enumerated_completions": 1,
            "packed_code_bit_length": packed.code.bit_length(),
            "packed_code_hex": hex(packed.code),
            "initial_state_sha256": digest(packed.physical_at(0)),
            "final_state_sha256": digest(final),
            "observed_history_sha256": digest(history),
            "literal_physical_sweeps": length,
            "literal_physical_gates": length * (packed.width - 1),
            "canonical_all_one_checkpoint_sweeps": removed + 1,
            "canonical_all_one_checkpoint_gates": (removed + 1) * (packed.width - 1),
            "full_profile_catalogue_built": False}


def audit():
    small = [exhaustive(length) for length in range(1, 10)]
    large = [sample(m, k) for m, k in ((32, 30), (32, 100), (128, 64),
                                      (256, 254), (1024, 1022))]
    left, right = PackedFibre(6, 4, 0), PackedFibre(6, 4, 8)
    left_history, _, _ = observed_readout(left)
    right_history, _, _ = observed_readout(right)
    assert left_history[:4] == right_history[:4]
    assert left_history[4] != right_history[4]
    assert 3**39 < 2**62
    rows = small + large
    return {
        "scope": "uniform predictive information bound; no canonical counting-time lower bound",
        "exact_entropy_certificate": {"3^39": 3**39, "2^62": 2**62,
                                       "fixed_length_bits_strictly_greater_than": "r/13"},
        "exhaustive_readouts": small,
        "packed_samples": large,
        "same_history_different_next_choice": {
            "left_initial": left.physical_at(0), "right_initial": right.physical_at(0),
            "common_history": left_history[:4],
            "left_next": left_history[4], "right_next": right_history[4]},
        "work": {
            "literal_physical_readout_sweeps": sum(row["literal_physical_sweeps"] for row in rows) + 8,
            "literal_physical_readout_gates": sum(row["literal_physical_gates"] for row in rows) + 72,
            "canonical_checkpoint_sweeps": sum(row["canonical_all_one_checkpoint_sweeps"] for row in large),
            "canonical_checkpoint_gates": sum(row["canonical_all_one_checkpoint_gates"] for row in large),
            "complete_physical_laps_enumerated": 0,
            "large_width_profile_catalogues_enumerated": 0,
            "readout_verification": "also compares A/P projected successors and closed formulas at every step",
        },
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
