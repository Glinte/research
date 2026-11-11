"""A global sweep invariant from the eventual surviving Catalan prefix.

This is an exact discovery/verification evaluator, not a fast membership
oracle. All states and sweep work in its memoized functional graph are
charged. A budget exception conveys no conclusion about the input.
"""

from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from scalar_counter import _advance, streaming_count
from snaperz import states, sweep
from template_synthesis import prefix_color


class ErasureLimit(Exception):
    pass


def erase_step(state):
    if not state:
        return ()
    after = sweep(state)
    return after[:-1] if after[-1] == 1 else after


class ErasureClassifier:
    def __init__(self, max_states=2000000):
        self.cache = {(): (0, 0)}  # (eventual width, time to empty or None)
        self.max_states = max_states
        self.sweeps = self.gates = 0

    def classify(self, state):
        initial, state = tuple(state), tuple(state)
        path, seen = [], {}
        while state not in self.cache and state not in seen:
            if len(self.cache) + len(path) >= self.max_states:
                raise ErasureLimit("erasure graph budget exhausted; no membership conclusion")
            seen[state] = len(path)
            path.append(state)
            self.sweeps += 1
            self.gates += len(state)-1
            state = erase_step(state)
        if state not in self.cache:
            start = seen[state]
            for item in path[start:]:
                assert len(item) == len(state)
                self.cache[item] = (len(state), None)
            path = path[:start]
        core, depth = self.cache[state]
        for item in reversed(path):
            depth = None if depth is None else depth + 1
            self.cache[item] = core, depth
        return self.cache[initial]

    def statistics(self):
        return {"stored_states": len(self.cache), "literal_sweeps": self.sweeps,
                "literal_gate_evaluations": self.gates}


def erodible_witness(bits, seed=(4, 0, 0, 0)):
    """Two injective, disjoint branches per two added cells.

    Both preserve erodibility; from the default seed both also preserve
    the old chi=eta=0 root restriction. No family enumeration is needed.
    """
    state = tuple(seed)
    for bit in bits:
        if bit not in (0, 1):
            raise ValueError("binary branch choices required")
        state += (1, 1)
        if bit:
            state = inverse_sweep(state)
    return state


def decode_erodible_witness(state, rounds):
    state, bits = tuple(state), []
    for _ in range(rounds):
        bit = int(state[-1] == 0)
        if bit:
            state = sweep(state)
        if state[-2:] != (1, 1):
            raise ValueError("state outside the supplied witness family")
        bits.append(bit)
        state = state[:-2]
    return state, tuple(reversed(bits))


def root_erasure(n, max_sweeps=1000000):
    """Constant-state-storage evaluator; root termination has a separate proof."""
    state, elapsed, gates, deletions = [n] + [0]*(n-1), 0, 0, []
    while state and elapsed < max_sweeps:
        gates += len(state)-1
        _advance(state)
        elapsed += 1
        if state[-1] == 1:
            state.pop()
            deletions.append(elapsed)
    return {"width": n, "status": "complete" if not state else "sweep_limit",
            "elapsed_sweeps": elapsed, "remaining_width": len(state),
            "literal_gate_evaluations": gates, "deletion_times": deletions}


def audit(max_width=12):
    from cubic_boolean_invariants import second_color
    classifier = ErasureClassifier()
    rows = []
    for n in range(1, max_width+1):
        counts, erodible, root_color, root_joint = {}, 0, 0, 0
        for state in states(n):
            core, depth = classifier.classify(state)
            assert classifier.classify(sweep(state))[0] == core
            if state[-1] == 1:
                assert classifier.classify(state[:-1])[0] == core
            counts[core] = counts.get(core, 0) + 1
            erodible += core == 0
            if n >= 3:
                root_color += core == 0 and prefix_color(state[:3]) == 0
            if n >= 4:
                root_joint += core == 0 and prefix_color(state[:3]) == 0 and second_color(state) == 0
        root = (n,) + (0,)*(n-1)
        core, depth = classifier.classify(root)
        assert core == 0 and depth <= streaming_count(n)["period"]
        rows.append({"width": n, "eventual_width_counts": counts,
                     "erodible_states": erodible, "erodible_in_chi_zero": root_color if n >= 3 else None,
                     "erodible_in_joint_root_level": root_joint if n >= 4 else None,
                     "root_erasure_time": depth})
    witness_records = []
    for rounds in range(1, 9):
        values = set()
        for bits in product((0, 1), repeat=rounds):
            state = erodible_witness(bits)
            assert decode_erodible_witness(state, rounds) == ((4, 0, 0, 0), bits)
            assert prefix_color(state[:3]) == second_color(state) == 0
            # The all-length closure proof supplies membership. Literal
            # membership checks stay within the separately enumerated domain.
            if len(state) <= max_width:
                assert classifier.classify(state)[0] == 0
            values.add(state)
        assert len(values) == 1 << rounds
        witness_records.append({"width": 4+2*rounds, "distinct_states": len(values)})
    return {"invariant": "eventual width under sweep followed by deletion of a terminal one",
            "finite_domain_audit": rows, "classifier_work": classifier.statistics(),
            "exponential_root_level_witnesses": witness_records,
            "streaming_root_samples": [root_erasure(n) for n in (17, 33, 65, 66, 96, 128)],
            "limitations": ["membership evaluation enumerates erasure trajectories",
                            "the erodible root domain, even inside the known joint root color, remains exponential",
                            "root erasure time is a lower bound, not the primitive period or pulse count",
                            "finite stopping-time patterns are not extrapolated"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--max-width", type=int, default=12)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_width), indent=2) + "\n")
