"""Faithful arithmetic temporal relations crossing repeated physical resets.

A supplied first-edge reset-payload word determines the first two cell
histories. A supplied binary choice word determines the next cell and its
chronological payload demands. These are relations, not a canonical
history generator: the next physical column must still satisfy every
demand, including demands of zero payload.
"""

from dataclasses import dataclass
from collections import Counter

from boundary_input_blocks import Word
from snaperz import sweep
from weighted_return import injection_power


@dataclass(frozen=True)
class ResetHistory:
    """A positive RLE reset-payload motif, repeated without expansion.

    Time zero is just BEFORE a first-edge reset. An interval with payload
    b lasts b+1 sweeps. The next payload is read cyclically in the motif.
    """

    payloads: Word
    repetitions: int = 1

    def __post_init__(self):
        if not self.payloads.length or any(b < 1 for b, _ in self.payloads.runs):
            raise ValueError("nonempty positive reset payload word required")
        if not isinstance(self.repetitions, int) or self.repetitions < 1:
            raise ValueError("positive integer repetition count required")

    @property
    def period_intervals(self):
        return self.payloads.length

    @property
    def period_time(self):
        return self.payloads.total + self.payloads.length

    @property
    def length(self):
        return self.period_time * self.repetitions

    def payload(self, interval):
        return self.payloads.at(interval % self.period_intervals)

    def locate(self, time):
        """Return (interval index, offset, current payload, next payload)."""
        if not 0 <= time <= self.length:
            raise ValueError("time outside supplied reset history")
        lap, remainder = divmod(time, self.period_time)
        index = lap * self.period_intervals
        for value, count in self.payloads.runs:
            duration = count * (value + 1)
            if remainder < duration:
                inside, offset = divmod(remainder, value + 1)
                index += inside
                return index, offset, value, self.payload(index + 1)
            remainder -= duration
            index += count
        raise AssertionError("unreachable")

    def interval_start(self, interval):
        if not 0 <= interval <= self.period_intervals * self.repetitions:
            raise ValueError("interval outside supplied history")
        lap, remainder = divmod(interval, self.period_intervals)
        time = lap * self.period_time
        for value, count in self.payloads.runs:
            used = min(remainder, count)
            time += used * (value + 1)
            remainder -= used
            if not remainder:
                break
        return time

    def first_two(self, time):
        _, offset, current, following = self.locate(time)
        if offset == 0:
            return 1, current
        if offset == 1:
            return current + 1, 0
        return current + 2 - offset, following

    def flux(self, edge, time):
        if not 0 <= time < self.length:
            raise ValueError("event outside supplied history")
        _, offset, current, following = self.locate(time)
        if edge == 0:
            return -current if offset == 0 else 1
        if edge == 1:
            return 0 if offset == 0 else 1 - following if offset == 1 else 1
        raise ValueError("only the first two edges are determined")

    def third_demand(self, time):
        """Required third occupancy BEFORE this sweep; None means no demand."""
        if not 0 <= time < self.length:
            raise ValueError("event outside supplied history")
        _, offset, _, following = self.locate(time)
        return following - 1 if offset == 1 else None

    def prefix_flux(self, edge, time):
        first, second = self.first_two(time)
        if edge == 0:
            return 1 - first
        if edge == 1:
            return 1 + self.payload(0) - first - second
        raise ValueError("only the first two edges are determined")

    def boundary_indices(self):
        """All places a two-step symbol predicate can change in an RLE word."""
        indices = {0}
        index = 0
        for _, count in self.payloads.runs:
            for delta in range(-2, 3):
                indices.add((index + delta) % self.period_intervals)
            index += count
            for delta in range(-2, 3):
                indices.add((index + delta) % self.period_intervals)
        return sorted(indices)

    def closed_three_mass(self):
        """Return the mass of an exact terminal three-cell closure, or None."""
        mass = self.payload(0) + self.payload(1)
        if any(self.payload(i) + self.payload(i + 1) != mass
               for i in self.boundary_indices()):
            return None
        return mass

    def closed_three(self, time):
        mass = self.closed_three_mass()
        if mass is None:
            raise ValueError("third-column terminal demands do not close")
        pair = self.first_two(time)
        return pair + (mass - sum(pair),)

    def json(self):
        return {"payload_runs": self.payloads.json(), "repetitions": self.repetitions,
                "period_intervals": self.period_intervals,
                "period_time": self.period_time, "length": self.length,
                "stored_runs": len(self.payloads.runs)}


@dataclass(frozen=True)
class ThirdColumnLift:
    """One exact physical temporal lift, retaining fourth-column demands.

    For an active interval b_j>=2, choice 1 loads C=b_(j+2)-1 at its
    primary reset and later decrements; choice 0 loads zero and later
    resets again, demanding C-1. Inactive intervals b_j=1 have no choice.
    """

    history: ResetHistory
    choices: Word

    def __post_init__(self):
        if self.choices.length != self.history.period_intervals:
            raise ValueError("one choice per motif interval required")
        if any(value not in (0, 1) for value, _ in self.choices.runs):
            raise ValueError("binary choices required")
        if any((self.history.payload(i) == 1) != (self.history.payload(i + 2) == 1)
               for i in self.history.boundary_indices()):
            raise ValueError("one-payload class must be invariant under a two-interval shift")

    def choice(self, interval):
        return self.choices.at(interval % self.history.period_intervals)

    def third(self, time):
        index, offset, current, following = self.history.locate(time)
        if offset == 0:
            if self.history.payload(index - 1) == 1:
                return 0
            return following if self.choice(index - 1) else 1
        if offset == 1:
            return following - 1
        if offset == 2:
            return 0
        target = self.history.payload(index + 2) - 1
        return target + 1 if self.choice(index) else 1

    def state(self, time):
        return self.history.first_two(time) + (self.third(time),)

    def flux(self, time):
        if not 0 <= time < self.history.length:
            raise ValueError("event outside supplied history")
        index, offset, _, following = self.history.locate(time)
        if offset == 0:
            if self.history.payload(index - 1) == 1:
                return 0
            return 1 if self.choice(index - 1) else 2 - following
        if offset == 1:
            return 0
        if offset == 2:
            return 1 - self.history.payload(index + 2) if self.choice(index) else 0
        return 1

    def fourth_demand(self, time):
        if not 0 <= time < self.history.length:
            raise ValueError("event outside supplied history")
        index, offset, _, following = self.history.locate(time)
        if offset == 0:
            if self.history.payload(index - 1) >= 2 and not self.choice(index - 1):
                return following - 2
            return None
        if offset == 2:
            return self.history.payload(index + 2) - 1 if self.choice(index) else 0
        return None

    def prefix_flux(self, time):
        return sum(self.state(0)) - sum(self.state(time))

    def json(self):
        return {"history": self.history.json(), "choice_runs": self.choices.json(),
                "initial_three_cells": list(self.state(0)),
                "stored_runs": len(self.history.payloads.runs) + len(self.choices.runs)}


@dataclass(frozen=True)
class PairedResetHistory:
    """Canonical-compatible four-column relation, without a branch word.

    Heights H>=4 parameterize pairs of first-edge reset intervals whose
    payloads are H-1 then 1. The third cell takes the canonical split
    branch. Time zero is before the reset creating height H, one sweep
    before the section (H,0,0,0,...). Each pair lasts H+2 sweeps.
    """

    heights: Word
    repetitions: int = 1

    def __post_init__(self):
        if not self.heights.length or any(h < 4 for h, _ in self.heights.runs):
            raise ValueError("nonempty height word with H>=4 required")
        if not isinstance(self.repetitions, int) or self.repetitions < 1:
            raise ValueError("positive integer repetition count required")

    @property
    def period_time(self):
        return self.heights.total + 2 * self.heights.length

    @property
    def length(self):
        return self.repetitions * self.period_time

    def height(self, interval):
        return self.heights.at(interval % self.heights.length)

    def locate(self, time):
        if not 0 <= time <= self.length:
            raise ValueError("time outside supplied paired history")
        lap, remainder = divmod(time, self.period_time)
        index = lap * self.heights.length
        for value, count in self.heights.runs:
            duration = count * (value + 2)
            if remainder < duration:
                inside, offset = divmod(remainder, value + 2)
                index += inside
                return index, offset, value, self.height(index + 1)
            remainder -= duration
            index += count
        raise AssertionError("unreachable")

    def state(self, time):
        _, offset, height, following = self.locate(time)
        if offset == 0:
            first, second = 1, height - 1
        elif offset == 1:
            first, second = height, 0
        elif offset < height:
            first, second = height + 1 - offset, 1
        elif offset == height:
            first, second = 1, 1
        else:
            first, second = 2, 0
        third = 0 if offset <= 2 else 1 if offset <= height else following - 2
        fourth = following - 3 if 4 <= offset <= height else 0
        return first, second, third, fourth

    def flux(self, time):
        if not 0 <= time < self.length:
            raise ValueError("event outside supplied history")
        _, offset, height, following = self.locate(time)
        if offset == 3:
            return 4 - following
        return int(4 <= offset < height)

    def fifth_demand(self, time):
        if not 0 <= time < self.length:
            raise ValueError("event outside supplied history")
        _, offset, _, following = self.locate(time)
        return following - 4 if offset == 3 else None

    def prefix_flux(self, time):
        return self.height(0) - sum(self.state(time))

    def boundary_indices(self):
        indices = {0}
        index = 0
        for _, count in self.heights.runs:
            for delta in range(-2, 3):
                indices.add((index + delta) % self.heights.length)
            index += count
            for delta in range(-2, 3):
                indices.add((index + delta) % self.heights.length)
        return sorted(indices)

    def fifth_parity_compatible(self):
        """Necessary zero-versus-positive fifth-cell condition, not sufficiency."""
        return all((self.height(i) == 4) == (self.height(i + 2) == 4)
                   for i in self.boundary_indices())

    def closed_five_mass(self):
        mass = self.height(0) + self.height(1) - 4
        if any(self.height(i) + self.height(i + 1) != mass + 4
               for i in self.boundary_indices()):
            return None
        return mass

    def closed_five(self, time):
        mass = self.closed_five_mass()
        if mass is None:
            raise ValueError("terminal fifth-column demands do not close")
        prefix = self.state(time)
        return prefix + (mass - sum(prefix),)

    def json(self):
        return {"height_runs": self.heights.json(), "repetitions": self.repetitions,
                "period_time": self.period_time, "length": self.length,
                "stored_runs": len(self.heights.runs),
                "fifth_parity_compatible": self.fifth_parity_compatible(),
                "closed_five_mass": self.closed_five_mass()}


def canonical_history(width, max_sweeps=100000):
    """Small diagnostic only: extract supplied histories from a literal lap."""
    if width < 4:
        raise ValueError("at least four cells required to extract the third-cell choice")
    root = (width,) + (0,) * (width - 1)
    orbit = []
    current = root
    for _ in range(max_sweeps):
        orbit.append(current)
        current = sweep(current)
        if current == root:
            break
    else:
        return {"width": width, "status": "work_limit", "max_sweeps": max_sweeps}
    period = len(orbit)
    resets = [i for i, state in enumerate(orbit) if state[0] == 1]
    payloads = tuple(orbit[t][1] for t in resets)
    history = ResetHistory(Word.symbols(payloads))
    assert history.period_time == period
    choices = []
    for j, (time, payload) in enumerate(zip(resets, payloads)):
        if payload == 1:
            choices.append(0)
            continue
        primary_demand = orbit[(time + 2) % period][3]
        target = payloads[(j + 2) % len(payloads)] - 1
        assert primary_demand in (0, target)
        choices.append(int(primary_demand == target))
    lift = ThirdColumnLift(history, Word.symbols(choices))
    start = resets[0]
    for time in range(period):
        physical = orbit[(start + time) % period]
        assert lift.state(time) == physical[:3]
        demand = lift.fourth_demand(time)
        assert demand is None or demand == physical[3]
    active = [choice for payload, choice in zip(payloads, choices) if payload >= 2]
    return {"width": width, "status": "verified_literal_lap", "period": period,
            "reset_intervals": len(payloads), "payload_runs": len(history.payloads.runs),
            "active_choices": len(active), "carry_choices": sum(active),
            "split_choices": len(active) - sum(active),
            "active_choice_runs": len(Word.symbols(active).runs),
            "scope": "history extracted by enumeration; not a fast canonical counter"}


def five_zero_window(state):
    """Exact finite physical response, with two proved guarded families.

    The first cell here is the physical fifth cell. It receives zero flux
    for five sweeps. The whole supplied suffix is retained, including the
    sixth cell and its actual later neighbors; no boundary is overwritten.
    """
    state = tuple(state)
    if len(state) < 2 or any(a < 0 for a in state):
        raise ValueError("at least two nonnegative suffix cells required")
    original = state
    pattern = []
    fluxes = []
    payloads = []
    second_fluxes = []
    next_demands = []
    states = [state]
    for _ in range(5):
        first, second = state[:2]
        pattern.append("R" if first == 1 else "F" if first >= 2 else "Z")
        fluxes.append(-second if first == 1 else int(first >= 2))
        payloads.append(second if first == 1 else None)
        if len(state) >= 3:
            before_second = second + fluxes[-1]
            second_fluxes.append(-state[2] if before_second == 1 else int(before_second >= 2))
            next_demands.append(state[2] if before_second == 1 else None)
        state = sweep(state)
        states.append(state)
    kind = "unclassified"
    expected_target = None
    if len(original) >= 3 and original[:2] == (1, 1) and original[2] >= 1:
        kind = "RFRFF"
        expected_target = sweep(original[2:])[0]
        assert tuple(fluxes) == (-1, 1, -expected_target - 1, 1, 1)
        assert tuple(second_fluxes) == (0, -expected_target, 0, 0, 1)
        assert tuple(next_demands) == (None, expected_target, None, 0, None)
        transformed = sweep(original[2:])
        expected_state = (expected_target,) + injection_power(
            (0, 0) + sweep(sweep(transformed[1:])), 2)
        assert state == expected_state
    elif len(original) >= 3 and original[0] == 3 and original[1] in (0, 1) and original[2] == 0:
        kind = "FFRFR"
        injected = injection_power(original[1:], 2)
        expected_target = 2 + sweep(injected[1:])[0]
        assert tuple(fluxes) == (1, 1, -1, 1, 1 - expected_target)
        assert tuple(second_fluxes) == (original[1], 1, 0, 2 - expected_target, 0)
        assert tuple(next_demands) == (0 if original[1] == 0 else None,
                                      None, None, expected_target - 2, None)
        last_injection = injection_power((0,) + sweep(injected[1:]), 1)
        expected_state = (expected_target, 0) + sweep(last_injection[1:])
        assert state == expected_state
    if kind != "unclassified":
        assert "".join(pattern) == kind
        assert state[0] == expected_target
    return {"kind": kind, "pattern": "".join(pattern),
            "endpoint": state, "states": tuple(states),
            "fluxes": tuple(fluxes), "payload_demands": tuple(payloads),
            "second_fluxes": tuple(second_fluxes),
            "next_column_demands": tuple(next_demands),
            "target_first": expected_target}


def canonical_window_certificate():
    """Universal canonical window entrances from the eight-zero invariant.

    The parent certificate includes arbitrary nonnegative and terminal
    suffixes. At time u+1 of a Q excursion, the physical state is
    (1,c+1,J^u(0,A z)). Only the two indicated section phases have active
    fifth-cell unit runs in an eight-Q canonical block.
    """
    from prefix_return_induction import (
        ZERO, add, eight_zero_certificate, prefix_injections, prefix_sweep,
    )
    windows = []
    for phase, expected in ((0, ((1, 1),) * 4),
                            (4, ((3, 3), (1, 1), ZERO, ZERO))):
        u, c, *z = eight_zero_certificate()[phase]
        tail = prefix_injections((ZERO,) + prefix_sweep(z), u)
        physical = ((1, 1), add(c, 1)) + tail
        assert physical[4:8] == expected
        windows.append({"section_phase": phase,
                        "physical_prefix_intervals": physical,
                        "fifth_cell_entrance": physical[4:8],
                        "window_kind": "RFRFF" if phase == 0 else "FFRFR"})
    return {"status": "universal_for_canonical_width_at_least_nine",
            "proof": "sound eight-zero interval certificate plus within-return identity",
            "windows": windows}


def canonical_five_windows(width, max_sweeps=1000000):
    """Small-memory diagnostic, still scanning literal canonical sweeps."""
    if width < 6:
        raise ValueError("at least six cells required")
    root = (width,) + (0,) * (width - 1)
    state = root
    pending = []
    period = None
    patterns = Counter()
    entrances = Counter()
    mismatches = []
    time = 0
    while time <= max_sweeps + width + 5:
        if period is None and state[0] == 1 and state[1] >= 4:
            height = state[1] + 1
            pending.append({"start": time + height, "height": height})
        keep = []
        for item in pending:
            if time == item["start"]:
                response = five_zero_window(state[4:])
                patterns[response["pattern"]] += 1
                entrances[state[4:8]] += 1
                if width >= 7 and response["kind"] == "unclassified":
                    if len(mismatches) < 5:
                        mismatches.append({"time": time, "height": item["height"],
                                           "state": list(state), "response": response})
            else:
                keep.append(item)
        pending = keep
        if period is not None and not pending:
            break
        if period is None and time >= max_sweeps:
            return {"width": width, "status": "work_limit", "max_sweeps": max_sweeps}
        state = sweep(state)
        time += 1
        if period is None and state == root:
            period = time
    assert period is not None and not pending
    return {"width": width, "status": "literal_window_audit", "period": period,
            "patterns": dict(patterns),
            "entrances": [{"prefix": list(prefix), "count": count}
                          for prefix, count in entrances.items()],
            "guard_counterexamples": mismatches,
            "scope": "diagnostic literal pass; no sweep-count acceleration"}


def audit():
    huge = 10**30
    history = ResetHistory(Word(((2, huge), (7, huge + 1))), huge + 3)
    choices = Word(((0, huge), (1, huge + 1)))
    lift = ThirdColumnLift(history, choices)
    probe_times = (0, 1, 2, 3 * huge - 1, 3 * huge,
                   history.period_time - 1, history.period_time, history.length - 1)
    probes = []
    for time in probe_times:
        demand = lift.fourth_demand(time)
        supplied = 19 if demand is None else demand
        next_state = sweep(lift.state(time) + (supplied,))
        assert next_state[:3] == lift.state(time + 1)
        assert next_state[3] - supplied == lift.flux(time)
        probes.append({"time": time, "state": list(lift.state(time)),
                       "flux": lift.flux(time), "fourth_demand": demand})
    paired = PairedResetHistory(Word(((5, huge), (7, huge + 1))), huge + 3)
    five_closed = PairedResetHistory(Word.symbols((huge, 4)), huge + 3)
    for time in (0, 1, 3, paired.period_time - 1, paired.length - 1):
        demand = paired.fifth_demand(time)
        supplied = 19 if demand is None else demand
        after = sweep(paired.state(time) + (supplied,))
        assert after[:4] == paired.state(time + 1)
        assert after[4] - supplied == paired.flux(time)
    return {"status": "conditional physical temporal relations, not canonical closure",
            "multiscale_example": lift.json(), "checked_probes": probes,
            "four_column_multiscale": paired.json(),
            "terminal_five_cell_closure": five_closed.json(),
            "canonical_window_certificate": canonical_window_certificate(),
            "canonical_audit": [canonical_history(width) for width in range(4, 17)],
            "canonical_five_windows": [canonical_five_windows(width)
                                       for width in (6, 7, 8, 31, 35, 50)]}


if __name__ == "__main__":
    import json
    print(json.dumps(audit(), indent=2))
