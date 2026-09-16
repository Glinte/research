"""Arithmetic responses to prescribed Snaperz boundary inputs.

guarded_drive and positive_drive retain the physical sweep and inject
specified amounts at its first cell. The other functions implement an
explicitly different open carry-chain model with complete timed outputs.

The chain retains each gate's LEFT output at that processor and passes its
RIGHT output onward. A physical closed sweep has different next-tick
memory wiring; see boundary-input-blocks.md. No canonical count is claimed.

Both constant runs and repeated run-length words are accelerated. The
proof of the uniform width bound uses reset-or-add state updates, not
empirical cycle detection.
"""

from dataclasses import dataclass

from snaperz import sweep
from weighted_return import injection_power


@dataclass(frozen=True)
class Word:
    """A timed word in canonical run-length form (value, positive count)."""

    runs: tuple

    def __post_init__(self):
        clean = []
        for value, count in self.runs:
            if not isinstance(value, int) or not isinstance(count, int):
                raise ValueError("integer symbols and run lengths required")
            if value < 0 or count < 0:
                raise ValueError("nonnegative symbols and run lengths required")
            if count == 0:
                continue
            if clean and clean[-1][0] == value:
                clean[-1] = value, clean[-1][1] + count
            else:
                clean.append((value, count))
        object.__setattr__(self, "runs", tuple(clean))

    @classmethod
    def symbols(cls, values):
        return cls(tuple((value, 1) for value in values))

    @property
    def length(self):
        return sum(count for _, count in self.runs)

    @property
    def total(self):
        return sum(value * count for value, count in self.runs)

    def at(self, time):
        if not 0 <= time < self.length:
            raise IndexError("time outside word")
        for value, count in self.runs:
            if time < count:
                return value
            time -= count
        raise AssertionError("unreachable")

    def prefix_sum(self, length):
        if not 0 <= length <= self.length:
            raise ValueError("prefix outside word")
        total = 0
        for value, count in self.runs:
            used = min(length, count)
            total += value * used
            length -= used
            if not length:
                break
        return total

    def prefix_min_excess(self, length=None):
        """min over 1<=t<=length of sum_{s<=t}(symbol_s - 1)."""
        length = self.length if length is None else length
        if not 0 <= length <= self.length:
            raise ValueError("prefix outside word")
        minimum = None
        running = 0
        for value, count in self.runs:
            used = min(length, count)
            if not used:
                break
            delta = value - 1
            candidate = running + delta * (used if delta < 0 else 1)
            minimum = candidate if minimum is None else min(minimum, candidate)
            running += delta * used
            length -= used
        return minimum

    def json(self):
        return [list(run) for run in self.runs]


@dataclass(frozen=True)
class PeriodicStream:
    """Explicit transient periods, followed by a repeated compressed word."""

    prefix: tuple
    tail: Word
    repetitions: int

    def __post_init__(self):
        if self.repetitions < 0:
            raise ValueError("negative repeat count")
        if self.tail.length == 0:
            raise ValueError("nonempty period required")
        if any(word.length != self.tail.length for word in self.prefix):
            raise ValueError("all periods must have the same duration")
        prefix = list(self.prefix)
        repetitions = self.repetitions
        while prefix and prefix[-1] == self.tail:
            prefix.pop()
            repetitions += 1
        object.__setattr__(self, "prefix", tuple(prefix))
        object.__setattr__(self, "repetitions", repetitions)

    @classmethod
    def power(cls, word, repetitions):
        return cls((), word, repetitions)

    @property
    def length(self):
        return (len(self.prefix) + self.repetitions) * self.tail.length

    @property
    def total(self):
        return sum(word.total for word in self.prefix) + self.repetitions * self.tail.total

    @property
    def stored_runs(self):
        return sum(len(word.runs) for word in self.prefix) + len(self.tail.runs)

    def at(self, time):
        if not 0 <= time < self.length:
            raise IndexError("time outside stream")
        period, offset = divmod(time, self.tail.length)
        word = self.prefix[period] if period < len(self.prefix) else self.tail
        return word.at(offset)

    def prefix_sum(self, length):
        if not 0 <= length <= self.length:
            raise ValueError("prefix outside stream")
        periods, remainder = divmod(length, self.tail.length)
        before = min(periods, len(self.prefix))
        total = sum(word.total for word in self.prefix[:before])
        if periods > before:
            total += (periods - before) * self.tail.total
        if remainder:
            word = self.prefix[periods] if periods < len(self.prefix) else self.tail
            total += word.prefix_sum(remainder)
        return total

    def prefix_min_excess(self, length=None):
        """Exact all-prefix guard, without expanding either repeat level."""
        length = self.length if length is None else length
        if not 0 <= length <= self.length:
            raise ValueError("prefix outside stream")
        periods, remainder = divmod(length, self.tail.length)
        minimum = None
        running = 0
        before = min(periods, len(self.prefix))

        def add_candidate(candidate):
            nonlocal minimum
            minimum = candidate if minimum is None else min(minimum, candidate)

        for word in self.prefix[:before]:
            add_candidate(running + word.prefix_min_excess())
            running += word.total - word.length
        repeats = periods - before
        if repeats:
            delta = self.tail.total - self.tail.length
            add_candidate(running + self.tail.prefix_min_excess()
                          + min(0, (repeats - 1) * delta))
            running += repeats * delta
        if remainder:
            word = self.prefix[periods] if periods < len(self.prefix) else self.tail
            add_candidate(running + word.prefix_min_excess(remainder))
        return minimum

    def json(self):
        return {"prefix": [word.json() for word in self.prefix],
                "tail": self.tail.json(), "repetitions": self.repetitions,
                "length": self.length, "stored_runs": self.stored_runs}


def carry_tick(state, incoming):
    """One ordered carry through the chain; retain left, emit right."""
    if incoming < 0 or any(value < 0 for value in state):
        raise ValueError("nonnegative state and carry required")
    retained = []
    for stored in state:
        if incoming == 0:
            stored, incoming = 0, stored
        elif incoming == 1:
            stored, incoming = stored + 1, 0
        else:
            stored, incoming = incoming - 1, stored + 1
        retained.append(stored)
    return tuple(retained), incoming


def constant_run(state, incoming, steps, work=None):
    """Exact endpoint and full RLE output in O(width^2) gate work.

    After width constant inputs, the emitted letter is stable and the
    retained vector is affine in the number of additional inputs.
    """
    state = tuple(state)
    if steps < 0 or incoming < 0 or any(value < 0 for value in state):
        raise ValueError("nonnegative input required")
    if not state:
        return state, Word(((incoming, steps),))
    outputs = []
    explicit = min(steps, len(state))
    for _ in range(explicit):
        state, outgoing = carry_tick(state, incoming)
        outputs.append((outgoing, 1))
        if work is not None:
            work["gates"] += len(state)
    if steps > explicit:
        after, outgoing = carry_tick(state, incoming)
        if work is not None:
            work["gates"] += len(state)
        remaining = steps - explicit
        state = tuple(a + remaining * (b - a) for a, b in zip(state, after))
        outputs.append((outgoing, remaining))
    return state, Word(tuple(outputs))


def process_word(state, word, work=None):
    """Transform every ordered run without expanding its duration."""
    output = []
    for incoming, steps in word.runs:
        state, fragment = constant_run(state, incoming, steps, work)
        output.extend(fragment.runs)
    return tuple(state), Word(tuple(output))


def process_stream(state, stream, work=None):
    """Transform a transient-plus-periodic stream without expanding repeats.

    Width k adds at most k transient periods. Once those have passed,
    every processor either resets to a fixed state each period or adds
    the period length. Its entire timed output period is then fixed.
    """
    state = tuple(state)
    if any(value < 0 for value in state):
        raise ValueError("nonnegative state required")
    prefix = []
    for word in stream.prefix:
        state, output = process_word(state, word, work)
        prefix.append(output)
    transient = min(len(state), stream.repetitions)
    for _ in range(transient):
        state, output = process_word(state, stream.tail, work)
        prefix.append(output)
    remaining = stream.repetitions - transient
    if remaining:
        after, stable = process_word(state, stream.tail, work)
        state = tuple(a + remaining * (b - a) for a, b in zip(state, after))
    else:
        # Tail has multiplicity zero. Choose the last valid period for
        # normalization, or an arbitrary same-duration zero word if empty.
        stable = prefix[-1] if prefix else Word(((0, stream.tail.length),))
    return state, PeriodicStream(tuple(prefix), stable, remaining)


def literal_stream(state, values):
    """Small-test reference, intentionally one input symbol at a time."""
    output = []
    for value in values:
        state, outgoing = carry_tick(state, value)
        output.append(outgoing)
    return tuple(state), tuple(output)


def positive_drive(state, stream, time=None):
    """Exact physical A(x + u e_0) for a stream of strictly positive u.

    This is a faithful driven finite block, without the carry processor's
    changed memory wiring. It gives endpoint/random access, not a general
    composable neighboring-block interface. No outgoing gate is included.
    """
    state = tuple(state)
    if not state or any(value < 0 for value in state):
        raise ValueError("nonempty nonnegative state required")
    words = stream.prefix + ((stream.tail,) if stream.repetitions else ())
    if any(value < 1 for word in words for value, _ in word.runs):
        raise ValueError("every injection must be strictly positive")
    time = stream.length if time is None else time
    if not 0 <= time <= stream.length:
        raise ValueError("time outside stream")
    if len(state) == 1:
        return (state[0] + stream.prefix_sum(time),)
    transient = min(time, len(state) - 1)
    for tick in range(transient):
        state = sweep((state[0] + stream.at(tick),) + state[1:])
    remaining = time - transient
    added = stream.prefix_sum(time) - stream.prefix_sum(transient)
    return ((state[0] + added - remaining,) + state[1:-1]
            + (state[-1] + remaining,))


def guarded_drive(state, stream, time=None):
    """Physical B_c(x)=A(x+c e_0), allowing zero and burst injections.

    Require x_0 + sum_{s<=t}(c_s-1) >= 1 at every positive prefix.
    Then the first gate always takes its forward branch and the suffix
    receives exactly one injection each sweep. The all-prefix check is
    arithmetic on compressed runs and repeats, not a sampled guard.
    """
    state = tuple(state)
    if not state or any(value < 0 for value in state):
        raise ValueError("nonempty nonnegative state required")
    time = stream.length if time is None else time
    if not 0 <= time <= stream.length:
        raise ValueError("time outside stream")
    added = stream.prefix_sum(time)
    if len(state) == 1:
        return (state[0] + added,)
    minimum = stream.prefix_min_excess(time)
    if minimum is not None and state[0] + minimum < 1:
        raise ValueError("the all-prefix forward-branch guard fails")
    return (state[0] + added - time,) + injection_power(state[1:], time)


def audit():
    """Reproducible examples, including enormous inner and outer repeats."""
    huge = 10**30
    examples = []
    for width, motif in [(12, Word.symbols((1, 2))),
                         (12, Word(((1, huge), (2, 1), (0, huge + 3)))),
                         (64, Word(((2, huge), (0, huge + 1), (1, huge + 2))))]:
        state = tuple((7 * i + 3) % 11 for i in range(width))
        stream = PeriodicStream.power(motif, huge + 17)
        work = {"gates": 0}
        endpoint, output = process_stream(state, stream, work)
        middle = width // 2
        left, intermediate = process_stream(state[:middle], stream)
        right, composed = process_stream(state[middle:], intermediate)
        # Canonical normalization of transients gives the same object.
        assert endpoint == left + right and output == composed
        assert sum(state) + stream.total == sum(endpoint) + output.total
        examples.append({"width": width, "state": list(state),
                         "input": stream.json(), "endpoint": list(endpoint),
                         "output": output.json(), "work": work,
                         "composition_verified": True,
                         "conservation_verified": True})
    positive = PeriodicStream.power(Word(((1, huge), (3, huge + 1))), huge + 17)
    positive_state = (0,) * 64
    burst = PeriodicStream.power(Word(((0, huge), (2, huge))), huge + 17)
    burst_state = (huge + 1,) + (0,) * 63
    return {"models": ["faithful guarded physical injection drive",
                       "faithful positive physical injection drive",
                       "open ordered carry processors with altered memory wiring"],
            "examples": examples,
            "physical_positive_drive": {
                "width": 64, "input": positive.json(),
                "endpoint": list(positive_drive(positive_state, positive)),
                "literal_sweeps": 63,
                "scope": "faithful injection drive; no neighboring-block feedback closure"},
            "physical_guarded_burst_drive": {
                "width": 64, "state": list(burst_state), "input": burst.json(),
                "minimum_first_coordinate": burst_state[0] + burst.prefix_min_excess(),
                "endpoint": list(guarded_drive(burst_state, burst)),
                "explicit_suffix_injections": 62,
                "scope": "faithful zero/burst drive; first gate always transfers one unit"}}


if __name__ == "__main__":
    import json
    print(json.dumps(audit(), indent=2))
