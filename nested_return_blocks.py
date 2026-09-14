"""Nested exact weighted returns with guarded affine-permutation summaries.

Summaries compose without listing internal phases. Their coordinate-box
guards, affine durations, and max-plus root markers remain O(width) in
size. Construction uses a bounded cache of already built dyadic blocks;
this is an experimental constructor, not a subexponential complexity claim.
"""

from collections import defaultdict, deque
from dataclasses import dataclass

from weighted_return import return_step, within_return


@dataclass(frozen=True, slots=True)
class Expression:
    source: int | None
    offset: int = 0

    def at(self, state):
        return self.offset if self.source is None else state[self.source] + self.offset

    def add(self, amount):
        return Expression(self.source, self.offset + amount)


@dataclass(frozen=True, slots=True)
class Summary:
    permutation: tuple
    shift: tuple
    lower: tuple
    upper: tuple
    weight: tuple
    constant: int
    marker: tuple
    returns: int

    def accepts(self, state):
        return all(a >= low and (high is None or a <= high)
                   for a, low, high in zip(state, self.lower, self.upper))

    def endpoint(self, state):
        return tuple(state[p] + b for p, b in zip(self.permutation, self.shift))

    def duration(self, state):
        return self.constant + sum(a * x for a, x in zip(self.weight, state))

    def maximum_endpoint_first(self, state):
        return max(x + h for x, h in zip(state, self.marker) if h is not None)

    def has_root(self, state):
        # In the nonnegative section simplex, first coordinate=sum(state)
        # uniquely identifies (sum(state),0,...,0).
        return self.maximum_endpoint_first(state) == sum(state)


@dataclass(frozen=True, slots=True)
class Block:
    summary: Summary
    left: object = None
    right: object = None

    def at(self, state, time):
        """Physical state at sweep offset, including the final endpoint."""
        if not 0 <= time <= self.summary.duration(state):
            raise ValueError("time outside block")
        node, current = self, state
        while node.left is not None:
            duration = node.left.summary.duration(current)
            if time < duration:
                node = node.left
            else:
                time -= duration
                current = node.left.summary.endpoint(current)
                node = node.right
        return within_return(current, time)


def compose(first, second):
    """Summarize first followed by second; input guards are exact boxes."""
    a, b = first.summary, second.summary
    size = len(a.permutation)
    lower, upper = list(a.lower), list(a.upper)
    weight, marker = list(a.weight), list(a.marker)
    constant = a.constant + b.constant
    for output in range(size):
        source = a.permutation[output]
        offset = a.shift[output]
        lower[source] = max(lower[source], b.lower[output] - offset)
        if b.upper[output] is not None:
            bound = b.upper[output] - offset
            upper[source] = bound if upper[source] is None else min(upper[source], bound)
        weight[source] += b.weight[output]
        constant += b.weight[output] * offset
        if b.marker[output] is not None:
            value = b.marker[output] + offset
            marker[source] = value if marker[source] is None else max(marker[source], value)
    summary = Summary(
        tuple(a.permutation[p] for p in b.permutation),
        tuple(a.shift[p] + offset for p, offset in zip(b.permutation, b.shift)),
        tuple(lower), tuple(upper), tuple(weight), constant, tuple(marker),
        a.returns + b.returns,
    )
    return Block(summary, first, second)


def power(block, repetitions):
    """Arithmetic repetition, with guards and root markers, by squaring."""
    if repetitions < 1:
        raise ValueError("positive repetition count required")
    result, current = None, block
    while repetitions:
        if repetitions & 1:
            result = current if result is None else compose(result, current)
        repetitions >>= 1
        if repetitions:
            current = compose(current, current)
    return result


def modular_face_power(state, returns):
    """Exact branch-changing Q loop on an invariant non-Catalan face.

    For dimension>=4 and y=(0,...,0,a,S-a), 1<=a<=S, Q is G squared
    on the last pair. The modular wrap changes local gate branches. This
    face violates the third canonical Catalan prefix constraint and cannot
    be used as a macro on the canonical orbit.
    """
    from math import gcd

    if (len(state) < 4 or returns < 0 or any(a < 0 for a in state)
            or any(state[:-2]) or state[-2] < 1):
        raise ValueError("require the active modular face and nonnegative time")
    mass = state[-2] + state[-1]
    first = 1 + (state[-2] - 1 - 2 * returns) % mass
    return {"endpoint": (0,) * (len(state) - 2) + (first, mass - first),
            "duration": 2 * returns,
            "primitive_section_period": mass // gcd(mass, 2),
            "primitive_sweep_period": 2 * mass // gcd(mass, 2),
            "canonical_admissible": False}


def leaf(state):
    """Extend the realized Q branch to a guarded affine permutation."""
    if len(state) < 2 or any(a < 0 for a in state):
        raise ValueError("a nonnegative section state is required")
    size = len(state)
    lower, upper = [0] * size, [None] * size

    def guard(expression, value, equality=False):
        assert expression.at(state) == value if equality else expression.at(state) >= value
        if expression.source is None:
            return
        source, bound = expression.source, value - expression.offset
        lower[source] = max(lower[source], bound)
        if equality:
            upper[source] = bound if upper[source] is None else min(upper[source], bound)

    def sweep(expressions):
        out = list(expressions)
        for position in range(len(out) - 1):
            a, b = out[position], out[position + 1]
            value = a.at(state)
            if value == 0:
                guard(a, 0, True)
            elif value == 1:
                guard(a, 1, True)
                # Keep the coordinate label on the exact zero instead of
                # discarding it: a-1 is zero throughout the equality guard.
                out[position], out[position + 1] = b.add(1), a.add(-1)
            else:
                guard(a, 2)
                out[position], out[position + 1] = a.add(-1), b.add(1)
        return tuple(out)

    cutoff = size - 2
    if state[0] >= cutoff:
        guard(Expression(0), cutoff)
        tail = (Expression(None),) + sweep(tuple(Expression(i) for i in range(2, size)))
        for _ in range(cutoff):
            tail = sweep((tail[0].add(1),) + tail[1:])
        # The injected zero advances one place on each injection. After
        # cutoff injections it is the last coordinate, independently of z.
        assert tail[-1] == Expression(None)
        tail = tail[:-1] + (Expression(0, -cutoff),)
    else:
        guard(Expression(0), state[0], True)
        tail = (Expression(0, -state[0]),) + sweep(tuple(Expression(i) for i in range(2, size)))
        for _ in range(state[0]):
            tail = sweep((tail[0].add(1),) + tail[1:])
    output = (Expression(1),) + sweep(tail)
    permutation = tuple(a.source for a in output)
    assert sorted(permutation) == list(range(size))
    marker = [None] * size
    marker[permutation[0]] = output[0].offset
    summary = Summary(permutation, tuple(a.offset for a in output),
                      tuple(lower), tuple(upper), (1,) + (0,) * (size - 1),
                      2, tuple(marker), 1)
    assert summary.accepts(state)
    assert (summary.endpoint(state), summary.duration(state)) == return_step(state)
    return Block(summary)


class WorkLimit(Exception):
    pass


class RootFound(Exception):
    pass


class Constructor:
    def __init__(self, root, max_leaves, max_compositions, max_guard_checks, cache_size):
        self.root = root
        self.current = root
        self.elapsed = 0
        self.returns = 0
        self.segments = []
        self.max_leaves = max_leaves
        self.max_compositions = max_compositions
        self.max_guard_checks = max_guard_checks
        self.cache = defaultdict(lambda: deque(maxlen=cache_size))
        self.stats = {"leaf_constructions": 0, "compositions": 0,
                      "guard_checks": 0, "cache_hits": 0,
                      "represented_returns_from_cache": 0,
                      "largest_hit_returns": 0, "largest_hit_level": -1,
                      "maximum_build_depth": 0}
        self.limit_reason = None

    def budget(self, field, maximum):
        if self.stats[field] >= maximum:
            self.limit_reason = field
            raise WorkLimit()
        self.stats[field] += 1

    def record(self, block):
        summary = block.summary
        start = self.current
        duration = summary.duration(start)
        self.segments.append((block, start, duration))
        self.current = summary.endpoint(start)
        self.elapsed += duration
        self.returns += summary.returns

    def record_until_root(self, block):
        node = block
        while node.left is not None:
            if node.left.summary.has_root(self.current):
                node = node.left
            else:
                self.record(node.left)
                node = node.right
        self.record(node)
        assert self.current == self.root
        raise RootFound()

    def use(self, block):
        if block.summary.has_root(self.current):
            self.record_until_root(block)
        self.record(block)

    def build(self, level, depth=0):
        self.stats["maximum_build_depth"] = max(self.stats["maximum_build_depth"], depth)
        for candidate in reversed(self.cache[level]):
            self.budget("guard_checks", self.max_guard_checks)
            if candidate.summary.accepts(self.current):
                self.stats["cache_hits"] += 1
                before = self.returns
                try:
                    self.use(candidate)
                finally:
                    used = self.returns - before
                    self.stats["represented_returns_from_cache"] += used
                    self.stats["largest_hit_returns"] = max(
                        self.stats["largest_hit_returns"], used)
                    self.stats["largest_hit_level"] = max(
                        self.stats["largest_hit_level"], used.bit_length() - 1)
                return candidate
        if level == 0:
            self.budget("leaf_constructions", self.max_leaves)
            block = leaf(self.current)
            self.cache[level].append(block)
            self.use(block)
            return block
        first = self.build(level - 1, depth + 1)
        second = self.build(level - 1, depth + 1)
        self.budget("compositions", self.max_compositions)
        block = compose(first, second)
        self.cache[level].append(block)
        return block


def nested_count(width, mass=None, max_leaves=20000, max_level=40,
                 max_compositions=200000, max_guard_checks=2000000,
                 cache_size=64):
    """Count a primitive root lap or report exact progress at a work limit."""
    mass = width if mass is None else mass
    if (width < 3 or mass < 2 or max_level < 0 or
            min(max_leaves, max_compositions, max_guard_checks, cache_size) < 1):
        raise ValueError("invalid size or work budget")
    root = (mass - 2,) + (0,) * (width - 2)
    constructor = Constructor(root, max_leaves, max_compositions,
                              max_guard_checks, cache_size)
    status = "return_limit"
    try:
        constructor.build(max_level)
    except RootFound:
        status = "exact"
    except WorkLimit:
        status = "work_limit"
    result = {"status": status, "width": width, "mass": mass,
              "section_returns": constructor.returns,
              "statistics": constructor.stats}
    if status != "exact":
        result.update({"elapsed_sweeps": constructor.elapsed,
                       "limit_reason": constructor.limit_reason,
                       "current_section": constructor.current})
        return result
    midpoint = None
    if constructor.elapsed % 2 == 0:
        remaining = constructor.elapsed // 2
        for block, state, duration in constructor.segments:
            if remaining < duration:
                midpoint = block.at(state, remaining)
                break
            remaining -= duration
        assert midpoint is not None
    result.update({"period": constructor.elapsed, "midpoint": midpoint})
    if mass == width:
        epsilon = int(midpoint is not None and midpoint[-1] > 0)
        result.update({"epsilon": epsilon,
                       "pulses": (1 + epsilon) * constructor.elapsed - width + 1})
    return result


def audit(path, complete_canonical=False):
    import json
    from time import perf_counter

    from affine_return_acceleration import accelerated_count

    if complete_canonical:
        cases = [(w, w) for w in (31, 35, 50)]
    else:
        cases = [(w, w) for w in (*range(3, 41), 44, 50, 64)]
        cases += [(12, mass) for mass in (1000, 10**6, 10**12, 10**30)]
        cases += [(15, 1000), (15, 10**6), (16, 10**6)]
    with path.open("w") as stream:
        for width, mass in cases:
            start = perf_counter()
            result = nested_count(
                width, mass, max_level=160,
                max_leaves=150000 if complete_canonical else 20000,
                max_compositions=200000 if complete_canonical else 40000,
                max_guard_checks=25000000 if complete_canonical else 2000000)
            result["seconds"] = round(perf_counter() - start, 6)
            result["variant"] = "canonical" if width == mass else "large_mass_control"
            if result["status"] == "exact":
                independent = accelerated_count(
                    width, mass, max_explicit=150000 if complete_canonical else 20000,
                    max_cycle=256)
                if independent["status"] == "exact":
                    assert result["period"] == independent["period"]
                    assert result["midpoint"] == independent["midpoint"]
                    result["independent_period_and_midpoint"] = True
                else:
                    result["independent_check"] = "reference_budget_limit"
            stream.write(json.dumps(result, sort_keys=True) + "\n")
            stream.flush()


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=Path("results/nested-return-blocks.jsonl"))
    parser.add_argument("--complete-canonical", action="store_true")
    arguments = parser.parse_args()
    audit(arguments.output, arguments.complete_canonical)
