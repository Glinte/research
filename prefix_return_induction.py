"""A uniform eight-zero return section, certified by sound interval rules.

Intervals describe an arbitrary nonnegative suffix, including a suffix
that ends at the tracked boundary. This is a finite universal certificate,
not an inference from sampled canonical trajectories. The induced map is
exact; iteration of that new map has no subexponential bound here.
"""

from weighted_return import decode, return_step, within_return

UNKNOWN = (0, None)
ZERO = (0, 0)


def add(interval, value):
    low, high = interval
    return low + value, None if high is None else high + value


def join(intervals):
    return (min(a for a, _ in intervals),
            None if any(b is None for _, b in intervals)
            else max(b for _, b in intervals))


def prefix_sweep(prefix):
    """Sound interval enclosure for a sweep on any extension of prefix.

    At the last tracked coordinate include both a gate against an unknown
    right cell and the possibility that this is the terminal coordinate.
    The latter must be kept: padding a physical Snaperz state changes it.
    """
    if not prefix:
        return ()
    out = list(prefix) + [UNKNOWN]
    for i in range(len(prefix)):
        a, b = out[i:i + 2]
        low, high = a
        left, right = [], []
        if i == len(prefix) - 1:
            left.append(a)
            right.append(b)
        if low == 0:
            left.append(ZERO)
            right.append(b)
        if low <= 1 and (high is None or high >= 1):
            left.append(add(b, 1))
            right.append(ZERO)
        if high is None or high >= 2:
            left.append((max(2, low) - 1, None if high is None else high - 1))
            right.append(add(b, 1))
        out[i], out[i + 1] = join(left), join(right)
    return tuple(out[:-1])


def prefix_injections(prefix, count):
    """Sound prefix enclosure for every injection count in the interval."""
    low, high = count
    out = tuple(prefix)
    for _ in range(low):
        out = prefix_sweep((add(out[0], 1),) + out[1:])
    if high != low:
        positive = 0
        while positive < len(out) and out[positive][0] >= 1:
            positive += 1
        # Every extra injection preserves a positive nonterminal prefix.
        # A terminal coordinate can increase, so only retain its lower
        # bound if the guaranteed-positive prefix reaches this boundary.
        if positive == len(out):
            out = out[:-1] + ((out[-1][0], None),)
        else:
            out = out[:positive] + (UNKNOWN,) * (len(out) - positive)
    return out


def prefix_return(prefix):
    u, c, *z = prefix
    tail = (ZERO,) + prefix_sweep(z)
    return (c,) + prefix_sweep(prefix_injections(tail, u))


def eight_zero_certificate():
    """Enclose all eight Q prefixes from physical (H,0^8,z), H>=9."""
    initial = ((7, None),) + (ZERO,) * 7
    history, current = [initial], initial
    for _ in range(8):
        current = prefix_return(current)
        history.append(current)
    assert current == initial
    assert [row[0] for row in history[1:8]] == [ZERO, (2, 2), ZERO,
                                                        (4, 4), ZERO, (2, 2), ZERO]
    return tuple(history)


def octet_decode(reduced):
    reduced = tuple(reduced)
    if not reduced or reduced[0] < 1 or any(a < 0 for a in reduced):
        raise ValueError("nonnegative reduced state with a positive head required")
    return (reduced[0] + 8,) + (0,) * 8 + reduced[1:]


def octet_return(reduced):
    """Exact first return on C_(L-8); one block contains eight Q returns."""
    physical = octet_decode(reduced)
    section = (physical[0] - 2,) + physical[2:]
    duration = 0
    for _ in range(8):
        section, weight = return_step(section)
        duration += weight
    following = decode(section)
    assert following[0] >= 9 and following[1:9] == (0,) * 8
    assert duration == physical[0] + 22 == reduced[0] + 30
    return (following[0] - 8,) + following[9:], duration


def octet_at(reduced, time, statistics=None):
    physical = octet_decode(reduced)
    if not 0 <= time <= physical[0] + 22:
        raise ValueError("time outside the eight-return block")
    section = (physical[0] - 2,) + physical[2:]
    for _ in range(8):
        duration = section[0] + 2
        if time <= duration:
            if statistics is not None:
                statistics["within_return_evaluations"] += 1
            return within_return(section, time)
        time -= duration
        section, _ = return_step(section)
        if statistics is not None:
            statistics["return_step_calls"] += 1
    raise AssertionError("unreachable time")


def octet_count(width, max_blocks=100000):
    if width < 9 or max_blocks < 1:
        raise ValueError("width>=9 and a positive block budget required")
    root = (width - 8,) + (0,) * (width - 9)
    current, period = root, 0
    for blocks in range(1, max_blocks + 1):
        current, duration = octet_return(current)
        period += duration
        if current == root:
            break
    else:
        return {"status": "block_limit", "width": width,
                "blocks": max_blocks, "inner_Q_returns": 8 * max_blocks,
                "elapsed_sweeps": period}
    midpoint, midpoint_blocks = None, 0
    access_work = {"return_step_calls": 0, "within_return_evaluations": 0}
    if period % 2 == 0:
        remaining, current = period // 2, root
        while True:
            following, duration = octet_return(current)
            midpoint_blocks += 1
            if remaining < duration:
                midpoint = octet_at(current, remaining, access_work)
                break
            remaining -= duration
            current = following
    epsilon = int(midpoint is not None and midpoint[-1] > 0)
    return {"status": "complete", "width": width, "period": period,
            "midpoint": midpoint, "epsilon": epsilon,
            "pulses": (1 + epsilon) * period - width + 1,
            "blocks": blocks, "inner_Q_returns": 8 * blocks,
            "midpoint_blocks": midpoint_blocks,
            "inner_Q_returns_in_block_construction": 8 * (blocks + midpoint_blocks),
            "midpoint_access_work": access_work,
            "total_return_step_calls": 8 * (blocks + midpoint_blocks) + access_work["return_step_calls"]}


def audit():
    import json
    from time import perf_counter
    from arithmetic_flux_benchmark import literal_verify

    print(json.dumps({"kind": "universal_prefix_certificate",
                      "section_prefixes": eight_zero_certificate()}))
    for width in (9, 12, 17, 24, 31, 35, 50):
        start = perf_counter()
        result = octet_count(width)
        result["seconds"] = perf_counter() - start
        if result["status"] == "complete":
            result["verification"] = literal_verify(width, result)
        print(json.dumps(result, sort_keys=True), flush=True)


if __name__ == "__main__":
    audit()
