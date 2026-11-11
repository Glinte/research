"""Exact head-observation diagnostics; no canonical fast-forward oracle."""

SEALED_CYCLE = ((1, 2, 1, 0), (3, 0, 1, 0), (2, 2, 0, 0))
FAMILY_PREFIXES = ((4, 0, 1, 0, 0), (3, 0, 1, 1, 0))
FAMILY_DURATIONS = (470, 469)
FAMILY_EXAMPLES = {
    939: {"prefixes": FAMILY_PREFIXES, "durations": FAMILY_DURATIONS,
          "tail_periods": (1, 2)},
    941: {"prefixes": ((6, 0, 1, 0, 0, 0, 0), (3, 0, 1, 3, 0, 0, 0)),
          "durations": (472, 469), "tail_periods": (1, 6)},
}


def canonical_embedding(width, clock=939):
    """An F input decoding to Q_clock concatenated with the original root.

    Its period and midpoint remain unknown; this constructs only the input.
    """
    from snaperz import sweep

    if type(width) is not int or width < 1:
        raise ValueError("positive integer suffix width required")
    tail = (width,) + (0,) * (width - 1)
    for _ in range(15):
        tail = sweep(tail)
    return FAMILY_EXAMPLES[clock]["prefixes"][0] + tail


def certify_family_prefix(clock=939):
    """Finite interface certificate for arbitrary suffixes, not samples.

    Zero boundary at every physical sweep proves independence from every
    possible right suffix. Check all earlier section times as well.
    """
    from hashlib import sha256
    from arithmetic_return_family import decode_canonical
    from snaperz import sweep

    example = FAMILY_EXAMPLES[clock]
    prefixes, durations = example["prefixes"], example["durations"]
    first, second = [decode_canonical(v, 16) for v in prefixes]
    state, trace, sections = first, bytearray(), [0]
    for time in range(1, clock + 1):
        trace.extend(state)
        state = sweep(state)
        assert state[-1] == 0
        if state[0] >= 17 and not any(state[1:17]):
            sections.append(time)
        if time == durations[0]:
            assert state == second
        assert (state == first) == (time == clock)
    assert sections == [0, durations[0], clock]
    # D_16 applies A^-15 to the tail. These short tail prefixes also
    # have inactive boundaries at every phase, so the conjugacy splits.
    for prefix, period in zip(prefixes, example["tail_periods"]):
        tail = prefix[1:]
        state = tail
        for _ in range(period):
            state = sweep(state)
            assert state[-1] == 0
        assert state == tail
    return {"physical_width": len(first), "physical_prefixes": [first, second],
            "normalized_prefixes": prefixes, "durations": durations,
            "section_times": sections, "physical_sweeps": clock,
            "physical_gate_evaluations": clock * (len(first) - 1), "boundary_value": 0,
            "physical_cycle_sha256": sha256(trace).hexdigest()}


def hidden_suffix(suffix, copies=1):
    """Embed a Catalan suffix behind autonomous period-three prefixes."""
    suffix = tuple(suffix)
    if type(copies) is not int or copies < 1 or not suffix or sum(suffix) != len(suffix):
        raise ValueError("positive copy count and a nonempty Catalan suffix required")
    total = 0
    for index, value in enumerate(suffix):
        if type(value) is not int or value < 0:
            raise ValueError("nonnegative integer coordinates required")
        total += value
        if total < index + 1:
            raise ValueError("Catalan prefix bounds required")
    return SEALED_CYCLE[0] * copies + suffix


def separating_window(word):
    """Shortest cyclic window separating all phases of a primitive word.

    Exact doubling ranks take O(N log N) dictionary operations and storage.
    The returned pair agrees for window-1 symbols and then differs.
    Discovery of the input word is outside this routine and must be charged.
    """
    length = len(word)
    if not length:
        raise ValueError("nonempty word required")
    if length == 1:
        return {"window": 1, "matching_pair": None}
    ranks, span = [list(word)], 1
    while len(set(ranks[-1])) < length and span < length:
        old, table = ranks[-1], {}
        ranks.append([table.setdefault((old[i], old[(i + span) % length]), len(table))
                      for i in range(length)])
        span *= 2
    if len(set(ranks[-1])) < length:
        raise ValueError("word is not primitive; some phases agree forever")

    def signature(index, size):
        level = size.bit_length() - 1
        offset = size - (1 << level)
        rank = ranks[level]
        return rank[index], rank[(index + offset) % length]

    low, high = 1, min(length, span)
    while low < high:
        middle = (low + high) // 2
        if len({signature(i, middle) for i in range(length)}) == length:
            high = middle
        else:
            low = middle + 1
    if low == 1:
        return {"window": 1, "matching_pair": [0, 1]}
    seen = {}
    for index in range(length):
        key = signature(index, low - 1)
        if key in seen:
            return {"window": low, "matching_pair": [seen[key], index]}
        seen[key] = index
    raise AssertionError("minimal separating window has no preceding collision")


def weighted_witness(word, constant=466):
    """Locate the two section phases in physical time and weight their match.

    Physical-head semantics require the certified 112-reset template.
    The result is a lower bound for arbitrary physical-time windows, not
    their exact global optimum: these starting phases lie on the section.
    """
    result = separating_window(word)
    pair = result["matching_pair"]
    if pair is None:
        return result
    first, second = pair
    common = result["window"] - 1
    length = len(word)
    assert all(word[(first + t) % length] == word[(second + t) % length]
               for t in range(common))
    different = [word[(start + common) % length] for start in pair]
    assert different[0] != different[1]
    result.update({
        "matching_residual_symbols": common,
        "matching_physical_sweeps": sum(word[(first + t) % length] + constant
                                        for t in range(common)),
        "physical_start_times": [constant * start + sum(word[:start]) for start in pair],
        "next_residual_heads": different,
    })
    return result
