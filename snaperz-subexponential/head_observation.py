"""Exact head-observation diagnostics; no canonical fast-forward oracle."""

SEALED_CYCLE = ((1, 2, 1, 0), (3, 0, 1, 0), (2, 2, 0, 0))


def hidden_suffix(suffix, copies=1):
    """Embed a Catalan suffix behind autonomous period-three prefixes."""
    suffix = tuple(suffix)
    if copies < 1 or not suffix or sum(suffix) != len(suffix):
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
