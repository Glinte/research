"""Charge literal discovery before measuring reset-word compression."""

import json

from arithmetic_return_family import CANONICAL_FAMILIES, work_ledger
from reset_word_grammar import Grammar, TEMPLATE, reset_heights
from snaperz import sweep


def cyclic_factor_statistics(word):
    """Exact factor counts via doubled ranks; no probabilistic hashes.

    A length-k factor is determined by its overlapping prefix and suffix
    of length 2**floor(log2(k)). A unique cyclic marker is sufficient for
    eventual separation; callers here use the unique canonical root head.
    """
    length = len(word)
    if not length:
        raise ValueError("a nonempty cyclic word is required")
    if length == 1:
        return {"separating_window": 1, "concat_rule_lower_bound": 0,
                "bound_window": 1, "distinct_factors_at_bound": 1}
    ranks = [list(word)]
    span = 1
    while 2 * span <= length:
        previous, table = ranks[-1], {}
        ranks.append([table.setdefault((previous[i], previous[(i + span) % length]),
                                       len(table)) for i in range(length)])
        span *= 2

    def count(size):
        level = size.bit_length() - 1
        rank, offset = ranks[level], size - (1 << level)
        return len({(rank[i], rank[(i + offset) % length]) for i in range(length)})

    if count(length) != length:
        raise ValueError("a primitive cyclic word is required")
    low, high = 1, length
    while low < high:
        middle = (low + high) // 2
        if count(middle) == length:
            high = middle
        else:
            low = middle + 1
    # For a word grammar with g concat rules, WW has g+1. It contains at
    # most (g+1)(k-1) distinct length-k factors, for k>=2.
    # Past the separating window counts are fixed and the bound decreases.
    best = (0, 1, len(set(word)))
    for size in range(2, max(2, low) + 1):
        distinct = count(size)
        bound = (distinct + size - 2) // (size - 1) - 1
        if bound > best[0]:
            best = bound, size, distinct
    return {"separating_window": low, "concat_rule_lower_bound": best[0],
            "bound_window": best[1], "distinct_factors_at_bound": best[2]}


def audit_width(width):
    physical_root = (width,) + (0,) * (width - 1)
    state, heads, seconds, terminal_bits = physical_root, [], [], bytearray()
    while True:
        heads.append(state[0])
        seconds.append(state[1])
        terminal_bits.append(state[-1] > 0)
        state = sweep(state)
        if state == physical_root:
            break
    period = len(heads)
    word = reset_heights(heads)
    grammar = Grammar()
    root = grammar.from_word(word)
    assert grammar.nodes[root].weight == period
    queries = (0, 1, period // 2, period - 1, period, period + 1, 10 ** 40 + 123)
    for time in queries:
        assert grammar.head_pair(root, time) == (heads[time % period], seconds[time % period])
    record = {"width": width, "period": period, "literal_discovery_sweeps": period,
              "reset_events": len(word), "literal_reset_symbols_consumed": len(word),
              "balanced_grammar_rules": grammar.size(root),
              "weighted_access_checks": len(queries),
              "literal_midpoint_terminal_bit": terminal_bits[period // 2] if period % 2 == 0 else None}
    if width < 17:
        return record
    assert len(word) % 112 == 0
    assert all(tuple(word[i + 1:i + 112]) == TEMPLATE for i in range(0, len(word), 112))
    residual_word = [value - 16 for value in word[::112]]
    residual = Grammar()
    start = residual.from_word(residual_word)
    extracted, selected = grammar.residual(root)
    assert extracted.nodes[selected].length == len(residual_word)
    assert [extracted.at(selected, i) for i in range(len(residual_word))] == residual_word
    inflated, expanded = residual.inflate(start)
    assert inflated.nodes[expanded].weight == period
    assert [inflated.at(expanded, i) for i in range(len(word))] == word
    assert 466 * len(residual_word) + sum(residual_word) == period
    dimension = width - 16
    family_root = (dimension,) + (0,) * (dimension - 1)
    state, elapsed, work = family_root, 0, work_ledger()
    for index, value in enumerate(residual_word):
        assert state[0] == value
        state, duration = CANONICAL_FAMILIES[16].step(state, work)
        elapsed += duration
        assert (state == family_root) == (index == len(residual_word) - 1)
    assert elapsed == period
    record["residual"] = {
        "symbols": len(residual_word), "sum": sum(residual_word),
        "balanced_grammar_rules": residual.size(start),
        "extracted_grammar_rules": extracted.size(selected),
        "inflated_grammar_rules": inflated.size(expanded),
        "factor_statistics": cyclic_factor_statistics(residual_word),
        "independent_family_verification_work": work,
    }
    return record


if __name__ == "__main__":
    print(json.dumps({
        "scope": "supplied-word grammar audit; no canonical constructor or midpoint decoder",
        "records": [audit_width(n) for n in list(range(3, 32)) + [35, 50]],
    }, indent=2))
