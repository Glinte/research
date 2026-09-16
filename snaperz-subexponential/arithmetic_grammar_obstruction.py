"""Audit fixed guarded-return grammars at canonical mass.

An arithmetic leaf may skip a saturated injection power of variable length.
This is more expressive than a literal sweep word. At M=L, however, only
L-1 section states can use such a variable-length leaf. The remaining
branch labels determine literal sweep itineraries. See the accompanying
proof for the resulting grammar-size obstruction, including nested DAGs.
"""

import argparse
import json
from math import comb
from time import perf_counter


def _sweep_label(x):
    x = list(x)
    branches = bytearray()
    for i in range(len(x) - 1):
        a = x[i]
        branches.append(min(a, 2))
        if a == 1:
            x[i], x[i + 1] = x[i + 1] + 1, 0
        elif a >= 2:
            x[i] -= 1
            x[i + 1] += 1
    return tuple(x), bytes(branches)


def labelled_return(y):
    """Return exact endpoint, weight, arithmetic branch label, and work.

    The saturation label omits the variable u. A nonsaturated label fixes
    u exactly. In both cases all finitely executed gate choices are kept.
    Labels can be interned using exact bytes, without probabilistic hashes.
    """
    y = tuple(y)
    if len(y) < 2 or any(type(a) is not int or a < 0 for a in y):
        raise ValueError("nonnegative integer section coordinates required")
    u, c, *z = y
    tail, first = _sweep_label(z)
    tail = (0,) + tail
    threshold = len(tail) - 1
    explicit = min(u, threshold)
    labels = bytearray(first)
    for _ in range(explicit):
        tail, word = _sweep_label((tail[0] + 1,) + tail[1:])
        labels.extend(word)
    tail = tail[:-1] + (tail[-1] + u - explicit,)
    tail, word = _sweep_label(tail)
    labels.extend(word)
    label = (u >= threshold, explicit, bytes(labels))
    return (c,) + tail, u + 2, label, len(labels)


def saturation_state_bound(width, mass=None):
    """Number of nonnegative section states allowing saturated injections."""
    mass = width if mass is None else mass
    if type(width) is not int or type(mass) is not int or width < 3 or mass < 2:
        raise ValueError("integer width>=3 and mass>=2 required")
    residual = mass - width + 1
    return 0 if residual < 0 else comb(mass - 1, width - 2)


def grammar_bound(width, returns, saturated=None):
    """Lower bound on binary rules for one canonical lap's Q-label word.

    Supplying the actual number of saturated visits strengthens the bound.
    It must be an exact primitive-lap count; a capped trace cannot supply it.
    """
    if type(width) is not int or width < 3 or type(returns) is not int or returns < 1:
        raise ValueError("integer width>=3 and positive return count required")
    k = width - 1
    if saturated is None:
        saturated = saturation_state_bound(width)
    if type(saturated) is not int or saturated < 0:
        raise ValueError("nonnegative integer saturated-visit bound required")
    if returns < k:
        return 0
    good = max(0, returns - k * saturated)
    return max(0, (good + k - 2) // (k - 1) - 1)


def period_grammar_bound(width, period):
    """A conservative bound using p alone, since every Q weight is <=L."""
    if type(period) is not int or period < 1:
        raise ValueError("positive integer period required")
    if type(width) is not int or width < 3:
        raise ValueError("integer width>=3 required")
    return grammar_bound(width, (period + width - 1) // width)


def canonical_audit(width, max_returns=20000):
    if type(width) is not int or width < 3 or max_returns < 1:
        raise ValueError("integer width>=3 and positive budget required")
    started = perf_counter()
    root = (width - 2,) + (0,) * (width - 2)
    current = root
    labels, saturation, pool = [], [], {}
    elapsed = work = 0
    for _ in range(max_returns):
        current, duration, label, gates = labelled_return(current)
        labels.append(pool.setdefault(label, len(pool)))
        saturation.append(label[0])
        work += gates
        elapsed += duration
        if current == root:
            break
    complete = current == root
    k = width - 1
    # Cyclic windows are justified only for a completed primitive lap.
    stop = len(labels) if complete and len(labels) >= k else max(0, len(labels) - k + 1)
    extended = labels + labels[:k - 1] if complete else labels
    sat = saturation + saturation[:k - 1] if complete else saturation
    prefix = [0]
    for value in sat:
        prefix.append(prefix[-1] + value)
    good_words = set()
    good_count = 0
    for j in range(stop):
        if prefix[j + k] != prefix[j]:
            continue
        good_count += 1
        word = tuple(extended[j:j + k])
        if word in good_words:
            raise AssertionError("distinct canonical phases share a nonsaturated window")
        good_words.add(word)
    result = {"width": width, "status": "exact" if complete else "return_limit",
              "returns_observed": len(labels), "elapsed_sweeps": elapsed,
              "saturated_visits": sum(saturation),
              "saturation_state_bound": saturation_state_bound(width),
              "distinct_leaf_labels": len(pool), "window_length": k,
              "nonsaturated_windows": good_count,
              "all_nonsaturated_windows_distinct": True,
              "gate_evaluations": work, "seconds": perf_counter() - started}
    if complete:
        result.update({"period": elapsed,
                       "grammar_rules_lower_bound": grammar_bound(width, len(labels)),
                       "observed_saturation_grammar_bound": grammar_bound(
                           width, len(labels), sum(saturation))})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--widths", type=int, nargs="+", default=list(range(3, 36)) + [50])
    parser.add_argument("--max-returns", type=int, default=20000)
    args = parser.parse_args()
    for width in args.widths:
        print(json.dumps(canonical_audit(width, args.max_returns), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
