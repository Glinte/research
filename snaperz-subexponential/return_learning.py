"""Exact datasets and state-only features for exploratory return-map learning.

The source is literal physical orbit enumeration. No learned rule is used
to produce labels, and a capped lap is never treated as a closed cycle.
"""

from collections import Counter
from math import gcd


def section(state):
    """Return the mode and reduced state in U0 union U1, or None."""
    if len(state) < 2:
        raise ValueError("at least two residual coordinates required")
    if state[0] >= 2 and state[1] == 0:
        return 0, (state[0] - 1,) + tuple(state[2:])
    if state[0] == 1:
        return 1, tuple(state[1:])
    return None


def induced_rows(visits, lap, include_censored=False):
    """Build observed first returns; wrap to the root only on complete laps."""
    complete = lap["status"] == "complete"
    if not complete and not include_censored:
        return []
    if len(visits) != lap["visits"] or not visits:
        raise ValueError("missing section visits")
    width, period = lap["width"], lap["period"]
    states = [tuple(v["state"]) for v in visits]
    times = [v["time"] for v in visits]
    dimension = width - 16
    if (any(v["width"] != width for v in visits) or times[0] != 0 or
            states[0] != (dimension,) + (0,) * (dimension - 1)):
        raise ValueError("wrong root or mixed widths")
    ends = times[1:] + ([period] if complete else [])
    if any(b <= a for a, b in zip(times, ends)):
        raise ValueError("nonincreasing visit times")
    for i, end_time in enumerate(ends):
        if end_time - times[i] != states[i][0] + 466:
            raise ValueError("16-zero return weight mismatch")
    indices = [i for i, state in enumerate(states) if section(state) is not None]
    rows = []
    for a, b in zip(indices, indices[1:] + ([len(states)] if complete else [])):
        end = b % len(states)
        duration = (period if b == len(states) else times[b]) - times[a]
        rows.append({"width": width, "time": times[a], "state": states[a],
                     "next_state": states[end], "family_steps": b - a,
                     "duration": duration, "offset": duration - states[a][0],
                     "intermediate_head_sum": duration - states[a][0] - 466 * (b - a)})
    if complete and sum(r["duration"] for r in rows) != period:
        raise ValueError("induced section did not partition the physical lap")
    return rows


def read_dataset(lines, include_censored=False):
    import json
    visits, rows, laps = [], [], []
    for line in lines:
        entry = json.loads(line)
        if entry["kind"] == "visit":
            visits.append(entry)
        elif entry["kind"] == "lap":
            rows.extend(induced_rows(visits, entry, include_censored))
            laps.append(entry)
            visits = []
        else:
            raise ValueError("unknown dataset record")
    if visits:
        raise ValueError("unterminated lap")
    return rows, laps


def features(state, prefix=0, summaries=False):
    """Integer features computed from the input, without any future sweeps."""
    mode, reduced = section(state)
    result = {"dimension": len(state), "mode": mode,
              "head": state[0], "reduced_head": reduced[0]}
    for i in range(prefix):
        result[f"x{i}"] = reduced[i] if i < len(reduced) else -1
    if not summaries:
        return result
    tail = reduced[1:]
    counts = Counter(tail)
    excess, heights, contacts = 0, [], []
    for i, value in enumerate(reduced, 1):
        excess += value - 1
        heights.append(excess)
        if excess == 0:
            contacts.append(i)
    longest_zero = run = 0
    for value in tail:
        run = run + 1 if value == 0 else 0
        longest_zero = max(longest_zero, run)
    positive = [i for i, value in enumerate(tail, 1) if value]
    result.update({
        "tail_mass": sum(tail), "tail_positive": len(positive),
        "tail_ones": counts[1], "tail_twos": counts[2], "tail_threes": counts[3],
        "tail_max": max(tail, default=0), "tail_squares": sum(x*x for x in tail),
        "tail_moment": sum(i*x for i, x in enumerate(tail, 1)),
        "tail_gcd": gcd(*tail) if tail else 0,
        "first_positive": positive[0] if positive else len(reduced),
        "last_positive": positive[-1] if positive else 0,
        "trailing_zero": run, "longest_zero": longest_zero,
        "contact_count": len(contacts), "first_contact": contacts[0],
        "penultimate_contact": contacts[-2] if len(contacts) > 1 else 0,
        "height_max": max(heights), "height_area": sum(heights),
    })
    for k in (2, 4, 8, 16, 32):
        result[f"mass_first_{k}"] = sum(reduced[:k])
        result[f"zeros_first_{k}"] = reduced[:k].count(0)
    for p in (2, 3, 5, 7):
        result[f"moment_mod_{p}"] = result["tail_moment"] % p
    return result


def collision_audit(rows, prefix=0, summaries=False):
    """Within-width empirical ambiguity, including closure of these features.

    The majority fraction is an in-sample upper bound for any deterministic
    prediction from this particular feature vector; it is not a test score.
    """
    groups = {}
    duration_witness = successor_witness = None
    for row in rows:
        key = tuple(features(row["state"], prefix, summaries).items())
        nxt = tuple(features(row["next_state"], prefix, summaries).items())
        if key not in groups:
            groups[key] = (Counter(), Counter(), row, nxt)
        durations, successors, first, first_next = groups[key]
        durations[row["offset"]] += 1
        successors[nxt] += 1
        if duration_witness is None and first["offset"] != row["offset"]:
            duration_witness = [first, row]
        if successor_witness is None and first_next != nxt:
            successor_witness = [first, row]
    return {"samples": len(rows), "feature_vectors": len(groups),
            "ambiguous_duration_vectors": sum(len(g[0]) > 1 for g in groups.values()),
            "ambiguous_successor_vectors": sum(len(g[1]) > 1 for g in groups.values()),
            "duration_majority_correct": sum(max(g[0].values()) for g in groups.values()),
            "duration_witness": duration_witness, "successor_witness": successor_witness}
