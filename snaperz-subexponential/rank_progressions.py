"""Combine finite position sets with a bound on constant runs of gaps."""

from local_history_words import Progression


def difference_runs(a, b, offset, budget):
    """Concatenate lists of positions stored as first, last and gap runs."""
    if b is None or a is None:
        return None
    last = offset+b[1]
    if not a:
        return offset+b[0], last, b[2]
    runs = list(a[2])
    for gap, count in ((offset+b[0]-a[1], 1), *b[2]):
        if runs and runs[-1][0] == gap:
            runs[-1] = gap, count+runs[-1][1]
        else:
            runs.append((gap, count))
            if len(runs) > budget:
                return None
    return a[0], last, tuple(runs)


def terms(positions):
    start, _, runs = positions
    yield Progression(start, start)
    for gap, count in runs:
        end = start+gap*count
        yield Progression(start+gap, end, gap)
        start = end
