"""Check both sides of the moving-marker code on finite windows."""

from itertools import combinations

from local_history import inverse
from snaperz import states, sweep
from test_rank_current_window import window


def left(prefix, ticks):
    """Read the entire left exterior from the initial prefix only."""
    yield prefix, None
    for _ in range(ticks):
        prefix = sweep(prefix)
        if not prefix or prefix[-1] == 0:
            action = "idle"
        elif prefix[-1] == 1:
            prefix = prefix[:-1]
            action = "pull"
        else:
            prefix = prefix[:-1] + (prefix[-1] - 1,)
            action = "push"
        yield prefix, action


def right(suffix, ticks, events):
    """Read the right exterior in reverse time given just nonidle events."""
    yield suffix
    for t in range(ticks, 0, -1):
        suffix = inverse(suffix)
        if events.get(t) == "pull":
            assert suffix[0] == 1
            suffix = suffix[1:]
        elif events.get(t) == "push":
            suffix = (suffix[0] - 1,) + suffix[1:]
        yield suffix


def test_two_sides():
    kinds = set()
    tested = 0
    ticks = 7
    for n in range(2, 10):
        for x in states(n):
            rows, heights = window(x, ticks)
            markers = {}
            for k, size in enumerate(x):
                if not size:
                    continue
                events = {}
                pushes = 0
                for t, (prefix, action) in enumerate(left(x[:k], ticks)):
                    j = len(prefix)
                    assert prefix == rows[t][:j]
                    assert rows[t][j] > 0
                    if action is not None:
                        kinds.add(action)
                        if action != "idle":
                            events[t] = action
                        pushes += action == "push"
                    assert heights[0][k] - heights[t][j] == pushes
                markers[k] = j
                suffix = rows[-1][j:]
                for row, tail in zip(
                    reversed(rows), right(suffix, ticks, events), strict=True
                ):
                    assert row[-len(tail) :] == tail

            for a, b in combinations(markers, 2):
                i, j = markers[a], markers[b]
                if j <= a:
                    continue
                # Both moving cuts stay in [i,b] while [a,j) is omitted.
                tested += 1
                u = max(
                    abs(heights[0][a] - heights[0][j]),
                    abs(heights[0][j] - heights[-1][j]),
                )
                assert i <= a < j <= b
                saved = x[:a] + rows[-1][j:]
                assert len(saved) == n - (j - a)
                assert sum(saved) <= len(saved) + 2 * u
    assert kinds == {"idle", "pull", "push"}
    assert tested > 1000
