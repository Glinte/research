"""Short peak keys that remember deviations from a regular particle path."""

from collections import Counter, defaultdict

from pruned_forest import positions
from rank_peak_bits import PeakBits, Run, Strip, advance, cuts
from rank_peak_census import outcomes


class ContextRun(Run):
    """The two histories end just before the current constant run."""

    def update(self, site, mark, n, parameters):
        radius, lag, keep = parameters
        if site == self.site:
            return self._replace(stays=min(max(n, radius), self.stays+1),
                                 marked=self.marked or mark)
        recent, different = self.past
        length = min(radius, self.stays+1)
        # Any deviation in the run has to be in its first lag positions.
        hits = 0
        for offset in range(min(lag, length)):
            index = len(recent)+offset-lag
            hits += index < 0 or recent[index] != self.site
        recent = (recent+(self.site,)*length)[-radius:]
        different = (different+(self.site,)*hits)[-keep:]
        return ContextRun(site, 0, site > self.site, (recent, different))


def parameters(n, radius, lag, keep):
    if lag is None:
        lag = 3 if n % 2 else 4
    if radius is None:
        radius = max(lag, n)
    if any(type(x) is not int or x < 1 for x in (radius, lag, keep)) or lag > radius:
        raise ValueError("use positive lag <= radius and positive keep")
    return radius, lag, keep


class PeakContext(PeakBits):
    def step(self, row):
        if row and not row[0].left.past:
            # The inherited learner starts and stops on its ordinary root.
            start = ContextRun(0, past=((), ()))
            row = (Strip(start, start),)*len(row)
        return advance(row, self.params)

    def packed(self, n, radius=None, lag=None, keep=8):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.params = parameters(n, radius, lag, keep)
        return super().packed(n, self.params[0])


def census(paths, radius=None, lag=None, keep=8):
    """Literal comparison with ordinary radius keys. Return (keys, mixed, edits) twice."""
    n = len(paths)
    radius, lag, keep = parameters(n, radius, lag, keep)
    totals = [[0, 0, 0], [0, 0, 0]]
    for j in cuts(n):
        y = paths[j+2]
        base, extended = defaultdict(Counter), defaultdict(Counter)
        deviations = []
        t = 0
        for s, e, kind in outcomes(paths, j+1):
            while t < s:
                if t < lag or y[t] != y[t-lag]:
                    deviations.append(y[t])
                t += 1
            key = y[s], e-s-1, y[max(0, s-radius):s].tobytes()
            base[key][kind] += 1
            extended[key, tuple(deviations[-keep:])][kind] += 1
        for total, groups in zip(totals, (base, extended)):
            total[0] += len(groups)
            for record in groups.values():
                if len(record) == 3:
                    total[1] += 1
                    total[2] += min(record.values())
    return tuple(map(tuple, totals))


def mixed_runs(paths, radius):
    """Unrefined mixed keys. Count two-height chains and optimal two-outcome pieces."""
    n = len(paths)
    lag = 3 if n % 2 else 4
    for j in cuts(n):
        y = paths[j+2]
        groups = defaultdict(list)
        for s, e, kind in outcomes(paths, j+1):
            key = y[s], e-s, y[max(0, s-radius):s].tobytes()
            groups[key].append((s, kind))
        for (height, duration, _), events in groups.items():
            if len({c for s, c in events}) < 3:
                continue
            chains = pieces = 0
            last, block = None, set()
            shape = [height, height]+[height-1]*(lag-2)
            for s, kind in events:
                if last is None or s-last != lag or list(y[last:s]) != shape:
                    chains += 1
                if not block or (len(block) == 2 and kind not in block):
                    pieces += 1
                    block.clear()
                block.add(kind)
                last = s
            yield j+1, height, duration, len(events), chains, pieces


if __name__ == "__main__":
    import sys

    for n in map(int, sys.argv[1:]):
        paths = positions(n)
        for radius in (n, 4*n):
            print(n, radius, *census(paths, radius), flush=True)
        print("mixed at 4n", list(mixed_runs(paths, 4*n)), flush=True)
