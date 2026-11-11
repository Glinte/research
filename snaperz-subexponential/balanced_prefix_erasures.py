"""Exact erasure clocks of all balanced prefixes, sharing one trajectory.

Markers move left when the full swept coordinate is positive, then merge.
This saves repeated prefix trajectories; it does not skip physical time.
"""

from dataclasses import dataclass

from snaperz import sweep


def natural(value, name):
    if type(value) is not int or value < 0:
        raise ValueError(f'{name} must be a nonnegative integer')


@dataclass(frozen=True)
class PrefixGroup:
    start: int
    stop: int
    width: int


class PrefixEraser:
    def __init__(self, state):
        self.state = tuple(state)
        mass = 0
        labels = []
        for index, value in enumerate(self.state, 1):
            natural(value, 'occupancy')
            mass += value
            if mass < index:
                raise ValueError('Catalan prefix inequalities are required')
            if mass == index:
                labels.append(index)
        if mass != len(self.state):
            raise ValueError('mass must equal width')
        self.labels = tuple(labels)
        self.index = {label: i for i, label in enumerate(labels)}
        self.groups = [PrefixGroup(i, i + 1, label)
                       for i, label in enumerate(labels)]
        self.erased = []
        self.times = {0: 0}
        self.elapsed = 0
        self.gates = 0
        self.marker_updates = 0

    def step(self):
        if not self.state:
            return False
        self.gates += len(self.state) - 1
        self.marker_updates += len(self.groups)
        following = sweep(self.state)
        self.elapsed += 1
        groups = []
        for group in self.groups:
            width = group.width - int(following[group.width - 1] > 0)
            if not width:
                labels = self.labels[group.start:group.stop]
                self.erased.append({'first_width': labels[0], 'last_width': labels[-1],
                                    'prefix_count': len(labels), 'time': self.elapsed})
                self.times.update((label, self.elapsed) for label in labels)
            elif groups and groups[-1].width == width:
                previous = groups.pop()
                groups.append(PrefixGroup(previous.start, group.stop, width))
            else:
                groups.append(PrefixGroup(group.start, group.stop, width))
        self.groups = groups
        self.state = following[:-1] if following[-1] == 1 else following
        assert (not self.groups and not self.state
                or self.groups[-1].width == len(self.state))
        return True

    def advance(self, steps):
        natural(steps, 'steps')
        for _ in range(steps):
            if not self.step():
                break
        return self.record()

    def endpoint(self, prefix_width):
        natural(prefix_width, 'prefix_width')
        if prefix_width == 0:
            return ()
        if prefix_width not in self.index:
            raise ValueError('the requested width is not a balanced input prefix')
        if prefix_width in self.times:
            return ()
        index = self.index[prefix_width]
        for group in self.groups:
            if group.start <= index < group.stop:
                return self.state[:group.width]
        raise AssertionError('a prefix marker was lost')

    def record(self):
        return {'status': 'empty' if not self.state else 'step_cap',
                'ticks': self.elapsed, 'state': self.state,
                'erased': list(self.erased),
                'remaining_groups': [
                    {'first_width': self.labels[g.start],
                     'last_width': self.labels[g.stop - 1],
                     'prefix_count': g.stop - g.start,
                     'remaining_width': g.width,
                     'erasure_time_lower_bound': self.elapsed + g.width}
                    for g in self.groups],
                'work': {'sweeps': self.elapsed, 'gates': self.gates,
                         'marker_updates': self.marker_updates}}
