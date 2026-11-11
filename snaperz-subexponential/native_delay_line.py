"""Exact six-sweep transport up to the first driver collision.

This native even-sector family is noncanonical. Direct powers stop at
driver arrival; a separate endpoint routine handles the short collision
up to the first occupancy above five.
"""

from bisect import bisect_left
from dataclasses import dataclass

from snaperz import sweep


FLUX = (1, 1, 1, 1, 0, -4)
DRIVER = ((1, 1, 3, 5), (2, 0, 2, 5), (1, 3, 0, 4),
          (4, 0, 0, 3), (3, 1, 0, 2), (2, 1, 3, 0))
RECEIVER = ((0, 0, 1, 1), (1, 0, 2, 0), (1, 3, 0, 0),
            (1, 3, 1, 0), (1, 3, 1, 1), (4, 0, 2, 0))


def rank_site(rank):
    """Delay coordinate of a positive site at phase zero; rank zero is driver."""
    if type(rank) is not int or rank < 0:
        raise ValueError('nonnegative integer rank required')
    return -1 if rank == 0 else rank + (rank - 1) // 5


def deficit_site(rank, time):
    """Position relative to the delay line, including -1 at driver arrival."""
    if type(rank) is not int or rank < 1:
        raise ValueError('positive integer rank required')
    if type(time) is not int or not 0 <= time <= 6 * rank:
        raise ValueError('time must precede or equal this deficit arrival')
    turns, phase = divmod(time, 6)
    site = rank_site(rank - turns)
    return site if site == -1 else site - int(phase >= site % 6)


@dataclass(frozen=True)
class NativeDelayLine:
    """A supplied delay length and increasing tuple of two-unit deficit ranks.

    Initialization reads the deficit list, not the line. Coordinates use
    binary search; materialization scans the output once. Transport queries
    use no sweeps. escape_endpoint replays at most nine collision sweeps.
    """

    length: int
    deficits: tuple = ()

    def __post_init__(self):
        if type(self.length) is not int or self.length < 0:
            raise ValueError('nonnegative integer delay length required')
        ranks = tuple(self.deficits)
        if any(type(a) is not int or not 1 <= a <= self.capacity for a in ranks):
            raise ValueError('deficit rank outside the positive delay sites')
        if any(a >= b for a, b in zip(ranks, ranks[1:])):
            raise ValueError('deficit ranks must be strictly increasing')
        object.__setattr__(self, 'deficits', ranks)

    @property
    def capacity(self):
        return self.length - (self.length + 5) // 6

    @property
    def width(self):
        return 4 * self.length + 12 - 2 * len(self.deficits)

    @property
    def first_driver_time(self):
        return 6 * self.deficits[0] if self.deficits else None

    @property
    def first_cap_five_escape(self):
        """Exact first occupancy above five; no full post-collision power."""
        if not self.deficits:
            return None
        first = self.deficits[0]
        following = self.deficits[1:4]
        if first+1 not in following:
            delay = 4
        elif first+2 not in following:
            delay = 9
        elif first+3 not in following:
            delay = 6
        else:
            delay = 8
        return 6 * first + delay

    def _check_time(self, time):
        if type(time) is not int or time < 0:
            raise ValueError('nonnegative integer time required')
        if self.deficits and time > self.first_driver_time:
            raise ValueError('power goes beyond the first driver collision')

    def _background_coordinate(self, time, index):
        if index < 4:
            return DRIVER[time % 6][index]
        if index < 4 + self.length:
            return 4 + FLUX[(time - (index - 4) - 1) % 6]
        if index < 8 + self.length:
            return RECEIVER[(time - self.length) % 6][index - 4 - self.length]
        return 0

    def coordinate(self, time, index):
        self._check_time(time)
        if type(index) is not int or not 0 <= index < self.width:
            raise ValueError('coordinate outside the state')
        value = self._background_coordinate(time, index)
        if index == 3 and self.deficits and time == self.first_driver_time:
            return value - 2
        if not 4 <= index < 4 + self.length:
            return value
        turns, phase = divmod(time, 6)
        # A phase-zero site either stays put or moves one coordinate left
        # during the remaining five sweeps. At most one candidate can match.
        for site in (index - 4, index - 3):
            if 0 <= site < self.length and site % 6:
                if site - int(phase >= site % 6) != index - 4:
                    continue
                rank = site - site // 6 + turns
                where = bisect_left(self.deficits, rank)
                if where < len(self.deficits) and self.deficits[where] == rank:
                    return value - 2
        return value

    def state_at(self, time, *, max_width=1000000):
        self._check_time(time)
        if type(max_width) is not int or max_width < 1:
            raise ValueError('positive integer materialization limit required')
        if self.width > max_width:
            raise ValueError('state exceeds the explicit materialization limit')
        state = [self._background_coordinate(time, i) for i in range(self.width)]
        for rank in self.deficits:
            state[4 + deficit_site(rank, time)] -= 2
        return tuple(state)

    def terminal_visits(self, time):
        """Number of terminal-one states at times 0 <= s < time."""
        self._check_time(time)
        return 0

    def escape_endpoint(self, *, max_width=1000000):
        """Complete first-cap-five-exit endpoint with explicitly charged work."""
        if not self.deficits:
            raise ValueError('an undisturbed background never escapes cap five')
        state = self.state_at(self.first_driver_time, max_width=max_width)
        duration = self.first_cap_five_escape - self.first_driver_time
        for _ in range(duration):
            state = sweep(state)
        return {'elapsed_sweeps': self.first_cap_five_escape, 'state': state,
                'terminal_one_visits': 0,
                'work': {'transport_output_coordinates': self.width,
                         'source_sweeps_before_arrival': 0,
                         'collision_sweeps': duration,
                         'collision_gates': duration*(self.width-1)}}

    def transport_summary(self):
        """Symbolic endpoint at first arrival; does not solve the collision."""
        if not self.deficits:
            return {'width': self.width, 'primitive_period': 6,
                    'elapsed_sweeps': 6, 'terminal_one_visits': 0,
                    'endpoint_phase': 0, 'endpoint_deficit_sites': ()}
        time = self.first_driver_time
        return {'width': self.width, 'elapsed_sweeps': time,
                'terminal_one_visits': 0, 'endpoint_phase': 0,
                'endpoint_deficit_sites': tuple(deficit_site(a, time)
                                                for a in self.deficits)}
