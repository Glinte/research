"""Exact recognition and long powers for critical rings of height at most two.

The all-width bound is certified by height_two_certificate.py. Queries use
at most 18 reference sweeps and do not build that graph or an orbit catalogue.
"""

from dataclasses import dataclass

from ring_dynamics import occupancy, ring_inverse
from ring_parking import parking


@dataclass(frozen=True)
class HeightTwoOrbit:
    prefix: tuple
    cycle: tuple

    @property
    def preperiod(self):
        return len(self.prefix)

    @property
    def period(self):
        return len(self.cycle)

    def state_at(self, time):
        if type(time) is not int or time < 0:
            raise ValueError('nonnegative integer time required')
        if time < self.preperiod:
            return self.prefix[time]
        return self.cycle[(time - self.preperiod) % self.period]

    def one_visits(self, site, duration):
        """Occupancy-one observations at times 0,...,duration-1, not physical pulses."""
        if type(site) is not int or not 0 <= site < len(self.cycle[0]):
            raise ValueError('valid site required')
        if type(duration) is not int or duration < 0:
            raise ValueError('nonnegative integer duration required')
        take = min(duration, self.preperiod)
        answer = sum(x[site] == 1 for x in self.prefix[:take])
        duration -= take
        if duration:
            laps, remainder = divmod(duration, self.period)
            answer += laps * sum(x[site] == 1 for x in self.cycle)
            answer += sum(x[site] == 1 for x in self.cycle[:remainder])
        return answer


def recognize(state, work=None):
    """Return its complete bounded orbit, or None if height ever exceeds two.

    Input must have mass equal to its positive width. Rejection need not
    mean nonperiodicity: it only means this height bound fails at some time.
    """
    x = occupancy(state)
    if sum(x) != len(x):
        raise ValueError('mass equal to width required')
    seen, history = {}, []
    for time in range(19):
        if max(parking(x)['odometer']) > 2:
            return None
        if x in seen:
            split = seen[x]
            result = HeightTwoOrbit(tuple(history[:split]), tuple(history[split:]))
            assert result.period in (1, 3, 10)
            assert result.preperiod <= (15 if result.period == 1 else 5)
            return result
        seen[x] = time
        history.append(x)
        if time < 18:
            x = ring_inverse(x)
            if work is not None:
                work['ring_sweeps'] += 1
                work['ring_coordinates'] += len(x)
    raise AssertionError('height-two theorem violated: no return or exit in 18 sweeps')
