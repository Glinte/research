"""Exact insertion of cells into a supplied periodic boundary trajectory.

A delay cell shifts a particular amplitude-d signal by one tick. The
receiver is verified for one period; an arbitrarily long middle is then
handled by phase arithmetic. Finding receivers is a separate problem.
"""

from dataclasses import dataclass
from snaperz import sweep


CAPACITY_RECEIVER = (7, 0, 2, 0, 3, 0, 1, 0)


def amplitude_period(amplitude):
    if type(amplitude) is not int or amplitude < 1:
        raise ValueError('a positive integer amplitude is required')
    return amplitude+2


def input_flux(amplitude, time):
    phase = time % amplitude_period(amplitude)
    return -amplitude if phase == 0 else int(phase <= amplitude)


def delay_value(amplitude, time):
    phase = time % amplitude_period(amplitude)
    return amplitude if phase == 0 else (0 if phase == 1 else amplitude+1)


def normalize_value(amplitude, idle, time):
    """Cell profile taking (-d,1^d,0^idle) to a delayed dense pulse."""
    amplitude_period(amplitude)
    if type(idle) is not int or idle < 1:
        raise ValueError('a positive integer idle-run length is required')
    period = amplitude+idle+1
    phase = time % period
    if phase == 0:
        return amplitude
    if phase == 1:
        return 0
    return period-1 if phase <= amplitude+1 else period+amplitude-phase


class ReceiverBudgetExceeded(RuntimeError):
    pass


@dataclass(frozen=True)
class DelayFamily:
    amplitude: int
    receiver: tuple
    visit_prefix: tuple

    @classmethod
    def compile(cls, amplitude, root, *, max_sweeps=100000, work=None):
        period = amplitude_period(amplitude)
        root = tuple(root)
        if not root or any(type(a) is not int or a < 0 for a in root):
            raise ValueError('a nonempty nonnegative integer receiver is required')
        if type(max_sweeps) is not int or max_sweeps < 1:
            raise ValueError('a positive sweep budget is required')
        if work is None:
            work = {}
        current, phases, prefix = root, [], [0]
        for time in range(period):
            if time == max_sweeps:
                raise ReceiverBudgetExceeded('receiver verification budget exhausted')
            if time == 0 and current[0] != amplitude:
                raise ValueError('receiver does not satisfy the drain requirement')
            phases.append(current)
            prefix.append(prefix[-1]+int(current[-1] == 1))
            source = list(current)
            source[0] += input_flux(amplitude, time)
            current = sweep(source)
            work['receiver_sweeps'] = work.get('receiver_sweeps', 0)+1
            work['receiver_gates'] = work.get('receiver_gates', 0)+len(root)-1
        if current != root:
            raise ValueError('receiver does not return after one input period')
        return cls(amplitude, tuple(phases), tuple(prefix))

    @property
    def period(self):
        return self.amplitude+2

    def _validate(self, cells, time):
        if type(cells) is not int or cells < 0 or type(time) is not int or time < 0:
            raise ValueError('nonnegative integer cell count and time required')

    def width(self, cells):
        self._validate(cells, 0)
        return 2+cells+len(self.receiver[0])

    def mass(self, cells):
        self._validate(cells, 0)
        return self.period+sum(self.receiver[0])+cells*self.amplitude

    def coordinate(self, cells, time, position):
        self._validate(cells, time)
        if type(position) is not int or not 0 <= position < self.width(cells):
            raise ValueError('coordinate outside the state')
        phase = time % self.period
        if position == 0:
            return self.period-phase
        if position == 1:
            return 0 if phase == 0 else self.period-1
        if position < 2+cells:
            return delay_value(self.amplitude, phase-(position-2))
        return self.receiver[(phase-cells) % self.period][position-2-cells]

    def state(self, cells, time=0):
        self._validate(cells, time)
        phase = time % self.period
        head = (self.period-phase, 0 if phase == 0 else self.period-1)
        middle = tuple(delay_value(self.amplitude, phase-j) for j in range(cells))
        return head+middle+self.receiver[(phase-cells) % self.period]

    def terminal_visits(self, cells, start, duration):
        self._validate(cells, start)
        if type(duration) is not int or duration < 0:
            raise ValueError('a nonnegative integer duration is required')
        laps, remainder = divmod(duration, self.period)
        first = (start-cells) % self.period
        last = first+remainder
        prefix, total = self.visit_prefix, self.visit_prefix[-1]
        tail = (prefix[last]-prefix[first] if last <= self.period else
                total-prefix[first]+prefix[last-self.period])
        return laps*total+tail


def capacity_family(*, work=None):
    return DelayFamily.compile(7, CAPACITY_RECEIVER, work=work)
