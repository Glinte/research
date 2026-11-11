"""One exact wave/suffix interaction, with charged shorter power queries.

The result has a variable head packet. Iteration of that larger packet
is not solved here; see wave-suffix-return.md.
"""

from dataclasses import dataclass

from bounded_three import shield_block


class PowerBudgetExceeded(RuntimeError):
    pass


@dataclass(frozen=True, slots=True)
class PacketState:
    background_width: int
    packet: int
    tail: tuple

    def __post_init__(self):
        k, packet, tail = self.background_width, self.packet, tuple(self.tail)
        if type(k) is not int or k < 4 or type(packet) is not int or packet < 1:
            raise ValueError('background width >= 4 and positive packet required')
        height = packet
        for value in tail:
            if type(value) is not int or value < 0:
                raise ValueError('nonnegative integer tail entries required')
            height += value-1
            if height < 0:
                raise ValueError('tail violates the Catalan prefix condition')
        if height:
            raise ValueError('packet and tail do not balance')
        object.__setattr__(self, 'tail', tail)

    @property
    def width(self):
        return self.background_width+len(self.tail)

    def materialize(self):
        prefix = list(shield_block(self.background_width))
        prefix[0] += self.packet
        return tuple(prefix)+self.tail


class LiteralTailPowers:
    """Exact suffix powers with cycle skipping and a cumulative sweep cap.

    The suffixes can have less mass than width. Terminal counts are
    integer occupancy sums; in the theorem's valid queries they are bits.
    The supplied source wave is never constructed or swept here.
    """

    def __init__(self, max_sweeps=100000):
        if type(max_sweeps) is not int or max_sweeps < 0:
            raise ValueError('nonnegative integer sweep budget required')
        self.max_sweeps = max_sweeps
        self.work = dict(queries=0, sweeps=0, gates=0, recorded_states=0,
                         peak_saved_states=0)

    def power(self, state, duration):
        state = tuple(state)
        if (type(duration) is not int or duration < 0
                or any(type(a) is not int or a < 0 for a in state)):
            raise ValueError('nonnegative integer state and duration required')
        self.work['queries'] += 1
        if not state or duration == 0:
            return state, 0
        root, x = state, list(state)
        orbit, counts = [root], [0]
        self.work['recorded_states'] += 1
        self.work['peak_saved_states'] = max(self.work['peak_saved_states'], 1)
        while True:
            if self.work['sweeps'] >= self.max_sweeps:
                raise PowerBudgetExceeded('cumulative suffix sweep budget exhausted')
            terminal = x[-1]
            for i in range(len(x)-1):
                if x[i] == 1:
                    x[i], x[i+1] = x[i+1]+1, 0
                elif x[i] >= 2:
                    x[i] -= 1
                    x[i+1] += 1
            self.work['sweeps'] += 1
            self.work['gates'] += len(x)-1
            counts.append(counts[-1]+terminal)
            steps = len(counts)-1
            if steps == duration:
                return tuple(x), counts[-1]
            if tuple(x) == root:
                laps, residual = divmod(duration, steps)
                return orbit[residual], laps*counts[-1]+counts[residual]
            orbit.append(tuple(x))
            self.work['recorded_states'] += 1
            self.work['peak_saved_states'] = max(self.work['peak_saved_states'], len(orbit))


def round_trip(background_width, tail, powers=None):
    """Return an exact compact endpoint, elapsed clock and terminal count.

    Input is (B_(k,0)+e_0)||tail. The tail has width m, mass m-1,
    and prefix surplus at least -1. Only two suffix powers are evaluated.
    """
    initial = PacketState(background_width, 1, tuple(tail))
    if powers is None:
        powers = LiteralTailPowers()
    k, z = initial.background_width, initial.tail
    before, after = k-3, 2*k-2
    y, first_visits = powers.power(z, before)
    w, second_visits = powers.power(y[1:], after)
    endpoint = PacketState(k, 1+y[0], (0,)+w)
    visits = first_visits+second_visits
    return dict(endpoint=endpoint, elapsed=before+after,
                terminal_visits=visits, terminal_parity=visits % 2,
                absorbed_mass=y[0], power_durations=(before, after),
                query_widths=(len(z), len(z)-1), source_sweeps=0)
