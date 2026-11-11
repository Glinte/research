"""Full completion queries from a supplied repeated particle certificate.

Compilation pays for all temporal profiles. Queries use a finite weighted
phase map, and return an exact compressed ordinary endpoint. No canonical
membership or cheap certificate discovery is inferred from this interface.
"""

from dataclasses import dataclass

from controlled_peak import velocity


class PumpLimit(Exception):
    pass


def natural(value, name, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


def iterate_weighted(successor, weights, repetitions, phase):
    """Power a finite weighted function by finding its reached cycle.

    At most 2p transitions are read, independently of repetitions; large
    integer arithmetic remains charged by its bit size in the theorem.
    """
    natural(repetitions, 'repetitions')
    p = len(successor)
    if (not p or len(weights) != p or type(phase) is not int or not 0 <= phase < p
            or any(type(s) is not int or not 0 <= s < p for s in successor)
            or any(type(w) is not int or w < 0 for w in weights)):
        raise ValueError('a nonnegative weighted phase function is required')
    remaining, elapsed, steps, seen = repetitions, 0, 0, {}
    while remaining and phase not in seen:
        seen[phase] = (steps, elapsed)
        elapsed += weights[phase]
        phase = successor[phase]
        remaining -= 1
        steps += 1
    if remaining:
        previous_steps, previous_elapsed = seen[phase]
        period = steps - previous_steps
        laps, remaining = divmod(remaining, period)
        elapsed += laps * (elapsed - previous_elapsed)
        while remaining:
            elapsed += weights[phase]
            phase = successor[phase]
            remaining -= 1
            steps += 1
    return phase, elapsed, steps


@dataclass(frozen=True)
class PumpPoint:
    repetitions: int
    phase: int


class ParticlePump:
    def __init__(self, head, block, max_work=10000000):
        natural(max_work, 'max_work', 1)
        self.work = {}
        self._maximum = max_work

        def charge(name, amount=1):
            total = self.work.get('selected_work', 0)
            if total + amount > max_work:
                raise PumpLimit('certificate work budget; no compiled pump')
            self.work[name] = self.work.get(name, 0) + amount
            self.work['selected_work'] = total + amount

        self.head = tuple((tuple(h), tuple(q)) for h, q in head)
        self.block = tuple((tuple(h), tuple(q)) for h, q in block)
        if not self.head or not self.block:
            raise ValueError('nonempty head and repeating block required')
        self.period = p = len(self.head[0][0])
        if not p:
            raise ValueError('nonempty temporal profiles required')
        self.height_bound = 1
        for h, q in self.head + self.block:
            charge('input_profile_coordinates', 2 * p)
            if (len(h) != p or len(q) != p or min(h) != 1
                    or any(type(x) is not int for x in h + q)
                    or any(x not in (-1, 0, 1) for x in q)
                    or any(abs(h[t] - h[(t + 1) % p]) > 1 for t in range(p))):
                raise ValueError('invalid contact-normalized frontier')
            self.height_bound = max(self.height_bound, max(h))
        if self.head[0] != ((1,) * p, (-1,) * p):
            raise ValueError('incorrect first-particle boundary')
        if self.head[-1] != self.block[-1] or 1 in self.head[-1][1]:
            raise ValueError('loop must close at an ordinary boundary')
        word = self.head + self.block
        for (h, q), (k, req) in zip(word, word[1:]):
            for t in range(p):
                gap = 1 + h[t] - k[t]
                if gap < 0 or q[t] not in (-1, int(gap == 0)):
                    raise ValueError('incompatible gap')
                incoming, outgoing = h[t] - h[(t + 1) % p], k[t] - k[(t + 1) % p]
                choices = []
                for joined in (False, True):
                    charge('carrier_evaluations')
                    try:
                        v = velocity(gap, incoming, joined)
                    except ValueError:
                        continue
                    if v == outgoing:
                        choices.append(int(joined))
                exact = -1 if choices == [0, 1] else choices[0] if choices else None
                if req[t] != exact:
                    raise ValueError('incorrect outgoing requirement')

        def erasure_map(profiles):
            delays, endpoints = [0] * p, list(range(p))
            for h, _ in reversed(profiles):
                # Backward scan finds every strictly positive next contact.
                following = None
                waits = [0] * p
                for time in range(2 * p - 1, -1, -1):
                    charge('next_contact_scan_entries')
                    if time < p:
                        if following is None:
                            raise AssertionError('normalized profile lost its contact')
                        waits[time] = following - time
                    if h[time % p] == 1:
                        following = time
                for t in range(p):
                    charge('phase_map_updates')
                    delay = waits[endpoints[t]]
                    delays[t] += delay
                    endpoints[t] = (endpoints[t] + delay) % p
            return tuple(endpoints), tuple(delays)

        self.block_successor, self.block_delays = erasure_map(self.block)
        _, self.head_clocks = erasure_map(self.head)
        self.terminal = tuple(int(h == 1) for h in self.head[-1][0])
        self.terminal_prefix = [0]
        for bit in self.terminal * 2:
            charge('terminal_prefix_entries')
            self.terminal_prefix.append(self.terminal_prefix[-1] + bit)
        self.terminal_sum = self.terminal_prefix[p]

    def point(self, repetitions, phase=0):
        natural(repetitions, 'repetitions')
        if type(phase) is not int:
            raise ValueError('integer phase required')
        return PumpPoint(repetitions, phase % self.period)

    def width(self, point):
        natural(point.repetitions, 'repetitions')
        return len(self.head) + len(self.block) * point.repetitions

    def _height(self, particle, phase):
        index = particle - 1
        frontier = (self.head[index] if index < len(self.head) else
                    self.block[(index - len(self.head)) % len(self.block)])
        return frontier[0][phase % self.period]

    def coordinate(self, point, index):
        """Read one occupancy in at most height_bound profile lookups."""
        natural(index, 'index')
        width = self.width(point)
        if index >= width:
            raise ValueError('coordinate outside the state')
        return sum(particle - self._height(particle, point.phase) == index
                   for particle in range(index + 1, min(width, index + self.height_bound) + 1))

    def materialize(self, point, max_width=1000000):
        """Explicit decoding costs the width and has a separate allocation cap."""
        natural(max_width, 'max_width', 1)
        width = self.width(point)
        if width > max_width:
            raise PumpLimit('explicit endpoint width budget')
        state = [0] * width
        for particle in range(1, width + 1):
            state[particle - self._height(particle, point.phase)] += 1
        return tuple(state)

    def _interval(self, point, elapsed):
        natural(elapsed, 'elapsed')
        start = (point.phase + 1) % self.period  # Post-sweep convention.
        laps, remainder = divmod(elapsed, self.period)
        visits = (laps * self.terminal_sum
                  + self.terminal_prefix[start + remainder] - self.terminal_prefix[start])
        endpoint = self.point(point.repetitions, point.phase + elapsed)
        return dict(endpoint=endpoint, elapsed=elapsed, terminal_visits=visits,
                    terminal_parity=visits % 2)

    def power(self, point, elapsed):
        self.width(point)
        return self._interval(point, elapsed)

    def completion(self, point):
        self.width(point)
        phase, elapsed, reads = iterate_weighted(self.block_successor, self.block_delays,
                                                point.repetitions, point.phase % self.period)
        elapsed += self.head_clocks[phase]
        result = self._interval(point, elapsed)
        result['work'] = dict(phase_function_entries=2 * self.period,
                              weighted_transitions=reads, output_integer_bits=elapsed.bit_length())
        return result
