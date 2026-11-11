"""Exact singleton absorption by waves and section packets.

The input times are supplied, not inferred from an uncomputed prefix.
An unsupported arrival stops the wave summary before that tick.
"""

from dataclasses import dataclass

from bounded_four_wave import wave_period, wave_state
from deletion_code_counter import erase_with_bit
from sixteen_section import is_catalan
from wave_suffix_return import PacketState, LiteralTailPowers


@dataclass(frozen=True, slots=True)
class WavePhase:
    width: int
    phase: int = 0

    def __post_init__(self):
        period = wave_period(self.width)
        if type(self.phase) is not int:
            raise ValueError('an integer phase is required')
        object.__setattr__(self, 'phase', self.phase % period)

    @property
    def period(self):
        return wave_period(self.width)

    def materialize(self):
        return wave_state(self.width, self.phase)

    def advance(self, duration):
        if type(duration) is not int or duration < 0:
            raise ValueError('a nonnegative integer duration is required')
        return WavePhase(self.width, self.phase+duration)

    def arrival(self):
        """Prepend a singleton and sweep once, or report loss of this family.

        A successful step has no terminal departure. None says only that
        the growing wave formula does not apply, not what happens later.
        """
        t = self.phase
        if t != 0 and t % 3 != 1:
            return None
        return WavePhase(self.width+1, self.period+2 if t == 0 else t+2)

    def paired_arrivals(self, count):
        """Input (1,0)^count, without expanding its arrival ticks."""
        if type(count) is not int or count < 0:
            raise ValueError('a nonnegative integer pair count is required')
        if not count:
            return self
        if self.phase != 0 and self.phase % 3 != 1:
            return None
        return WavePhase(self.width+count, 0 if self.phase == 0
                         else self.phase+3*count)


def drive_wave(initial, arrivals, horizon):
    """Advance through explicit arrival times, skipping every empty gap.

    Return an exact compact endpoint and zero terminal count up to the
    horizon, or stop immediately before the first unsupported arrival.
    Successful terminal counts also equal erasing-queue departures (zero).
    """
    if not isinstance(initial, WavePhase):
        raise ValueError('a WavePhase is required')
    arrivals = tuple(arrivals)
    if (type(horizon) is not int or horizon < 0
            or any(type(t) is not int or not 1 <= t <= horizon for t in arrivals)
            or any(a >= b for a, b in zip(arrivals, arrivals[1:]))):
        raise ValueError('increasing positive arrivals within a nonnegative horizon required')
    current, clock, accepted = initial, 0, 0
    for tick in arrivals:
        current = current.advance(tick-clock-1)
        clock = tick-1
        following = current.arrival()
        if following is None:
            return dict(status='phase_escape', endpoint=current, elapsed=clock,
                        terminal_visits=0, accepted_arrivals=accepted,
                        first_unsupported_arrival=tick, source_sweeps=0,
                        arrival_tests=accepted+1, gap_updates=accepted+1)
        current, clock = following, tick
        accepted += 1
    return dict(status='complete', endpoint=current.advance(horizon-clock),
                elapsed=horizon, terminal_visits=0, accepted_arrivals=accepted,
                first_unsupported_arrival=None, source_sweeps=0,
                arrival_tests=accepted, gap_updates=accepted+1)


def packet_arrival_pairs(initial, count, powers=None):
    """Exact (1,0)^count input for ordinary sweeps without terminal erasure.

    Each pair prepends one coordinate and takes two sweeps. The packet
    mass and suffix width stay fixed; the background grows by one.
    Terminal counts need not be zero, so the generic packet result is
    not an erasing-queue formula.
    """
    if not isinstance(initial, PacketState):
        raise ValueError('a PacketState is required')
    if type(count) is not int or count < 0:
        raise ValueError('a nonnegative integer pair count is required')
    if powers is None:
        powers = LiteralTailPowers()
    tail, visits = powers.power(initial.tail, 2*count)
    endpoint = PacketState(initial.background_width+count, initial.packet, tail)
    return dict(endpoint=endpoint, elapsed=2*count, inserted_units=count,
                terminal_visits=visits, terminal_parity=visits % 2,
                source_sweeps=0)


def absorb_prefix(prefix, wave, tail=(), max_prefix_sweeps=100000, powers=None):
    """Move a balanced cut left as a wave absorbs actual prefix deletions.

    Prefix erasure is literal and charged. The wave stays compact; the
    ordinary tail is powered once after finding the supported duration.
    An unsupported arrival is not executed. The returned compact pieces
    concatenate to the exact full ordinary-sweep endpoint.
    """
    prefix, tail = tuple(prefix), tuple(tail)
    if ((prefix and not is_catalan(prefix)) or (tail and not is_catalan(tail))
            or not isinstance(wave, WavePhase)
            or type(max_prefix_sweeps) is not int or max_prefix_sweeps < 0):
        raise ValueError('Catalan factors, a WavePhase, and a nonnegative budget required')
    elapsed, accepted, prefix_sweeps, prefix_gates = 0, 0, 0, 0
    status = 'prefix_absorbed' if not prefix else 'sweep_budget'
    unsupported = None
    while prefix and prefix_sweeps < max_prefix_sweeps:
        following, bit = erase_with_bit(prefix)
        prefix_sweeps += 1
        prefix_gates += len(prefix)-1
        next_wave = wave.arrival() if bit else wave.advance(1)
        if next_wave is None:
            status, unsupported = 'phase_escape', elapsed+1
            break
        prefix, wave = following, next_wave
        elapsed += 1
        accepted += bit
        if not prefix:
            status = 'prefix_absorbed'
    if powers is None:
        powers = LiteralTailPowers()
    tail, visits = powers.power(tail, elapsed)
    return dict(status=status, prefix=prefix, wave=wave, tail=tail,
                elapsed=elapsed, terminal_visits=visits, terminal_parity=visits % 2,
                accepted_arrivals=accepted, first_unsupported_arrival=unsupported,
                prefix_sweeps=prefix_sweeps, prefix_gates=prefix_gates,
                source_sweeps=0)
