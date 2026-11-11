"""Packet returns inside balanced suffixes, with all incoming guards charged.

The guard is literal prefix evolution. This does not accelerate its clock;
see canonical-packet-coverage.md for the even-sector exclusion and scope.
"""

from bounded_three import shield_block
from packet_return_counter import packet_return
from sixteen_section import is_catalan
from snaperz import sweep
from wave_suffix_return import PacketState, LiteralTailPowers


def packet_suffixes(state):
    """Yield (cut, packet) for every closed-family balanced proper suffix.

    The caller supplies a Catalan state. This scans coordinates, not time.
    Different background lengths, when valid, are separate candidates.
    """
    state = tuple(state)
    if not state or not is_catalan(state):
        raise ValueError('a nonempty Catalan state is required')
    height, n = 0, len(state)
    for cut in range(n-4):
        if (cut and height == 0 and state[cut] >= 3
                and state[cut+1:cut+3] == (2, 0)):
            h = state[cut]-2
            for k in range(max(4, (n-cut+3)//2), n-cut-h+1):
                m = n-cut-k
                if m < h or k < m+2:
                    continue
                if state[cut+1:cut+k] == shield_block(k)[1:]:
                    yield cut, PacketState(k, h, state[cut+k:])
        height += state[cut]-1


def guarded_return(prefix, packet, powers=None):
    """Construct one packet return if its incoming boundary stays inactive.

    A positive terminal value after a prefix sweep is the first contact.
    Contact exactly at the proposed endpoint is rejected too. On success,
    the endpoint, elapsed time and terminal count are exact for the whole
    concatenation. No whole-source sweeps are used by this constructor.
    """
    prefix = tuple(prefix)
    if not prefix or not is_catalan(prefix):
        raise ValueError('a nonempty Catalan prefix is required')
    if not isinstance(packet, PacketState):
        raise ValueError('a PacketState is required')
    k, h = packet.background_width, packet.packet
    if k < h+2:
        raise ValueError('background width must be at least packet mass plus two')
    duration = 3*k+h-6
    current = prefix
    for elapsed in range(1, duration+1):
        current = sweep(current)
        if current[-1]:
            return dict(status='incoming_interaction', endpoint=None,
                        elapsed=None, terminal_visits=None, terminal_parity=None,
                        candidate_duration=duration, first_interaction=elapsed,
                        prefix_sweeps=elapsed, prefix_gates=(len(prefix)-1)*elapsed,
                        source_sweeps=0)
    if powers is None:
        powers = LiteralTailPowers()
    result = packet_return(packet, powers)
    return dict(status='complete', endpoint=current+result['endpoint'].materialize(),
                elapsed=duration, terminal_visits=result['terminal_visits'],
                terminal_parity=result['terminal_parity'],
                packet_endpoint=result['endpoint'], candidate_duration=duration,
                first_interaction=None, prefix_sweeps=duration,
                prefix_gates=(len(prefix)-1)*duration, source_sweeps=0)
