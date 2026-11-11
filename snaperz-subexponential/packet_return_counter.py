"""Closed arithmetic return dynamics for packets on a long three-cycle background.

This counts complete cycles in a noncanonical family. See packet-return-counter.md.
All shorter power construction is charged, including injected one-step sweeps.
"""

from math import comb

from wave_suffix_return import PacketState, LiteralTailPowers, PowerBudgetExceeded


def packet_return(state, powers=None):
    """One first return to the packet section, with exact terminal visits.

    The single-step promise is k >= h+2. For closure of the complete
    controller domain, use k >= m+2 where m is the fixed suffix width.
    """
    if not isinstance(state, PacketState):
        raise ValueError('a PacketState is required')
    k, h, z = state.background_width, state.packet, state.tail
    if k < h+2:
        raise ValueError('background width must be at least packet mass plus two')
    if powers is None:
        powers = LiteralTailPowers()
    y, visits = powers.power(z, k-3)
    w, collision_visits = powers.power(y[1:], 1)
    visits += collision_visits
    u = (0,)+w
    for _ in range(h-1):
        # h>=2 implies m>=2, so adding at the head does not alter the
        # terminal value recorded before this injected sweep.
        u, pulse_visits = powers.power((u[0]+1,)+u[1:], 1)
        visits += pulse_visits
    u, return_visits = powers.power(u, 2*k-3)
    visits += return_visits
    endpoint = PacketState(k, y[0]+1, u)
    return dict(endpoint=endpoint, elapsed=3*k+h-6,
                terminal_visits=visits, terminal_parity=visits % 2,
                absorbed_mass=y[0], injected_units=h-1,
                source_sweeps=0)


def controller_size(suffix_width):
    """C_(m+1)-C_m, the number of possible (packet, suffix) states."""
    if type(suffix_width) is not int or suffix_width < 1:
        raise ValueError('positive integer suffix width required')
    m = suffix_width
    return comb(2*m+2, m+1)//(m+2)-comb(2*m, m)//(m+1)


def count_packet_cycle(initial, max_returns=100000, max_tail_sweeps=1000000):
    """Exact primitive period and integer terminal count for the supplied family.

    Budgets are cumulative. An incomplete result never reports a period
    or a complete-cycle terminal count. No source states are materialized.
    """
    if not isinstance(initial, PacketState):
        raise ValueError('a PacketState is required')
    k, m = initial.background_width, len(initial.tail)
    if k < m+2:
        raise ValueError('closed-family promise requires background width >= suffix width+2')
    if type(max_returns) is not int or max_returns < 0:
        raise ValueError('nonnegative integer return budget required')
    powers = LiteralTailPowers(max_tail_sweeps)
    state, elapsed, visits, returns = initial, 0, 0, 0
    while returns < max_returns:
        try:
            block = packet_return(state, powers)
        except PowerBudgetExceeded:
            status = 'tail_budget'
            break
        state = block['endpoint']
        elapsed += block['elapsed']
        visits += block['terminal_visits']
        returns += 1
        if state == initial:
            return dict(status='complete', width=initial.width,
                        background_width=k, suffix_width=m,
                        period=elapsed, terminal_visits=visits,
                        terminal_parity=visits % 2, returns=returns,
                        controller_states_bound=controller_size(m),
                        source_sweeps=0, tail_work=powers.work)
    else:
        status = 'return_budget'
    return dict(status=status, width=initial.width, background_width=k,
                suffix_width=m, period=None, terminal_visits=None,
                terminal_parity=None, returns=returns,
                partial_elapsed=elapsed, partial_terminal_visits=visits,
                controller_states_bound=controller_size(m),
                source_sweeps=0, tail_work=powers.work)
