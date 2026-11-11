"""Exact nested seven-cell passage to a one-parameter section.

This handles one proved family, not arbitrary seven-cell inputs.
See seven-cell-nested-channel.md for the complete first-entrance proof.
"""


def _check(q, a, c, minimum_a):
    if any(type(x) is not int for x in (q, a, c)) or q < 5 or a < minimum_a or c < 7:
        raise ValueError(f'integers q>=5, a>={minimum_a}, c>=7 required')


def channel_round(q, a, c):
    """One complete controller lap from (1,1,2,3,4q,a,c)."""
    _check(q, a, c, 19)
    mass = 4 * q + a + c + 7
    return dict(endpoint=(1, 1, 2, 3, 4 * q, a - 5, c + 5),
                elapsed=q * (mass + 12) + 5, terminal_visits=5 * q,
                head_one_returns=8 * q + 2)


def enter_channel(q, a, c):
    """First entrance to head one with at least four tail cells <=6.

    Source: (1,1,2,3,4q,a,c). One division replaces all nested repeats.
    Counts use pre-sweep terminal-one observations, including the source
    and excluding the endpoint.
    """
    _check(q, a, c, 14)
    rounds, residue = divmod(a - 14, 5)
    final_a = residue + 14
    mass = 4 * q + a + c + 7
    return dict(endpoint=(1, 1, c + 5 * rounds + 10, 4 * q, 3, 4, final_a - 12),
                elapsed=rounds * (q * (mass + 12) + 5) + 4 * q + final_a + 11,
                terminal_visits=5 * q * rounds + 4,
                head_one_returns=rounds * (8 * q + 2) + 8,
                controller_rounds=rounds)


def in_target_section(state):
    return len(state) == 7 and state[0] == 1 and sum(x <= 6 for x in state[1:]) >= 4


def first_return_channel(q, a):
    """Positive first S return from (1,2,0,2,4q,a,4), q>=5, a>=19."""
    _check(q, a, 7, 19)
    rounds, residue = divmod(a - 14, 5)
    final_a = residue + 14
    mass = 4 * q + a + 9
    return dict(endpoint=(1, 1, 5 * rounds + 12, 4 * q, 3, 4, final_a - 12),
                elapsed=rounds * (q * (mass + 12) + 5) + 4 * q + final_a + 9,
                terminal_visits=5 * q * rounds + 4,
                head_one_returns=rounds * (8 * q + 2) + 7,
                controller_rounds=rounds)
