"""Exact cut witnesses and a native family with a linear interacting core.

This is a diagnostic and a structural obstruction, not a fast counter.
The finest independent partition is certified by replaying the supplied
interval. Its construction is deliberately charged in the audit.
"""

from erasure_marginal_clock import natural


def _width(width):
    natural(width, 'width', 6)
    if width % 2:
        raise ValueError('even width required')


def seed(width):
    _width(width)
    return (width - 2, 0, 2) + (0,) * (width - 3)


def expansion_state(width, time):
    """Exact states from the seed through its first descent to head one."""
    _width(width)
    natural(time, 'time')
    if time > width - 3:
        raise ValueError('time exceeds the proved expansion interval')
    if time == 0:
        return seed(width)
    return ((width - 2 - time, 3) + (1,) * (time - 1)
            + (0,) * (width - time - 1))


def low_source(width):
    _width(width)
    return (2, 3) + (1,) * (width - 5) + (0,) * 3


def flux_sweep(source):
    """Return one ordinary sweep and signed flux at cuts 1,...,n-1."""
    if any(type(value) is not int or value < 0 for value in source):
        raise ValueError('nonnegative integer occupancies required')
    state, flux = list(source), []
    for i in range(len(state) - 1):
        left, right = state[i], state[i + 1]
        sent = -right if left == 1 else int(left >= 2)
        flux.append(sent)
        state[i] -= sent
        state[i + 1] += sent
    return tuple(state), tuple(flux)


def component_widths(width, active_cuts):
    """Connected intervals after retaining every witnessed active cut."""
    natural(width, 'width')
    active = set(active_cuts)
    if any(type(k) is not int or not 1 <= k < width for k in active):
        raise ValueError('invalid cut')
    if not width:
        return ()
    boundaries = [0] + [k for k in range(1, width) if k not in active] + [width]
    return tuple(b - a for a, b in zip(boundaries, boundaries[1:]))


def interval_certificate(source, horizon, sweep_cap=10000):
    natural(horizon, 'horizon')
    natural(sweep_cap, 'sweep_cap')
    if horizon > sweep_cap:
        raise ValueError('diagnostic sweep cap exceeded')
    source = tuple(source)
    state, witnesses = source, {}
    for time in range(horizon):
        state, flux = flux_sweep(state)
        for cut, value in enumerate(flux, 1):
            if value and cut not in witnesses:
                witnesses[cut] = (time, value)
    widths = component_widths(len(source), witnesses)
    return dict(source=source, horizon=horizon, endpoint=state,
                first_active_witnesses=[dict(cut=k, time=t, flux=f)
                                        for k, (t, f) in sorted(witnesses.items())],
                component_widths=widths, largest_component=max(widths, default=0),
                work=dict(sweeps=horizon, gates=horizon * max(0, len(source) - 1),
                          flux_checks=horizon * max(0, len(source) - 1)))
