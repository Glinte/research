"""Canonical counting reduction to critical rings of initial height two.

The fixed buffers and coprime arithmetic come from stopped_embedding.py.
No canonical or ring period is computed by the constructor or decoder.
"""

from snaperz import sweep
from stopped_embedding import recover_count, validate_catalan


HEIGHT_TWO_BUFFERS = {4: (1, 3, 1, 1, 0), 11: (3, 0, 2, 1, 1, 0)}


def embed(state, buffer_period=4, phase=0):
    """Leading zero, selected buffer phase, then the supplied Catalan state."""
    x = validate_catalan(state)
    if type(buffer_period) is not int or buffer_period not in HEIGHT_TWO_BUFFERS:
        raise ValueError('buffer period must be 4 or 11')
    if type(phase) is not int:
        raise ValueError('integer buffer phase required')
    buffer = HEIGHT_TWO_BUFFERS[buffer_period]
    for _ in range(phase % buffer_period):
        buffer = sweep(buffer)
    return (0,) + buffer + x


def canonical_source(width, buffer_period=4):
    """An explicit critical ring of width n+6 or n+7 and initial height two."""
    if type(width) is not int or width < 1:
        raise ValueError('positive integer canonical width required')
    return embed((1,) * width, buffer_period)


def inner_state(embedded, buffer_period=4):
    if type(buffer_period) is not int or buffer_period not in HEIGHT_TWO_BUFFERS:
        raise ValueError('buffer period must be 4 or 11')
    offset = 1 + len(HEIGHT_TWO_BUFFERS[buffer_period])
    if len(embedded) <= offset:
        raise ValueError('embedded state is too short')
    return tuple(embedded[offset:])


def recover_ring_count(width, period4, period11, last_one_parity11):
    """Decode supplied exact ring periods and the 11-source last-bit parity.

    Arithmetic consistency does not certify supplied oracle answers. For
    these embeddings the observable is the actual last ring coordinate.
    """
    return recover_count(width, period4, period11, last_one_parity11)
