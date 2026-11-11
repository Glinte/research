"""Explicit exponential families of locally admissible contact profiles.

The witnesses concern forward profile construction. No assertion that
every generated profile extends to a full erodible state is made.
"""


def motif_frontier(delays):
    delays = tuple(delays)
    if not delays or any(type(d) is not int or d < 0 for d in delays):
        raise ValueError("a nonempty list of nonnegative integer delays is required")
    flux, required = [], []
    for delay in delays:
        flux.extend((-2,)+(0,)*(delay+2)+(1, 1, 0))
        required.extend((2,)+(-1,)*(delay+1)+(0, -1, -1, -1))
    return tuple(flux), tuple(required)


def motif_column(delays, low_choices):
    delays, low_choices = tuple(delays), tuple(low_choices)
    if len(delays) != len(low_choices) or any(bit not in (0, 1) for bit in low_choices):
        raise ValueError("one binary choice per motif is required")
    if not any(low_choices):
        raise ValueError("at least one low choice is needed for a contact")
    flux, _ = motif_frontier(delays)
    occupancy = tuple(value for delay, low in zip(delays, low_choices)
                      for value in (2,)+(0,)*(delay+3)+((1 if low else 3),)*2)
    period = len(flux)
    outgoing, required = [], []
    for t, value in enumerate(occupancy):
        before = value+flux[t]
        sent = before-occupancy[(t+1) % period]
        outgoing.append(sent)
        required.append(-sent if before == 1 else -1)
    return tuple(outgoing), tuple(required), occupancy[0]


def motif_degree(delays):
    flux, _ = motif_frontier(delays)
    number = (1 << len(delays))-1
    return {"period": len(flux), "independent_choices": len(delays),
            "columns": number,
            "rotation_class_lower_bound": (number+len(flux)-1)//len(flux)}


def terminal_forcing_pattern(flux, required):
    """Find a three-phase certificate excluding every internal next cell."""
    from periodic_contact_transfer import contact_heights
    heights, period = contact_heights(flux), len(flux)
    return next((t for t in range(period)
                 if heights[t] == 1 and flux[t] == 0 and required[t] == 0
                 and flux[(t+1) % period] == 1 and required[(t+2) % period] == 1),
                None)


def recognize_motifs(flux, required):
    """Recognize the independent-choice family, allowing arbitrary rotation."""
    word = tuple(zip(flux, required))
    if not word:
        return None
    try:
        shift = word.index((-2, 2))
    except ValueError:
        return None
    word = word[shift:]+word[:shift]
    position, delays = 0, []
    while position < len(word):
        if word[position] != (-2, 2):
            return None
        position += 1
        idle_start = position
        while position < len(word) and word[position] == (0, -1):
            position += 1
        idles = position-idle_start
        if idles < 1 or word[position:position+4] != ((0, 0), (1, -1), (1, -1), (0, -1)):
            return None
        delays.append(idles-1)
        position += 4
    return tuple(delays), shift


def productive_motif_column(flux, required):
    """The unique next column of this family that can reach any acceptance.

    Every other locally admissible column has a terminal-forcing pattern
    together with a surplus of height three, so it cannot accept or
    continue. The all-low column admits exactly one terminal cell.
    """
    recognized = recognize_motifs(flux, required)
    if recognized is None:
        return None
    delays, shift = recognized
    outgoing, following, _ = motif_column(delays, (1,)*len(delays))
    occupancy = tuple(value for delay in delays for value in (2,)+(0,)*(delay+3)+(1, 1))
    if shift:
        outgoing = outgoing[-shift:]+outgoing[:-shift]
        following = following[-shift:]+following[:-shift]
    first = occupancy[-shift % len(occupancy)]
    return {"column": (outgoing, following, first),
            "motifs": len(delays), "local_columns": (1 << len(delays))-1,
            "discarded_columns": (1 << len(delays))-2}


def reset_frontier(bits):
    """A first-column frontier for a nonempty cyclic independent set."""
    bits = tuple(bits)
    period = len(bits)
    if (not period or any(bit not in (0, 1) for bit in bits) or not any(bits)
            or any(bits[t] and bits[(t+1) % period] for t in range(period))):
        raise ValueError("a nonempty cyclic binary word without adjacent ones is required")
    head = [0]*period
    next_reset = None
    for t in range(2*period-1, -1, -1):
        if bits[t % period]:
            next_reset = t
        if t < period:
            head[t] = 1+next_reset-t
    flux = tuple(head[t]-head[(t+1) % period] for t in range(period))
    required = tuple(head[(t+1) % period]-1 if head[t] == 1 else -1
                     for t in range(period))
    return flux, required


def first_row_lower_bound(period):
    if type(period) is not int or period < 2:
        raise ValueError("integer period at least two required")
    previous, current = 2, 1
    for _ in range(2, period+1):
        previous, current = current, previous+current
    number = current-1  # Nonempty independent sets of the temporal cycle.
    return {"period": period, "distinct_frontiers": number,
            "rotation_class_lower_bound": (number+period-1)//period}
