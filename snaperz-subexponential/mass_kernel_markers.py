"""Short windows of paired bits between positive saturation levels."""

from height_rows import local


def rightmost(columns, phase=1):
    """Last inspected phase of each successive lift for one predecessor query.

    The columns are in increasing level order with phase zero first. The
    result keeps unreduced phase indices even when a period changes.
    """
    path = [phase]
    for column in columns[1:]:
        value = column[phase % len(column)]
        for _ in column:
            phase += 1
            if column[phase % len(column)] != value:
                break
        else:
            raise ValueError("constant lift")
        path.append(phase)
    return tuple(path)


def lower(bits, gap):
    """Recover the previous paired marker, on a promised window of its lift.

    The binary columns just above the two saturations are gap levels
    apart. The input lists their upper bits at consecutive odd phases.
    Incomplete predecessor calculations at the right determine ones
    by the zero test in height-rows.md.
    """
    if type(gap) is not int or gap < 4 or gap % 2:
        raise ValueError("use a positive saturation gap, even and at least four")
    if len(bits) < gap-1 or any(b not in (0, 1) for b in bits):
        raise ValueError("at least gap-1 paired bits are needed")
    z = tuple(b for b in bits for _ in range(2))[1:-1]
    for _ in range(gap-1):
        z = local(z)
    return tuple(int(2*i >= len(z) or z[2*i] != 0) for i in range(len(bits)-gap+2))


def choices(bits, gaps):
    """Recover bits at the first phase, using gaps in increasing level order."""
    out = [bits[0]]
    for gap in reversed(gaps):
        bits = lower(bits, gap)
        out.append(bits[0])
    return tuple(reversed(out))
