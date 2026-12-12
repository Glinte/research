"""First parity mismatch on a nonempty Catalan word.

Input is promised Catalan. None means the whole state is in an even
sector. A final unpaired cell is compared against a virtual zero.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class Front:
    site: int
    mass: int  # strictly before the first mismatched pair
    incoming: int
    outgoing: int


def front(x):
    """Read both incident directions from the current state in one scan."""
    if not x:
        raise ValueError("expected a nonempty Catalan word")
    start = 1 - x[0] % 2
    mass = carry = x[0] if start else 0
    for i in range(start, len(x), 2):
        a = x[i]
        b = x[i + 1] if i + 1 < len(x) else 0
        if (a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1):
            mass += a + b
            # Last cell of the swept prefix. A virtual leading zero
            # implements the aligned start.
            if carry:
                carry = b + 1 if a else 0
            elif not a:
                carry = b
            else:
                carry = 0 if a == 1 else b + 1
            continue
        if i == 0:
            return Front(0, 0, -int(b != 0), int(a != 1))
        incoming = 1 if a and (a % 2 == 0 or not b) else -1
        if a == 0:
            advance = carry == 0
        elif a == 1:
            advance = carry != 0
        else:
            advance = a % 2 == 1
        return Front(i, mass, incoming, 1 if advance else -1)
    return None
