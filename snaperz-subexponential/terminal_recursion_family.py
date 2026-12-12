"""A weighted Dyck seed for the arithmetic injection and tail-power families."""

from arithmetic_return_family import CANONICAL_FAMILIES, Family
from terminal_recursion_local import Lifts, Local
from terminal_recursion_translation import Suffixes, Translated


class Reservoir(Translated):
    """Use one leaf with q stays and charge d-1 extra at the root descent."""

    def __init__(self, family, suffixes, cache_size=None):
        if not isinstance(family, Family):
            raise ValueError("an arithmetic family is required")
        self.family = family
        super().__init__(suffixes, cache_size)

    def stays(self, i):
        if not i:
            return self.family.q
        return super().stays(i)

    def descent_delay(self, i, side):
        if side and self.run(i) == len(i)+1:
            return self.family.d-1
        return 0

    def cost(self, i, head):
        side = (self.stays(i)+head) % 2
        return super().cost(i, head)+self.descent_delay(i, side)

    def unmatch(self, i):
        if not i:
            return (), self.family.d+1
        return super().unmatch(i)

    def packed(self, m):
        """Total clock and last-site visits for the packed mass-m family lap."""
        if type(m) is not int or m < 1:
            raise ValueError("positive family mass required")
        if m == 1:
            return self.family.constant+1, self.family.q+1
        return self.count(m+1)


class LiftedReservoir(Lifts, Reservoir):
    """Translate individual queries into an ordinary, unweighted suffix solver."""

    def __init__(self, family, ordinary, cache_size=None):
        if not isinstance(ordinary, Local):
            raise ValueError("an ordinary local solver is required")
        super().__init__(family, ordinary.suffixes, cache_size)
        self.ordinary = ordinary
        self.limit = ordinary.limit


def count(n, removed=16, suffixes=None):
    """Physical packed period and terminal visits from a certified kernel."""
    if type(n) is not int or removed not in CANONICAL_FAMILIES or n <= removed:
        raise ValueError("certified kernel smaller than the width required")
    if suffixes is None:
        suffixes = Suffixes(min(9, max(3, n-removed)))
    return Reservoir(CANONICAL_FAMILIES[removed], suffixes).packed(n-removed)
