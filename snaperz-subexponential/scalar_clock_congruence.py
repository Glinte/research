"""Erodible witnesses against congruence-preserving scalar clock formulas.

All targets are concatenations of roots, so membership follows from root
append closure. The clocks and all-width padding are proved in the
accompanying document. No long orbit is needed to construct a witness.
"""


def root(width):
    if type(width) is not int or width < 1:
        raise ValueError('positive root width required')
    return (width,) + (0,) * (width - 1)


# Common prefix, trailing ones, independently checked clocks.
SMALL_SECTION_CASES = {
    7: ((), 3, (4, 13)),
    8: ((), 4, (6, 15)),
    9: ((2, 0), 3, (4, 17)),
    10: ((2, 0), 4, (6, 19)),
    11: ((1, 1, 1), 4, (6, 13)),
    12: ((2, 0, 2, 0), 4, (6, 23)),
    13: ((6, 0, 0, 0, 0, 0), 3, (4, 21)),
    14: ((1, 1, 1, 1, 2, 0), 4, (6, 17)),
}


def section_witness(width):
    """Same occupancy parities, opposite clock parities, inside c=chi=eta=0."""
    if type(width) is not int or width < 7:
        raise ValueError('section witness requires integer width >=7')
    if width in SMALL_SECTION_CASES:
        prefix, trailing, clocks = SMALL_SECTION_CASES[width]
    else:
        prefix, trailing, clocks = root(width - 7), 3, (4, 13)
    left = prefix + root(4) + (1,) * trailing
    right = prefix + root(2) + root(2) + (1,) * trailing
    return left, right, clocks


def interior_witness(width, modulus):
    """Congruent modulo m, but first inverse waits m and m-1.

    A root prefix of width at least four fixes both known root colors.
    The right suffix has width m+1 and its first m steps are independent
    of any left boundary, by inverse-sweep propagation speed.
    """
    if (type(width) is not int or type(modulus) is not int
            or modulus < 2 or width < modulus + 5):
        raise ValueError('integer modulus >=2 and width >=modulus+5 required')
    prefix = root(width - modulus - 1)
    return (prefix + root(modulus + 1),
            prefix + root(1) + root(modulus), (modulus, modulus - 1))


def integer_valued_degree_bound(width):
    """Lower bound for globally integer-valued polynomial inverse-wait formulas."""
    if type(width) is not int or width < 9:
        raise ValueError('integer width >=9 required')
    return 1 << ((width - 5).bit_length() - 1)


def linear_clock_target(trailing):
    if type(trailing) is not int or trailing < 3:
        raise ValueError('integer trailing run >=3 required')
    return root(2) + root(2) + (1,) * trailing
