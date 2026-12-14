# A short section on every ordinary cycle

The [terminal path](terminal-turns.md) has a second clock with a
useful interpretation away from the packed component. Let F and N
denote its mirror and second matching, in both copies combined.
Use d=n−2 for n≥2. Write v for a vertex, w=(z,c) for its turn,
m=|c|, a for the head of c or zero at empty, and ℓ=1 on the
lower copy, 0 on top. Let (b,e) be its pair of vertex weights,
including the lower correction.

Put ψ=m−ℓ. Write pre(z,c) for the row just before release,

    pre(z,c) = z || P(A(1 || K c)),

using prime enclosure P and the inverse triangle K of the
[path proof](terminal-turns.md#following-the-turns-in-one-terminal-gap).
Mark the following row of width n,

    X(v) = pre(turn of Fv) || 1^ℓ.

**The first return of inverse sweep I on the marked rows is FN.**
For v' = FNv, the duration and number of terminal visits are

    t(v) = b(v) + ψ(v') − ψ(v),
    r(v) = e(v) + ℓ(v') ψ(v') − ℓ(v) ψ(v).                    (1)

Count visits on the t input rows, omitting the end row. The ones
form a single interval within these inputs. It starts at offset
zero if v is lower, and at 2m+1−a on top when nonempty.
Every t is in [1,3n−4]. Thus

    (v,j) ↦ I^j X(v),     0 ≤ j < t(v),                        (2)

is a bijection onto **all** width-n Catalan rows. This includes
cycles that never see a terminal one, and cycles on which it is
always one. We can start the reduction at an arbitrary phase
without any long search.

## Mark recognition

Suppose first that the last cell is zero. Write the row in
[last-prime coordinates](prime-slices.md) as z || P(y), y nonempty.
The next inverse tick decreases the last prime exactly when I y
starts with 1. This gives a unique code c by I y=1 || K c. We
mark precisely those decreases whose previous change in last-prime
width was an increase. To see the test, run the row forward to
find that change.

The head of y=A(1 || K c) is a+1, including at a=0. As long as
the head exceeds one and the swept z ends in zero or is empty,
the cut stays put and the head drops by one. At head one, if
the swept z still ends in zero or is empty, the left word takes
one or more leading singletons of the inner word and the last
prime shrinks. If on any of these ticks the swept z ends in one,
the left word loses a singleton and the last prime grows. This
is the [forward cut rule](prime_slices.py). Thus the earlier
change was an inverse increase exactly when A^i z ends in zero
or is empty for i=1,...,a+1. This is precisely turn validity.
Apply F to the recovered turn to get v.

If the last cell is one, discard it and use the same test on
the remaining row, which must end in zero. This recognizes
exactly the lower marks. The two tests are disjoint and each is
injective. In particular there is no need to test multiple
possible displacements in (2).

## Time between marks

Work in inverse time. In a gap starting at u || 11 let the
terminal-one times at the two ends be 0 and q. By the
[gap calculation](terminal-turns.md#following-the-turns-in-one-terminal-gap),
the first pre-release time is m+1, and its vertex is F enter(u).
At an internal vertex, N uses a failure link. The increment of
pre-release time minus m is b on top, also b on the lower copy
when following a gap on that smaller width. Hence the increment
of pre-release time is b+m'−m. All these intervals contain only
zeros in the last cell for a top gap and only ones when the gap
is in the prefix of a lower passage.

For the last top vertex of a gap the number of ticks from its
mark to q is b−m−1=2m+1−a. With u' the external read, the row
at q is

    I(y || 1) || 1,      y=E u'.

When y is empty or ends in zero this is (I y) || 11. The
next top mark comes m'+1 ticks later, with just the one visit
at q. Otherwise let the inverse gap from y || 1 at width n−1
last Q ticks. The full row at times q through q+Q−1 is

    I^j(y || 1) || 1,     j=1,...,Q.

Indeed the prefix ends in zero for j=1,...,Q−1, so the boundary
gate is idle. Thus every pre-release mark of this shorter gap is
a lower mark at a time translated by q−1. The first is m' ticks
after q, including the possibility m'=0. The number of visits
charged to the last top vertex is exactly m' in this case.

At the last lower vertex the smaller gap has remaining duration
(b+1)−m−1=b−m. The full row then ends in 11, and the next top
mark follows in m'+1 ticks. The number of terminal ones starting
at the lower mark is b−m+1. These transitions give exactly (1),
including the terminal intervals and the external rules of N.
The duration bound follows at once at an external vertex. At an
internal vertex with k and k' successful appends on the two
sides of N, m'−m=k'−k and t=k+k'+sum(c[1:k+1]), also within
the bound.

A cycle with both terminal bits necessarily has a transition
from one to zero, hence a state u || 11. The argument covers it
in full. If the cycle has only zeros, last-prime width cannot
stay constant forever. At a constant cut the inner head drops
in forward time until a transfer, by the same rule used for
recognition. Thus there are both increases and decreases, and
a mark. The internal part of the gap proof uses only the turn
and the moves through the next failure. A successful read would
reach a terminal one. Every mark is therefore followed by the
next one according to the internal rule. Finally on an all-one
terminal **history** the prefix always ends in zero, since two
trailing ones force a change. It runs its own all-zero terminal
history at width n−1, giving exactly the lower internal marks.
This proves (2).

## Computation

[Implementation](terminal_section.py) provides phase, marker,
interval and locate. Locate takes at most 3n−4 marker tests in
the forward direction to find the start of the current interval.
A test or the calculation of the next marked vertex uses O(n²)
coordinate work. The [tests](test_terminal_section.py) enumerate
(2) through width ten, check the exact locations of all terminal
ones inside every interval, invert arbitrary phases through width
eight and check two constant-bit cycles directly.

    python3 -m unittest test_terminal_section

The displacement in (1) telescopes, so the original vertex
weights and these physical times agree around every cycle.
The reduction still has linearly bounded gaps. It is intended
for [sharing paths between different widths](terminal-lifts.md).
