# Many-particle extensions across two balanced cuts

There is a partial product for an ordinary mass projection with **any
number** of added particles. It detects the end of agreement from just
the smaller orbit's terminal word, up to a final descent of at most
m-1 steps. It also classifies all fully compatible cycles over a smaller
cycle that ever reaches its terminal cell. One-particle extension tests
cannot simply be iterated for this purpose.

## Coordinates and transition

Let n=m+k with m,k positive. Call a cut i balanced if the first i cells
have mass i. Consider the states with at least one of cuts m-1 and m
balanced. Write u for the projection onto the first m particles in
width m, b for its last coordinate. Then x has unique coordinates

    u in C_m,   y in C_(k+1),       b=0 implies y_0=1,
    x = u[:-1] || (b+y_0-1) || y[1:].                      (1)

Here C denotes Catalan states and indices start at zero. If the first
m-1 cells have mass m-1 then b=1 and y is the remaining Catalan suffix.
Otherwise the first m cells have mass m, b=0, and y is a one prepended
to the suffix after the first m cells. Conversely both types in (1)
give the claimed balanced cut and projection.

Compute a=A_m u and use its **new** terminal bit d. The full update is

| d | condition | new coordinates |
| --- | --- | --- |
| 1 | any | a, A_(k+1) y |
| 0 | y_0=1 | a, (1) concatenated with A_k(y[1:]) |
| 0 | y_0>1 | neither cut balanced |

Indeed when y_0=1 the original state splits just after u. An isolated
swept terminal one starts a sweep on the augmented tail, while zero
leaves the two factors independent. For y_0>1 we have b=1. The isolated
last gate acts on (0,1) if d=1 and (1,1) if d=0. In the first case
the larger last pile is untouched by this gate. In the second the
full output is

    a[:-2] || (y_0+1, 0) || A_k(y[1:]).                   (2)

Thus the loss of both cuts still projects to a, which ends in (2,0).
Formula (2) gives an immediate new balanced cut at m-2. The case m=1
never reaches (2).

The positions of particles m and m+1 are now equal. Every further
fall of the isolated last particle pulls the whole joined pile, keeping
agreement. A fall cannot be followed by a stay, since the pulled pile
has at least two particles. At the next rise the extra particles stop
the projected last particle from rising. This is the first disagreement
by the [particle rule](controlled-peak-recursion.md). Consequently if
the first rejected step is g and the descent starting there has f
falls in total, the first disagreeing output is at time

    g + f,       1 <= f <= m-1.                            (3)

The terminal word supplies g. Determining f needs the last-position
walk or access to the lower state at the descent. The initial assumption
on the two cuts matters for this finite-window formula.

## Cycles and periods

Suppose an ordinary cycle projects at every step to the ordinary
dynamics at m, and the projected cycle has some terminal one. At such
a phase cut m-1 is balanced. By (3) the full cycle cannot subsequently
leave the two-cut set. The converse follows from the update table.
Thus all compatible cycles over this lower cycle are obtained by
the following finite construction. This includes every erodible lower
cycle. Cycles with a permanently zero lower terminal are outside the
hypothesis.

Fix a phase of a primitive p-cycle of lower states. Let d be any period
of the terminal word dividing p, and compose the two table operations
for the positive-time bits 1 through d. Call the resulting partial
injection V. The one operation is a permutation and the zero operation
is a permutation restricted to y_0=1, proving injectivity. On a
cycle of V the initial constraint in (1) holds automatically. Indeed
if the lower bit is zero at time zero, the last operation producing
the starting state was also a zero.

For every q-cycle of V we get

    gcd(p/d,q) full cycles of period lcm(p,d*q).            (4)

To return, the number of d-blocks must be divisible by p/d for the
lower state and q for the upper state. At the fixed lower phase, the
return permutes the q upper choices by strides of p/d. This proves
both claims and accounts for all possible lifts.

A positive-time terminal visit is exactly a visit of the right state
to its own terminal one. For each full lap multiply the count over
the q edges of V by lcm(p,d*q)/(d*q). For i<m the balanced-prefix
bits of x equal those of u. For i>=m they equal those of y at lengths
i-m+1. Hence, by the [contact criterion](contact-observer.md), the
full orbit is erodible exactly when u is erodible and the right path
visits every balanced cut length 1 through k on those q edges.

For example, (1,1,1,1,2,1,0,1,1,1) has period 14 and projects
compatibly to its first eight particles, whose terminal word has
a single run of **thirteen** ones. The full state fails compatibility
at nine particles. The [even-run test](ordinary-payload-extensions.md)
correctly disallows a single-particle lift of the width-eight cycle.
The two simultaneous added particles allow a return.

## Computing with a supplied word

[The evaluator](two_cut.py) tabulates each letter on C_(k+1). For each
source it stores the accepted length, final state before any rejection,
number of positive-time terminal visits and mask of balanced lengths
seen at positive times. To concatenate, keep a rejected first block
unchanged. Otherwise look up the second block at the first endpoint,
add lengths and counts, and take the union of masks. This also locates
the first rejection inside a repeated program.

A supplied concatenation program with s nodes and expanded length h
therefore costs at most

    s * Catalan(k+1) * poly(k,log(h+1))

bit operations with indexed tables. For a deterministic implementation
one can rank Catalan tuples by the usual dynamic program counting
completions at each remaining mass and width, or sort and merge on
endpoints at each join. The reference code uses tuple-keyed dictionaries.
Repeated blocks take logarithmically many compositions. Cycle extraction
needs one further pass through the table. The construction is
subexponential in n when k=o(n), s=exp(o(n)) and log h=poly(n).
These are conditions on a supplied word. The cost of discovering that
word, finding lower endpoints and stitching intervals across lost cuts
is still required for the canonical problem.

Run `python -m unittest test_two_cut`. The tests check every adjacent
cut of every state through width nine, all contacting lower cycles and
added widths with n<=8, direct clock and contact summaries, and an
actual five-letter lower driver repeated 10^100 times.
