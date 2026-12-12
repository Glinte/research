# Binary-mass ordinary periods and portal tests at widths 12 and 20

**Theorem.** For the ordinary sweep from \((m,0^{k-1})\),
\(m\ge k\), the primitive period and mass of the full-gap
event can be computed in polynomial work in \(\log(m+2)\)
at \(k=8,12,20\). Return zero for the mass if the event is
absent. The [portal](peak-gap-portal.md) occurs precisely when
this mass is \(m-k+1\).

The period and the number of visits to the \((k-4)\)-zero
section are eventually quasipolynomial in \(m\), of degrees
at most three and two respectively. Portal membership is
eventually periodic. The argument proves existence of finite
residue tables without requiring their construction.

For example, the [counter](peak_gap_four_count.py) takes the
following explicit numbers of core queries at \(m=10^{18}+7\).

| Width | Ordinary period | Section visits | Explicit core queries |
|---:|---:|---:|---:|
| 12 | 393822393822393824293436293436293134 | 787644787644787622 | 830 |
| 20 | 83219065278070245031151216442015736 | 166438130556140424 | 158636 |

Both full-gap events are absent. At width 12 and mass 23 the
period is 2808 with 86 section visits and full-gap mass 12,
so the portal occurs.

## Reduction and readouts

Use the [four-cell kernel return](peak-gap-four.md), keeping
its shifted coordinates \((A,B,C,E)\), parameters \(d,q,N,T\),
and definition of the core. Write \(K=k-4\), \(M=m-K\).
The reduced root is
\((M+N-1,0,0,d+2)\) and the duration at a reduced state is
\(A+1\). This reduction counts the ordinary sweep because
the kernel map is a first return and the two conjugations
preserve the head.

A full gap forces mass at sites zero and \(k-1\) only.
Its head is at least \(k-1\) by the prefix bound, so it
belongs to the section. The tail conjugations fix a pile
at the last site and are invertible. Thus the sum of
\[
 (E-d-2)[B=C=0]
\]
on the reduced lap gives the required mass by [uniqueness
of the opposite head block](peak-gap-center.md).
This contribution vanishes off the core. More generally
for the abstract four-cell product \(LS\) the same sum is
at most \(M\), since every point with \(B=C=0\) is fixed
by \(L\). A cycle of a product of two involutions containing
one such point has at most one other. Indeed \(L\) then
acts on that cycle by negation of the phase from the fixed
point.

We prove the stronger bound polynomial in \(N\) and
\(\log(M+2)\) for the reduced root lap at **every**
\(q\ge4,d\ge2\). This charges construction and does not
assume the period of any smaller orbit is given.

## The second threshold

Set
\[
 H=17N,\qquad \lambda=\mathop{\rm lcm}(d+1,N+d+1).
\]
Call a core point a corner if at most one coordinate is
at least \(H\). There are at most \(4H^3\) corners in a
mass shell, including the root. Every other core point
has two large coordinates at least \(H\), and the other
two are below \(T=N+2\).

Record a mode by the positions of the two large coordinates,
the values of both small coordinates, and the residue of the
first large coordinate modulo \(\lambda\). This also fixes
the other residue on a given mass shell. There are at most
\(6T^2\lambda\) modes.

**Claim.** From a two-large mode, the positive first return
to the core has affine duration and affine number of reduced
updates in the two large values, at fixed total mass. Its
target either is guaranteed to be a corner, or has the two
old large values permuted and translated by constants and
two fixed small values. In the latter case the old large
labels might now be below \(H\). The translations depend on
the mode and the two residues, with no other dependence on
the mass. For a return in one update no residues are needed.

### Bounds for an individual update

A pair gate permutes its two input coordinates and translates
them by at most one. For the pull from \((1,b)\), regard the
former one as the zero in the second output. Even a whole
sweep changes each transported coordinate by at most one.
A right entry pulled left stays there. If incremented by
the preceding gate, it either finishes as the last coordinate
or loses one at its own gate. The same bound holds for an
injection \(J\), since the extra unit at the head is spent
immediately.

Consequently \(D_i\) permutes coordinates with displacements
at most \(\binom i2\). Induct using
\(D_i(a,z)=J^a(0,D_{i-1}z)\). The new zero moves one place
right per injection until the last cell, so that the original
head label gives value zero if \(a<i-1\), or \(a-i+1\)
in the last cell otherwise. The other coordinates experience
at most \(i-1\) explicit injections by [saturation](binary-mass-retiming.md).
Together with the shifts, one update \(LS\) therefore has
displacements at most
\[
 6+q+3+d+(N-1)=2N+8.
\]
Every test on either large label is independent of its value
through these operations. Such labels stay above the small
gate thresholds, including the saturation threshold. All
other tests involve fixed small coordinates.

After this update, if the core was reached, the claim follows
immediately. Otherwise the two large labels stay at least \(T\)
during the next twelve steps of any applicable exterior
route. Each such step displaces each large label by at most
\(N\) by the outer table, and
\[
 H-(2N+8)-12N\ge T .
\]
Thus any early return is determined by the two original small
values. In particular any case with zero exterior displacement
is covered, since it must return before completing its route.

### A translated exterior route

The remaining possibility is a translated lap of length
three or six, with transfer size
\(\delta\in\{d+1,N+d+1\}\). One of its three free labels
loses \(\delta\), one gains it, and one is unchanged.
Every intermediate position of each label at a given
phase has that same drift. If the losing label came from a
small coordinate, the exit time is fixed. Otherwise write
\(u\) for its original large value. The number of complete
laps before exit has the form
\[
 1+\left\lfloor (u+c-T)/\delta\right\rfloor
\]
for a constant \(c\), by taking the smallest intermediate
offset of that label. Its value at exit and the exit phase
are determined by \(u\bmod\delta\). The total duration is
affine since the lap clock is constant at fixed mass, and
the final partial lap also has affine cost.

If the transfer is from one original large value to the
other, the remaining free label came from an originally
small value. At exit it is at most
\(T-1+(2N+8)+6N<H\), since it has zero drift. The two
coordinates causing the return are below \(T\), so this
gives a corner. In the other variable-length case, the
recipient started small and ends with the original donor
value plus a constant. The untouched large value also just
changes by a constant. This proves the claim, including the
affine count of updates.

## Skipping repeated modes

Start at a corner and take one core return. Until reaching
another corner, store each visited mode. A repeated mode
occurs within \(6T^2\lambda+1\) two-large points, if the
next corner has not already been reached. For quicker
detection one can also test for a repeated mode with the
residue omitted on any stretch of one-update returns.

From the repeated mode, replay the intervening loop once.
Stop immediately at a corner if encountered before finishing
the replay. Otherwise every source is still in the two-large
regime. The claim implies that all its modes are the same
as in the first traversal. The map between the two visits
to the repeated mode is either a translation on the two
large values or a swap plus translation. In the latter
case the two translation constants sum to zero by total
mass, so two traversals return to the initial point.
That is impossible on a stretch entered from a corner
without having passed one. A zero translation is excluded
for the same reason.

We thus have a nonzero translation, and each intermediate
row also translates, with the two signed displacements
possibly exchanged. For each source coordinate of value
\(a\) at some loop phase which has decreased to \(b\)
on replay, form
\[
 1+\left\lfloor\frac{a-H}{a-b}\right\rfloor .
\]
The minimum \(r\) over these tests is the number of complete
loops with all **sources** in the two-large regime. Their
last target may already be a corner. Indeed, up to each
guard the small values are unchanged and any needed
residues agree. In the residue-free optimization every
step of the loop remains direct. Thus the same coordinate
formulas apply inductively. There is at most one more loop
to the next corner.

The three weights are duration, number of reduced updates
and the full-gap contribution. Each loop has a weight vector
affine in the repetition number. From the first two vectors
\(w_0,w_1\) its total is
\[
 r w_0+\binom r2(w_1-w_0).
\]
A corner-to-corner passage uses \(O(T^2\lambda)\) explicit
core queries and storage slots. Repeating to the root visits
each encountered corner once, giving \(O(H^3 T^2\lambda)\)
queries for the full result. The counters and coordinates
use \(O(\log(M+N))\) bits. A search through the stored
modes suffices for the polynomial bound.

## Dependence on mass

Fix \(d,q\). The number of explicit operations above is bounded
independently of \(M\). On a fixed sequence of branches all
coordinates are affine after finite residue refinements.
This is immediate for individual gates, saturations and
exterior divisions by \(\delta\). For the second threshold,
the repeated-mode displacement is fixed on each such branch,
since each transition translates and permutes the large
variables by constants. Thus the divisions by \(a-b\)
too have constant nonzero denominators. Their residue
refinements keep every coordinate affine. There are only
finitely many resulting branch sequences, and on each
residue the affine comparisons stabilize eventually. The
weight sums on a branch are polynomial in \(M\).

The reduced orbit lies outside the interior rotation, since
it contains the root. Fixing one coordinate below \(N\)
leaves \(O(M^2)\) states for fixed \(N\), so the return
count has degree at most two and the period at most three.
The full-gap mass has degree at most one. Comparing it to
\(M-3\) therefore gives an eventually periodic indicator.

## Checks and scope

Run `python -m unittest peak_gap_four_test peak_gap_four_count_test`.
The tests compare ordinary laps over 124 wall and mass pairs,
check arbitrary fixed exponents, and compare the skipped
trajectories with literal reduced updates at masses 5000
and 10000 in width 12 and mass 100009 in width 20.
The method requires a four-cell residual. It supplies no
growing-width bound for the diagonal period problem.
