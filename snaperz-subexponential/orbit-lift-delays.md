# Exact delay queues and the first exponential travelling waves

Count nonconstant labelled critical rings of width n satisfying

    F^p x = S^(-r) x,

where F is inverse time and S shifts left. Require r nonzero. Call
a direction exponential if the count grows exponentially along some
subsequence of widths. The [height transfer](orbit-lift-transfer.md)
shows that otherwise the counts are bounded.

**Theorem.** Moving right, the smallest p permitting an exponential
direction is 11, and then only r=3 works. Moving left, the smallest
p is 8, attained at r=-3. The counts for these two directions are

    (11, 3)      10 [10 divides n] + 57 [57 divides n] 2^(11n/57),
    ( 8,-3)      10 [ 5 divides n] + 57 [57 divides n] 2^( 8n/57).

A term with an unmet divisibility condition is zero. In either
formula the first term consists of one temporal cycle of length ten.
In the second term each binary message of primitive period d gives
a labelled state period of exactly 19d.

In particular the [critical code](critical-shift.md) exhausts the
right-moving family apart from ten labelled words and the separately
excluded fixed point. The earlier minimum in [through queues](through-queue.md)
assumed a constant-width cut. Here the classification includes all
critical rings in the indicated directions.

The [code](orbit_lift_delays.py) supplies the delay graph, finite
certificates, the left-moving code, both modular count formulae and
the distribution by primitive temporal period. These are restricted
period counts. They do not give a short travelling direction for a
canonical extender.

## 1. A graph for every left-moving solution

Use h=p and m=-r>0, so F^h shifts left m. Each vertex consists of a
Catalan queue q and a binary register B of h bits, with

    |q| = m + weight(B).

On a bit d, [drive the queue](queue-cycles.md) once. Sweep
`(1)^d || q`, emit and remove a terminal one if present, and emit
zero otherwise. Require this output to equal the oldest bit of B.
Drop that bit and append d to B. The edge preserves the width
condition. Thus a closed walk of length T supplies an exact delay
line. In its periodic repetition the emitted bit is d_(t-h), and

    |q_t| = m + sum_(s=t-h,...,t-1) d_s.                     (1)

The graph has at most 4^m 5^h vertices by summing the Catalan
bounds over B.

**Realization.** At time t concatenate the queues q_(t-jh) for
all successive integers j from left to right, calling the result W_t
and starting q_t at site zero. A spatial period has length

    (m T + h weight(d)) / gcd(T,h),

by summing (1) over one residue class modulo gcd(T,h). All queue
boundaries are balanced. The output of each queue supplies the
input for its right neighbor. Thus the closed carrier sweep gives

    F W_(t+1) = S^(-d_t) W_t.

Indeed when d_t=1 the initial singleton places the start of the new
queue one cell to the left. When d_t=0 the start stays in place.
The same is true at every cut by (1). Equivalently, if z is the
swept row, the incoming carrier at the edge from i to i+1 is
z_i-f_i(z). Its positivity equals that of z_i, so the inverse gate
reads exactly the required flux. This recovers the original row.

Also W_(t+h) = S^(-|q_(t+h)|) W_t. Combining these equations gives
F^h W_t = S^m W_t. No W_t is all ones. Otherwise the periodic
relations and the fixed all-one row force all W_t to be all ones.
A nonempty queue of ones either produces a pair 20 or becomes empty,
inconsistent with this and m>0.

**Completeness.** Use t in the ordinary sweep direction, opposite to
F. Given a periodic wave, write x(t) for the corresponding labelled
rows, so x(t)=F x(t+1) and x(t)=S^(-m) x(t-h). Take a periodic path
of [zero cuts](orbit-lift-transfer.md), lifting its positions to
integers. Let c_t be the first site after the cut. In this direction
c_(t+1)=c_t-d_t, d_t in {0,1}, uniquely determined by the parent
rule. At row t the next translated cut starts at c_(t-h)+m.
The intervening word q_t has exactly the width (1) and is Catalan.

To check the boundary bits, put z=x(t+1), i=c_t-1. At this cut
z_i-f_i(z) is zero if z_i is zero. Otherwise the zero-parent rule
requires z_(i+1)=0, so this carrier is one. It is therefore exactly
d_t. At the right boundary the same argument gives d_(t-h).
Consequently the finite queue updates apply, and the periodic
path gives a closed walk. Concatenating its words reconstructs
the original solution up to a spatial rotation.

This gives a second branching criterion. With no branching inside
a strongly connected component there are only finitely many
periodic walks up to repetition, hence only finitely many primitive
waves. Conversely two different loops starting with distinct edges
can be concatenated in either order to give equal-length choices
of equal bit weight. Repeating k choices gives 2^k distinct rows
of width at most a constant times k. Indeed W_0 together with its
chosen cut at site zero determines the positive-time rows by the
wave equation and then determines every d_t for t>=0 by the parent
rule. Different drives cannot coincide. The size estimate for the
graph thus gives an exp(O(m+h)) test.

## 2. Finding all cyclic vertices from a smaller set

Include all width-m queues with B zero to cover the quiet cycles.
On any positive-drive cycle some queue has head one. To see this,
take the smallest positive balanced prefix length k ever attained,
including whole queues. If k>1 this cut exists as a site boundary
at every time, since each width is at least k. Whenever balanced,
its last site must be zero by minimality. During the inverse sweep
on the queue with its emitted one reattached if necessary, the
boundary at that site is inert. Thus the previous queue had a
balanced prefix of length k-d, where d is the incoming bit.
The case d=1 is impossible by minimality. Repeating backwards
contradicts a positive drive. Hence k=1.

Every one increases the head by one, and every zero drops it by at
most one. At a head of one, each suffix of B must therefore have
at most half its bits set. Start the graph search with just these
head-one queues and the quiet seeds. Reachability followed by
retaining all within-component cycle edges loses no closed walks.

The [steep-direction theorem](orbit-lift-waves.md) handles m>=h.
It also shows that the only right-moving directions still requiring
a test have 0<2r<p, and these correspond bijectively to left-moving
solutions with m=r and h=p-r. Reflection preserves finiteness of
the set of primitive labelled rows even when their widths change.

The complete search needed here is small. Each row gives the counts
of cyclic vertices in order of increasing m, starting at one. The
only branching entry is the 28 in the row h=8.

| h | Cyclic vertices |
| ---: | --- |
| 2 | 0 |
| 3 | 4, 0 |
| 4 | 2, 6, 0 |
| 5 | 8, 2, 15, 3 |
| 6 | 4, 4, 2, 13, 10 |
| 7 | 10, 8, 0, 5, 25, 53 |
| 8 | 17, 12, 28 |
| 9 | 0, 0 |
| 10 | 14 |

These are all cases with h<=7 or m+h<=11 inside the cone.
In particular no uniqueness assertion for h=8 on the left is
needed. The next sections resolve the branching graph completely.

## 3. Two components and an eight-bit spatial code

At (m,h)=(3,8) one component is the four-cycle starting at
(q,B)=(20210,10001000) with drive 1000. Since four divides h, its
spatial rows repeat one queue. Their rotations give ten labelled
words of primitive width five, on one temporal cycle of length ten.
Reflection gives ten words of primitive width ten on the dual cycle.

The other component has two branching vertices. From either, one
may choose either of the following walks.

| Bit | Eleven input bits | Endpoint q | Endpoint B |
| ---: | --- | --- | --- |
| 0 | 01011000000 | 30020 | 11000000 |
| 1 | 10110000000 | 3001 | 10000000 |

All interiors have one outgoing edge. The four walks together cover
exactly its 24 vertices and 26 edges. Hence a periodic walk is
specified by arbitrary periodic binary choices up to time alignment.

Read eight choices backwards in space, ending the eighth walk at t.
The row W_t begins with the eleven queues at t,t-8,...,t-80.
Concatenate them. The 57 resulting cells are given by the following
table, with one spatial bit per row in the displayed order.

| Row | Zero | One |
| ---: | --- | --- |
| 0 | 300202200 | 300140100 |
| 1 | 310110 | 312000 |
| 2 | 201210210 | 201114000 |
| 3 | 130110 | 500100 |
| 4 | 212010 | 212100 |
| 5 | 120113010 | 120203100 |
| 6 | 400200 | 410100 |
| 7 | 112200 | 112110 |

The [certificate](orbit_lift_delays.py) checks this identity on
both possible starting vertices for all 256 bit strings. In
particular the preceding group is irrelevant. Every group can be
followed by every other.

Write E for the resulting coding. Its one-step relation is

    F E(b) = S^(-21) E(S^3 b).                              (2)

To verify it, the three input cells and the target cell at each
site use message indices distinct modulo eight whenever they are
distinct integers. The finite check of (2) over the 256 single
groups therefore proves it across arbitrary joins. For every
nonzero shift modulo 57 there is a position whose possible digits
are disjoint from the shifted possibilities. Thus all 57 phases
are disjoint and each decodes its message uniquely.

Equation (2) now handles all other time alignments, as the code
and its rotations are closed under F in both directions. Conversely
every coded periodic row is a critical wave, since (2) implies

    F^8 E(b) = S^3 E(b),       F^19 E(b) = E(S b).

The phase returns only at multiples of 19. This gives the period
19d for a message of primitive period d. Spatial period n requires
57 dividing n and is then equivalent to message period dividing
8n/57. The 57 phases and the extra four-cycle give the left formula.

## 4. Counting the reflected family

A spatial period n on the right becomes spacetime translation
(n,n) on the left. For a coded row this means

    S^(-21n) E(S^(3n) b) = S^(-n) E(b).

The phase condition is now 57 dividing 20n, equivalent to 57
dividing n. The remaining message shift is
3n-8(20n/57)=11n/57. This proves the right formula by the labelled
bijection of reflection. The known [right code](critical-shift.md)
already gives 57 times 2^(11n/57) words in those widths, with
temporal periods divisible by 19. Hence it exhausts that entire
term. The ten exceptional words have period ten instead.

The modular counts use polynomially many bit operations in the
binary lengths of n and the modulus. Exact counts and the distribution
by primitive period use polynomial time in n. For the latter, count
binary words of primitive period d by subtracting all proper divisor
counts from 2^d, for d dividing the relevant message length.

Run `python3 orbit_lift_delays.py` for the cyclic-vertex table and
`python3 -m unittest test_orbit_lift_delays` for the certificate,
independent unpruned graphs through m+h=7, small exhaustive ring
comparisons, period checks and modular queries at very large widths.
