# Slow crossings at most distinct rank cover endpoints

Use the [first cover witnesses](mass-kernel-rank.md#a-uniform-upper-bound-for-first-cover-endpoints)
on \(w\) isolated particles. Count distinct normalized endpoint rows,
pooling all ordinary trajectories and all possible witnesses. Put

| Ambient orbits | \(\alpha\) | \(\gamma\) |
| --- | ---: | ---: |
| Arbitrary | 4 | 5/2 |
| [Even sectors](paired-layers.md) | \(\sqrt{27/4}\) | 17/5 |

**Theorem.** Set \(m=\lfloor\sqrt w/10\rfloor\). Except for

\[
           \alpha^w\exp(-\Omega(\sqrt w))
\]

endpoints, **every** witness has at least \(m\) disjoint intervals
of sites supporting the following crossings. Each interval has
\(m+1\) sites. A marker starts at its right end when the
corresponding rank reaches its maximum and moves left by the rule
below. From **every** such start it reaches the left end within the
witness. This takes more than \(\gamma m\) sweeps. On steps when
it stays put at a singleton, the sum of its new pile sizes exceeds
\((\gamma-2.1)m\).

The intervals need not be crossed at the same time. This gives
a stretched exponential saving on endpoints with no such family
of slow crossings. It gives no improved upper bound on the number
of endpoints satisfying the conditions or on the packed period.

## Heights and the marker

Use zero-based ranks and sites. Translate the leftmost particle
to zero. Take all **outputs** of a witness, through its endpoint.
Let \(M_i\) be the maximum position of particle \(i\) on these
outputs. By the [simultaneous maxima argument](mass-kernel-rank.md#two-simultaneous-maxima),
\(M_0=0\) and each increment is zero or one. Set

\[
    D=w-1-M_{w-1},\qquad
    d_j=\min\{i:M_i=j\}-j \quad(0\le j\le M_{w-1}).
\]

The levels \(d_j\) are nondecreasing from zero to at most
\(D\). For every output x of occupancies the prefix surplus
\(H_j=\sum_{i<j}(x_i-1)\) satisfies \(H_j\ge d_j\), with
equality somewhere in time for each j. Indeed precisely the
first \(j+d_j\) particles precede j when the next particle
attains its maximum there. Call equality a visit. It implies
\(x_j>0\).

Within an interval of constant level d, begin a marker at any
visit j. In the next ordinary sweep the effective pile just to
its left is at most one since it equals \(1+d-H'_{j-1}\).
At one the marker moves left, gaining a unit. At zero it stays,
losing a unit if its pile exceeded one, otherwise resetting to
one plus the pile to its right. Count a reset even against zero.
This follows from the adjacent gates, taking missing sites on
the right to be zero. The new marked position is visited.
Stop before leaving the level interval. If m moves take h ticks,
the original and final marked sizes p and q obey

\[
      h=2m+p-q+S,\qquad S=\sum_{\rm resets} \text{new marked size}.
      \tag{1}
\]

For example a full cover starting at `111202110` has the outputs

    203001111  140002020  500001300  410004000
    311003100  211102110  111130200

All levels are zero. From site six on the first output the marker
reaches site four in six ticks. It resets at site five from one to
four. Tracing the path backwards can therefore require following
the singleton left behind when a larger pile moves right.

## Counting a short crossing

Suppose a marker moves from j to \(j-m\) in \(h\le\gamma m\)
ticks with level constant from \(j-5m\) through j. The move
record, one bit per tick, has at most
\(O(1.73^h)\) possibilities, or \(O(1.73^{h/2})\) in the even
sectors. Here are the details needed for applying the
[deletion language bounds](mass-kernel-carrier.md#finite-growth-certificate)
to an interior marker with possibly positive level.

Read the path backwards. Starting with the prefix strictly
before the final marker, undo a move by appending one and
applying the inverse sweep I. Undo a stay by applying I to a
prefix ending in zero. These rules recover the original prefix
by the two possible effective piles above. The prefix need not
be Catalan, but its last \(h-m\) cells satisfy all the Catalan
suffix inequalities since all preceding heights in the interval
are at least d. Complete these cells to a Catalan row by adjoining
one head of the required size. The same record is feasible from
this row. A move increases the common suffix length by one before
I, and I loses at most one known cell by its radius-one rule.
Thus each stay still sees the required zero.

For the paired bound let r be the parity of the first site of
each good pair in local coordinates, and e the parity of the
number of particles removed on the left in taking this rank
slice. At every interior paired boundary i of parity r the
slice mass strictly before i has parity e. Thus at phases
\(r\ne e-d\pmod2\) a visit can only occur at a site of parity
\(e-d\). Its preceding pile is the first of a good pair, is
at most one, and has even parity by the visit. It is zero.
These phases alternate. Trim at most one tick at each end
so both ends have such a phase. For the residual prefix at
the new end retain an odd number of preceding cells, the
smallest positive odd number at least the number of stays.
They consist of complete good pairs followed by zero and fit
within the margin. Completing with one head gives a positive
even head, hence sector \(S_1\). The trimmed record therefore
comes in pairs and has the claimed bound by the
[paired language](mass-kernel-carrier.md#paired-records-and-driven-queues).
If the trimmed length is zero the estimate is immediate.

Encode the output where the crossing begins by its suffix from j,
the prefix strictly before the **final** marker at the end of the
crossing, and the record. The two pieces have combined mass
\(w-m\), each on at most as many cells as its mass. This holds
on the right because later rank maxima increase by at most one.
Their combined count is
\(\operatorname{poly}(w)\alpha^{w-m}\) by the
[occupancy estimates](mass-kernel-rank.md#counting-at-many-simultaneous-maxima).
In the paired setting discard at most a constant number of
boundary cells on each piece to obtain complete good pairs.
One last cut and a replay flag recover the endpoint from the
encoded output, even if the crossing begins long before the
last tick. Since

\[
      1.73^{5/2}<4,\qquad 1.73^{17/5}<27/4,
\]

all such endpoints together cost at most
\(\operatorname{poly}(w)\alpha^w\exp(-\Omega(m))\).

## Many disjoint starts

At the same cost we may exclude a pile larger than \(m/10\)
on any output, or \(D>\delta m\) for any fixed \(\delta>0\).
Indeed a deficit of D sites in the occupied span saves a factor
\(2^{-D}\), or \((2/3)^D\) for good pairs. For the pile bound
use the geometric tail in the same counting measure and replay
from the output containing the pile. At the bounded number of
unpaired boundary sites use weights \(3^{-a/2}\) for occupancy
a in the paired estimate. Their normalizing constants are finite.

We can also exclude at least m visits on one output. To see
this, fix its occupied span L, through its last positive site.
Read its occupancies from right to left, starting at height
\(w-L\), adding \(1-x_i\) per site. Every visit at j gives
a weak record minimum because \(H_i\ge d_i\ge d_j\) at all
later sites through \(L-1\) and \(w-L\ge D\). From the
first such visit the running minimum can drop only
\(\delta m\) more units.

Use independent occupancies of probabilities \(2^{-a-1}\), or
independent complete good pairs of probabilities proportional to
\(3^{-(a+b)/2}\), ignoring a bounded number of boundary cells.
The ratio from probabilities to counts is at most
\(\operatorname{poly}(w)\alpha^w\) at the specified total mass,
by the same occupancy estimates. Guess the starting visit,
discarding the bounded boundary losses. At this and each
subsequent weak record low, inspect the next three unread cells
as a group, looking for another weak record only at or after the
end of that group. Each trial has conditional probability at least
an absolute \(c>0\) of mass at least four, forcing a strict
decrease of the minimum. Even in the paired case the three
include a completely fresh pair. There must be at least
\(m/3-O(1)\) trials, since each covers at most three visits.
The probability of at most \(\delta m\) successes is exponentially
small for sufficiently small fixed \(\delta\), by binomial
domination, completing missing trials with fresh draws if needed.
Guessing the start and replaying from the chosen output cost
only polynomial factors.

Finally split sites zero through \(M_{w-1}\) into disjoint
groups of \(6m\) consecutive sites, ignoring a final remainder.
Drop groups containing a level change or a visit on the endpoint
row. At most \(D+m\) groups are dropped, leaving at least m
for all sufficiently large w. Start at the last site of each
remaining group whenever it is visited. The marker must move at
least m times before the witness ends, since otherwise a visit
would remain in the group. The first m moves have the required
margin. The short crossing bound and (1) now give both claims.

## Checks

The [tests](test_rank_release_speed.py) check level minima, marker
motion, (1), reverse prefix reconstruction and the ordinary and
paired codes for crossings of up to nine ticks. They take all
full covers from Catalan inputs through width nine and the
isolated witnesses on packed laps through width eighteen.
They include positive levels and the reset example above.

    python3 -m unittest test_rank_release_speed mass_kernel_carrier_test
