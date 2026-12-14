# A sampling-independent bit at maximum position

Number ranks from zero. Write P_i(t) for the position of particle
i in the packed lap before tick t, so P_i(t) ≤ i. Call position
i its wall. For 1 ≤ i < n−1 record a bit on every U departure
from the wall,

    B_i = [P_(i+1)(t) = i+1].

Use ticks 0,...,p−2 as in the history criteria. At width 53 just
this binary word at i=18 has 6,359,458 different length-41
substrings. This lower bound does not depend on sampling. It
explains a limitation of several approaches to history compression,
but supplies no asymptotic growth rate.

## Which records must encode this bit?

* For any sample set, a [profile](carry-return-profiles.md) at
  the wall is the unique all-zero node. An F is possible there
  but a J or D is impossible by the left neighbor's bound.
  The [active](carry-return-stars.md), [movement](carry-return-stills.md)
  and [separate histogram](carry-return-stills.md#keeping-each-histogram-with-its-own-particle)
  versions therefore retain **exactly** the U departures in that
  node's primary word. The right gap field is the bit. Each of
  their substring ratios is at least the ratio for B_i.
* The usual [position visits](rank-history.md), including the
  excursion variants, and the original all-visit profile word
  give B_i by filtering the wall word on U. In the
  [active gate word](mass-kernel-events.md) track position from
  the motions with i+1 states. At a wall U the next cut is active
  on this tick exactly when B_i is zero. The same test applies to
  the [position gates](mass-kernel-positions.md).
* Even an [inverse site history](local-history.md#1-enough-local-information)
  at site i−1 gives a polynomial grammar bound on B_i. First
  include the right support. This multiplies the substring bound
  by at most four. The resulting word gives the inverse flow
  f_(i−1) at the cut. Start with M=n at the packed root and track
  the prefix mass through i−1 by M' = M − f_(i−1). Select exactly
  the transitions M > i, M' = i, emitting [f_(i−1)=1]. Indeed the
  forward sweep goes from mass i to mass greater than i exactly
  when rank i moves left from the wall. It then pulls the entire
  old pile at site i across the cut, so the increment is one
  exactly when the next particle was also at its wall. Reading
  inverse ticks gives these bits in reverse order. Add the root
  if necessary and omit the first inverse transition to use the
  nonreturning convention.

For the latter two comparisons a polynomial-size grammar of the
source suffices. Make one variant of each rule for each possible
entering state of the finite scan, retaining the final state and
the grammar of its emitted letters. Reversing the grammar costs
one reversed rule per rule. Filtering can change substring lengths
so these are polynomial implications, whereas the first comparison
is a literal letter map.

## A fuller projection

Write X for particle i and Y for particle i+1. A dwell runs from
tick d entering the wall by D through tick t−1 before leaving it
by U. X stays by F on h=t−d−1 ticks after the D. The wall U emits

* h and the start bit at X,
* the number u of U steps by Y during the dwell,
* the first and last Y motions, and the first motion from a child
  of the star (D or J) if any.

At i=n−1 omit all Y fields. These letters too are projections from
each of the three active and movement versions above. To see the
agreement on start bits, the previous departure of X at this node
was a U with the left neighbor at its own wall. If that neighbor
has since taken no U or D it stayed at its wall, where J is
impossible. The active and movement start tests therefore agree.

Y is active throughout the dwell since the entire range of possible
positions after updating X is i,i+1. Each U departs the center, so
u is its count. A first U has center type RESUME. The first child
is then its first target, if visited as a source. Otherwise the
starting child has type FALL. A hold or marked run at that child
begins with J. Finally the last motion is D for right gap one.
For a tie, inspect the end child from X's branch field. If its
last departure was a hold then Y ends by J. Otherwise it ends by
U, since an earlier hold there could not be followed by a visit
elsewhere without exiting that child by D.

In particular the simpler bit B_i says exactly that this last
motion was D. There is also an interpretation using the next rank's
own visits. Every Y departure from its wall occurs on a tick when
X's output position is i. It is counted by u in exactly one dwell.

## Reflection and the middle dwell

Here include **all** p ticks. In this convention B_i is a palindrome
followed by a zero. To go back to the shorter observation prefix,
only i=1 drops the final zero. The [particle retiming](family-reversal.md#1-retiming-on-arbitrary-mass-shells)
and the two packed ramps give

    P_i(t) = P_i(n−1−i−t)     modulo the period.

Indeed the reversor D sends the packed root to the all-one row at
time n−1 and retimes this rank by i. The first wall arrival of
each positive rank is at state time n−1 by the forward ramp. Thus
the last wall departure at rank i occurs on tick p−i. Its next
particle is already off its wall.

Index the m_i dwells from 0, with d_j,t_j their entering and leaving
ticks. Reflection pairs j with k=m_i−1−j, satisfying

    d_j + t_k = p+n−2−i.

The reflection for Y is shifted by one, so the Y steps on each
dwell are exactly the reversed steps of its partner with U and D
interchanged. Between two dwells Y's wall status cannot change,
since toggling there requires X at its wall after updating. Hence
if g_j is the bit on departure t_j, put g_(−1)=0. The number v_j
of Y's D steps on the dwell obeys

    v_j − u_j = g_j − g_(j−1),       v_j = u_k.

Here Y occupies only i or i+1 during these steps. The first Y
step on dwell k is U exactly when the last on j was D. This says
g_j=g_(k−1), proving the palindrome.

With r=floor(m_i/2), summing and telescoping gives

    m_(i+1) = 2 sum_(0 ≤ j < r) u_j + g_(r−1) + [m_i odd] u_r.

In particular the number of departures at the next wall has
parity g_(r−1) for even m_i. For i=n−2 and odd m_i the terminal
particle cannot use J, so the middle dwell satisfies
2u_r=h_r+1. Its entering and leaving ticks sum to p, forcing
p even. Finally when p is even the physical pulse bit is m_(n−1)
modulo two because a terminal wall interval is fixed by reflection
exactly when it contains state time p/2. When p is odd use zero
as usual. This identity still depends on finding the middle
occurrence in the appropriate clock.

## Literal measurements

    g++ -std=c++17 -O3 local_history_measure.cpp -o /tmp/snaperz-measure
    /tmp/snaperz-measure --wall 69
    /tmp/snaperz-measure --wall 53 220000000 19

The [scanner](local_history_measure.cpp) accepts a cap on the
number of nonreturning sweeps and optionally a one-based rank.
The table reports only rank 19, zero-based i=18, on complete
nonreturning prefixes. The [tests](test_local_history_measure.py)
compare three sample sets and three independent records to the
direct projection through width 15, and check the reflection
and middle-dwell identities.

| n | Visits | Fuller ratio | Bit ratio |
|---:|---:|---:|---:|
| 31 | 8532 | 2983/17 | 2728/21 |
| 35 | 11566 | 3511/17 | 2972/20 |
| 37 | 32146 | 12996/20 | 12042/23 |
| 39 | 50407 | 24672/21 | 23035/24 |
| 41 | 30678 | 12498/19 | 12127/23 |
| 43 | 166572 | 71027/23 | 67947/27 |
| 45 | 50036 | 23307/21 | 21016/24 |
| 47 | 1499708 | 691806/29 | 679221/34 |
| 49 | 6691588 | 3213741/34 | 3120455/39 |
| 50 | 30492 | 19014/225 | 1/1 |
| 51 | 1584820 | 782200/30 | 743974/34 |
| 53 | 13697135 | 6585628/36 | 6359458/41 |
| 55 | 13267972 | 6330185/35 | 6279733/41 |
| 69 | 78908 | 28775/227 | 1/1 |

The variation with width is substantial even with the rank
fixed. At width 69, maximizing over all ranks gives fuller
ratio 1150/2 at rank 17 and bit ratio 4222/38 at rank 22.
The data give no conclusion about exponential growth.
