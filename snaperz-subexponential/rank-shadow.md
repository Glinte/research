# How long do the first m minus one particles agree?

Compare two packed laps just as each reaches its all-one phase.
The widths are m and \(m+k\), with \(m\ge3\) and \(k\ge1\).
Write \(L(m,k)\) for the first positive sweep when their first
\(m-1\) particle positions disagree, using infinity if absent.

Keeping all m positions gives the uniform bound
[919](all-one-projection.md). Dropping just the last comparison
can preserve agreement for **billions** of steps. For example
at \((m,k)=(50,19)\) rank 50 first disagrees on step four.
It differs on 11989 isolated outputs before rank 49 first
disagrees on step 366649. This explains the shared segment in
the [one-site phrase scan](rank-gap-phrases.md#measurements-on-the-packed-lap).
With all-one time zero, the first 40 positions there agree
throughout the larger interval of outputs 0 through 366648.

## Classification from the all-one phase

**Theorem, computer assisted.** The following table is exhaustive
for \(L>5117\). The cap is sharp on the remaining pairs since
\(L(82,6)=5117\).

| m | k | L |
|---:|:---|---:|
| 50 | 4 | 73079 |
| 50 | 6 or 7 | 73065 |
| 50 | 12 or any \(k\ge14\) | 366649 |
| 66 | 12 | 366883 |
| 114 | 6 | 101933 |
| 242 | 6 | 300547 |
| \(146+32j,\ j\ge0,\ j\ne3\) | 6 | greater than 5117 |

In particular for **every** added mass except six, 366883 is
a uniform upper bound. The last row is unresolved in general.
For example \(L(146,6)>3\,000\,000\,000\). Both systems
are evolved cyclically without stopping at a packed state.
The [return test](#a-gap-in-the-possible-return-times) below
relates these comparisons to actual periods.

The [extra-particle analysis](rank-shadow-tail.md) bounds the
last family by \(L\le2p_m-m+3\) and restricts every early
return to \(p_m+k\) or \(2p_m+k\). A [separate comparison](rank-shadow-gap.md)
of the entire first m sites explains the long agreement at
146 by an independent cycle of the last six particles.

There is also a finite rule for all the short cases. Put
\(f(m,k)=\min(L(m,k),5118)\). Then
\[
 f(m,k)=f(m',\min(k,38)),\qquad
 m'=\begin{cases}
     m & m<99,\\
     99+((m-99)\bmod 32)&m\ge99.
     \end{cases}
\]
Neither the onset 99 for step 32 nor the tail cutoff 38 can
be decreased, as seen at \((98,12)\) and \((18,37)\) respectively.

## Why the finite comparison suffices

Use the all-one eroder G, which sweeps then deletes a terminal
singleton if there is one. Direct checks at \(T=5117\) give

* initial widths 128 and 160 delete on **exactly the same
  sweeps** through T, retaining widths 96 and 128,
* width 224 retains width 192.

Thus for \(m\ge130\) inserting 32 ones in the initial prefix
of 128 ones preserves the comparison through T. In detail the
[moving prefix identity](wall-window.md#moving-the-insertion-through-time)
writes each trajectory at any time up to T as the eroded prefix
followed by a word driven by its deletion bits. In both tests
the two trajectories share the eroded prefix. The driven words
for m and \(m+k\) are unchanged on passing to \(m+32\) and
\(m+32+k\) since both drivers are unchanged. The retained
prefix has 32 extra particles and 32 extra sites. Hence the
number of positions compared in the driven words stays the
same and their common translation is immaterial.

This reduces m to at most 161. For \(m+k\ge224\) the first
\(m-1\) positions are identical to those from width 224
through T by [prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling).
Indeed the common eroded prefix retains at least 192 positions.
The resulting 22578 finite comparisons give the stated table
of exceptions through T, and verify both shorter cutoffs in
the formula for f. Only rank \(m-1\) needs checking, since each
earlier particle sees at most one position farther right on
the input to a [rank sweep](rank-history.md#result).

For the longer comparisons at m equal to 50, the eroder at
width 64 retains 56 particles through step 366649, so k
equal to 14 covers every larger k. All other exact entries
come from individual comparisons, including a separate check
at 242. This leaves just the last row for a possible unbounded
family.

The [certificate](rank_shadow.cpp) verifies the erasures, the
full finite comparison, all exact long cases and the rank 50
mismatch count at width 69. The optional arguments run a
single pair up to a stated horizon. Output is the first
failure time capped at horizon plus one, then the number of
discrepancies at rank m and their longest run **strictly before**
failure within the horizon. These scans are literal and pay for
the observed length.

    g++ -std=c++17 -O3 rank_shadow.cpp -o /tmp/snaperz-shadow
    /tmp/snaperz-shadow
    /tmp/snaperz-shadow 146 6 5000000

## Continuing through a failed comparison

The [counter](rank_shadow.py) uses one smaller system to predict
many successive intervals on **the same** larger packed orbit.
It accepts an optional choice of m in \([2,n]\). Without a choice
it uses \(\max(2,n-2)\) for \(n\ge2\). This is an example of a
cut policy. No optimization claim is made for it.

Start at the all-one phase and put \(b=m-1\). Predict the next
positions of the first b particles by sweeping just the first m
in isolation. Let X denote rank b of the prediction. Supply its
four [motion symbols](rank-history.md#result) to a machine
holding the true positions of ranks b through n. Up to the first
failure the only possible first difference is at b. The input
position of b and its updated predecessor match. Thus

* a left move U or a free stay F is always correct,
* a right move D requires a split from the true rank m,
* a blocked stay J requires a tie with that rank.

On success advance b as predicted and sweep the rest with
this updated left neighbor. Keep the parity of visits to
site \(n-1\) and stop on position zero of rank n. At a failed
prediction read the smaller state **before** the disputed
step, replace ranks m onward by the true tail, and execute
one ordinary full step. Start a new forecast there if the
return has not occurred. The initial ramp contributes
\(n-1\) steps and one visit to site \(n-1\). The
[ordinary parity formula](counting-results.md) gives the
physical count. The one-particle case is immediate.

### One bit per step at even widths

When m and n are both even the machine can instead read just
the **directions of the smaller system's last particle**.
This also gives an exact description of the failure event.

Take any row in an [alternating sector](defect-front.md).
Good pairs start at parity h, equal to one minus the head
occupancy modulo two. For the m-particle prediction round
the true position y of rank m **up** to parity \(1-h\),
calling the result Y. Leave earlier ranks unchanged.

This is an m-particle row in the same sector. Indeed if y is
a right cell, truncating there leaves an even mass through it.
The last good pair is still either zero followed by an even
occupancy, or two odd occupancies. A head outside the pairing
has even mass. If y is a left cell, truncation through rank m
puts a positive even number there. Moving its last particle
to the right restores two odd occupancies. In this case rank
\(m-1\) is also at y, so \(y+1\le m-1\). The procedure applies
at every phase and uses no information about future positions.

On the isolated row Y moves by one at every step. Write
\(Y'\) for the next position. The new X is \(\min(Y,Y')\)
by the last [rank gate](native-arch.md#1-one-walk-for-each-pair-of-particles).
The exact failure condition is
\[
                      Y>y \quad\text{and}\quad Y'=Y+1.        \tag{1}
\]
If \(Y=y\), rank b sees the correct input on its right.
A predicted left step of Y always occurs. A predicted right
step can be blocked at y. This leaves the actual rank m one
lower than the prediction, in precisely the phase that rounds
back up to the predicted value.

If \(Y=y+1\), the true rank m is on a left cell and has a
forced blocked stay by the even-sector rule. A predicted
left step of Y has X staying at y with a split on the input,
so X is making a free stay. This remains correct with a tie
and the two versions of rank m agree again. A predicted right
step would advance X from y to \(y+1\). The actual tie blocks
it. This proves (1), including consistency of the rounding
at every successful step. On failure the new true ranks b
and m are both at y and rank m now has the required parity.
Thus a fresh forecast after failure needs no rounding.
Neither does the all-one start.

In particular, from the all-one start the first disagreement
through b occurs on the second of **two successive predicted
right steps** when the first is suppressed at m. Until that
event, differences at rank m can occur only on isolated ticks.
The proof of this rule uses the even sector. The width 69
example in the classification is checked separately.

## A gap in the possible return times

Take **even** m and k with \(m\ge4,\ k\ge2,\ n=m+k\).
Write \(p_a\) for the packed period at width a and \(L=L(m,k)\).
Then L is finite, and exactly one of the following holds.

* **Early return.** \(p_n=n-3+L\) and \(p_m\mid(p_n-k)\).
* **Later return.** \(p_n\ge n+m-4+2L\).

For example at \(m=18,\ k=6\) the first case gives
\(942=2\cdot468+6\). At \(m=146,\ k=6\) the certified
comparison gives \(p_{152}\ge3\,000\,000\,150\). Unless
\(p_{146}\) divides \(p_{152}-6\), the lower bound is
\(6\,000\,000\,296\). Tracking the [next terminal visit at
146](rank-shadow-gap.md#what-three-billion-steps-imply) improves
the unconditional bound to \(3\,000\,003\,920\). It gives
\(6\,000\,000\,300\) unless width 146 has exactly 788 terminal
visits per lap and \(p_{146}\equiv292\pmod{14}\).

**Proof.** Put \(a=m/2,\ r=n/2,\ d=r-a\).
Use the [paired tape](paired-layers.md) of width n with
r marks. Write q for the row number, so row 1 is the
first update from packed and row 0 fixes the packed tape.
The active left endpoints have parity \(r+q\). Mark j,
numbered from zero, is at
\[
               j+P_{2j+1}(q+r-j)
\]
after row q, where P denotes ordinary particle positions
starting from packed at time zero. We use both this retiming
and the fact that the phased tape has period \(p_n\).

Call a row marked if marks \(a-1\) and a occupy **the same
active bond** and the preceding bond is occupied. Removing
all marks from a onward before this row changes the update
of the first a marks exactly in this case. Indeed a control
uses only sites to the left, and only the last retained mark
could swap into a deleted one. The marked-row predicate is
unchanged by the row itself since each bond keeps its mass.
Since each row is an involution and row zero fixes the packed
tape, the dates of marked rows are invariant under
\(q\mapsto p_n-q\).

Row \(h=d-1\) is marked. For \(h=0\) use the packed tape
directly. Otherwise the first \(a+1\) marks just before that
row are still at sites 0 through a. Indeed on the ordinary
ramp \(P_i(t)=\max(0,t+i-n)\) for \(0\le t\le n-1\).
Substituting \(q=d-2,\ j\le a\) in the retiming gives the
claim. The active bond starts at \(a-1\), and \(a\ge2\)
supplies its control.

After row d the first a marks still occupy the packed
positions, again by the ramp. Row d itself cannot be marked
since the bond starting at \(a-1\) has the wrong parity and
the first a marks were packed after h. Align row \(d+u\)
of the large tape with row u of the smaller tape. Both
use the same active parity. The two ordinary times sampled
for mark \(a-1\) are \(u+k+1\) and \(u+1\). These give
identical positions until \(u=m-2\) inclusive by the ramp,
ending at the two all-one phases. Thereafter the first
disagreement is exactly L steps later. Only mark \(a-1\)
can disagree first, and this occurs on the first marked row
after h. Thus its date is
\[
                   q_* = d+m-2+L.
\]

In fact such a row always exists. The reflection of h occurs
at \(p_n-h>d+m-2\) since the last particle needs \(n-1\)
steps out and at least as many back. Hence \(q_*\le p_n-h\).
If strict, its reflection is also after h, so
\(p_n-q_*\ge q_*\). This proves the later bound.

In the equality case \(p_n=q_*+h=n-3+L\). The first
disagreement is two ordinary steps **after** the full return.
At the return, the smaller system agrees with the rounded
projection by (1). That projection is packed since the full
row is packed. The smaller system's time from its own packed
start is \(p_n-k\), proving divisibility.

The paired mode of the [checker](rank_shadow.cpp) applies
the two tapes' swaps in blocks of 64 sites. It starts the
comparison after rows \(m-2\) and \(d+m-2\) respectively,
testing for a right swap that the larger tape would suppress.
It prints L capped at one more than the supplied horizon.
The default certificate compares the two implementations
on every even pair in the finite classification and on the
long test at 242. The three-billion-step lower bound uses
the separate command below. This still pays for each layer.

    /tmp/snaperz-shadow --paired 146 6 3000000000

## Return times without parity restrictions

For **all** \(m\ge3,\ k\ge1\) either the same early return
holds, or
\[
                        p_n\ge n+m-5+2L.                      \tag{2}
\]
The loss of one tick is necessary, for example at
\(m=3,\ k=2,\ L=5,\ p_5=13\). If \(p_m\mid(p_n-k)\)
and the return is later, the stronger
\(p_n\ge n+m-3+2L\) holds without any computation.

### A congruence test from one rank

Use all-one time zero, writing \(W_i^n(t)=P_i^n(n-1+t)\)
and \(K=p_n-n\). The [rank reflection](family-reversal.md)
gives
\[
                     W_i^n(t)=W_i^n(K+2-i-t).
\]
Indeed \(P_i^n(n-i-t)\) starts at zero by the ramp and
obeys the same gates as \(P_i^n(t)\). Put \(s=n-i-t\).
In the reversed update the new left neighbor is sampled at
ordinary time s and the old right neighbor at \(s-1\).
These are exactly the inputs for undoing the involutive
gate. This proves the identity by stepping from packed.

First, the agreement must end by two ticks after the larger
return. If the systems still agree through that return, the
first \(m-1\) smaller positions there are all zero. If the
last position is positive, rank \(m-1\) advances immediately.
If it is zero, the entire smaller row is packed, so
\(p_m\mid(p_n-k)\) and rank \(m-1\) advances on the second
tick. The larger one stays zero on both. Hence \(L\le K+3\),
and equality implies the stated divisibility.

Now suppose \(p_m\mid(p_n-k)\), equivalently
\(K\equiv -m\bmod p_m\). The reflection formula then holds
**with this same K** at smaller width. Rank \(m-1\) agrees
on all dates \([1-m,L-1]\), including the synchronized
ramps, but disagrees at L. Thus its reflected date
\(K+3-m-L\) lies outside that interval. This gives
\(K=L-3\) or \(K\ge m-3+2L\), proving the stronger claim.

### Recovering a uniform bound using two particles

For \(n\ge64\) we can recover the [known lower bound](carry-return-layers.md)
\(K\ge877222\) by using only a palindrome test at rank two
and one failure at rank 49. The earlier theorem covers more
general orbit segments.

The eroder from 64 ones keeps at least two particles at all
times \(0,\ldots,T\) with \(T=439771\). Thus the first two
positions agree across all widths at least 64 through T.
Also \(K\ge T\) by the [erasure lower bound](erasure-front-counterexample.md)
\(p_n\ge n-1+H(O_n)\) and monotonicity of H. The retained
two particles alone require two further erasure ticks.

For \(T\le K\le2T\), the common second-position word has a
palindromic suffix starting at \(K-T\). The checker compares
all suffixes of length at least 2321. Only those starting
at 1 and at 437451 qualify. The latter already gives
\(K=877222\). The former gives \(K=439772=p_{50}-50\).
This is excluded by the congruence test with \(m=50\)
and \(L=366649\). In fact rank 49 would also have to
disagree at the reflected date 73076.

### Finishing the classification

For \(n>5376\) the [erasure delay](clock-lift-growth.md)
gives \(p_n\ge2n+244977\). Combining with the preceding
bound for \(64\le n\le5376\) proves (2) strictly whenever
\(n\ge64,\ L\le5117\). The classified longer comparisons
at \(n\ge64\) have \(m\le242,\ L\le366883\), so
\(K\ge877222\) suffices for these as well. The remaining
family has even m and k, covered by the paired proof.

For \(n<64\) the checker follows each larger lap from the
all-one phase to the first return or a cap above the claimed
thresholds. It finds 16 cases of equality in (2), all with
\(n\le24\), and the following 25 early returns. The table
is exhaustive except for possible further early returns in
the unresolved six-particle family.

| m | k |
|---:|:---|
| 3 | 1 |
| 4 or 5 | 1 or 2 |
| 6 | 2, 3, 4 or 6 |
| 8 or 16 | 1, 2 or 4 |
| 9 or 17 | 1, 2 or 3 |
| 10 | 2 |
| 18 | 2, 4 or 6 |

## Compressed construction and cost

Let Q be the number of failed forecasts in the restart procedure.
Define two more statistics directly on the packed lap.

* \(J_b\) counts [distinct normalized endpoints](rank-merge.md)
  on the first b rank positions, with cut b treated as absent.
  Use the true positions at every time, including effects of
  the tail. Put \(J_1=0\).
* S counts the different simultaneous positions of ranks m
  through n. For \(k=n-m\) one has
  \(S\le\binom{n+k}{k+1}\) by weak ordering.

The counter takes
\[
                  \operatorname{poly}(n)(1+Q+J_b)S             \tag{3}
\]
bit work. In particular S costs \(2^{o(n)}\) whenever
\(k=o(n)\). The procedure needs none of these bounds as input.

**Construction.** Use the [merge table](rank-merge.md) on
m-particle queries, shared across restarts. A forecast begins
with a short horizon, then doubles up to the remaining cap
from \(4^n\). Ask for the earliest pending merge in this
horizon. Before committing such an event at step t, check
the entire forecast up to \(t-1\). If no event is pending,
check through the horizon. Every checked interval is already
certified on the smaller system. Stop on the first return or
disagreement. Commit the pending event only if the check
passed without stopping and the next step passes too.
For that extra check simply sweep the known row at step
t minus one. A fault there leaves the last accepted row
available. At a correct packed return finish certifying
that tick as well. Thus every committed event falls within
accepted time.

To read the motion word of one rank, concatenate binary powers
of known whole covers and a final partial cover. For a whole
power concatenate its two halves, memoizing by key, power
and rank. For a partial cover ending on a merge frame, append
the single letter from the positions immediately before and
after that frame. Otherwise find the component containing the
rank in the last frame. Read the word to that component's
birth, then the remaining word in its smaller trajectory.
Both its exteriors have stayed free throughout that part,
so even the distinction of blocked and free stays is correct.
A singleton contributes a run of free stays.

Memoize partial words as well. Within a key the frame times
and the times immediately before them have only polynomially
many possible rank requests. Each other read produces at most
one other such unlisted request, on a strictly narrower
component. Known powers use at most \(O(n)\) levels. This
costs polynomially many grammar nodes per key and per check,
including the [balanced concatenations](local_history_words.py).
Read each grammar node by the suffix machine, keeping its
reply for each encountered entering state. Such a state has
one site in addition to the true tail of size S, even in
the binary version. A failed letter is tested but never
consumed, so no fictitious tail states are charged. The
reply gives the accepted length, ending state, terminal
parity and reason for stopping.

**Why few keys suffice.** Each new component in a committed
merge has a witness in the isolated forecast, by the
[merge charge](rank-merge.md#why-the-charge-is-on-the-packed-lap).
Births wholly within b are counted by
\(J_b\). Consider a birth ending at m with a witness ending
at t. If a last required cut is strictly before b, deleting
the m-th position still leaves an endpoint in \(J_b\). There
are at most n choices for the extra position. Two-particle
births have just two normalized rows anyway.

It remains to consider a last required cut at b on a witness
of at least three particles. This cut stays free until t.
Stop at first coverage of the remaining ranks on the left,
strictly before t. Their normalized row is counted in
\(J_b\), with cut b absent. In the predicted system they then
advance autonomously to the first hit of one below the
stationary right particle, including that final unblocked
advance. On that tick the right particle steps left into a tie.
Its relative height at rest has at most n choices. This
recovers the birth row without assuming that the true rank m
was stationary. Hence the number of keys, including starts,
is at most \(\operatorname{poly}(n)(1+Q+J_b)\). There are
only polynomially many merges per key and horizon increases
per restart. This proves (3).

### Relation to the full merge count

The improvement in agreement time alone does not weaken the
known sufficient condition on J. In fact
\[
                J_b\le n^2 J,\qquad
                J\le\operatorname{poly}(n)(1+J_b)S .
\]
For the first inequality extend a witness to the component
on all ranks. Its last required cut still first meets on
the final tick, so take a subrow of a full endpoint. For
the other direction consider an endpoint involving both
sides of b. Stop the witness when its ranks through b have
first connected. Use the first tick for a singleton. Record
this prefix row up to translation, its base site, all
remaining positions through n and the index of a cut first
meeting at the end of the original witness. The left
exterior stays free, so from this row run to the first
contact there at or after the recorded tick. This recovers
the endpoint. Ranges confined to the suffix cost at most
\(n^2 S\). Thus a subexponential bound on the right of
(3) would imply subexponential J as well. A general bound
on either is open.

## Checks

The [tests](rank_shadow_tests.py) compare forecasts on every
Catalan row through width seven, test the binary transition
on every even-sector row through ten and check the period
and pulse count at every retained width through 18. They
check the key bound through width 16 by enumerating the
truncated endpoints directly. Each cached input tail must
occur on the real lap. The tests also evaluate a repeated
input of length \(2^{60}+13\)
using fewer than 300 grammar nodes.

| n | m | Period | Faults Q | Longest accepted prefix | Merge keys | Grammar rules | Cached replies |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 26 | 20 | 4692 | 380 | 51 | 359 | 345 | 1218 |
| 31 | 26 | 115318 | 12934 | 4387 | 15874 | 22340 | 86083 |
| 35 | 16 | 201661 | 751 | 467 | 154 | 1703 | 409963 |
| 35 | 34 | 201661 | 6845 | 11952 | 29518 | 241560 | 218557 |

These are separate runs with empty tables. Width 35 illustrates
the tradeoff between generating a smaller driver's word and
tracking a larger tail.

    python3 rank_shadow.py 26 20
    python3 rank_shadow.py 35 16
    python3 rank_shadow.py 25 18 --compare 8000
    python3 -m unittest rank_shadow_tests
