# Spatial period can only halve: exact all-one basin reductions

The ring predecessor construction gives a new invariant and an exact
reduction for attraction to the all-one fixed point.

**Theorem.** Under one ring step, primitive spatial period stays the
same or is halved. Its odd part is invariant along every trajectory,
at every mass. If a width-N word reaches all ones, its primitive spatial
period is a power of two dividing N. Writing `m=2^v_2(N)`, it must be
the repetition of a width-m word in the width-m all-one basin, with
exactly the same first collapse time.

The complete width-16 basin has 12,195 states but only 772 rotation
classes, with maximum collapse time 623. The compiler stores these
classes and exact rotation and observation data. This gives complete
all-one basin membership for every width not divisible by 32, as well
as every supplied word of primitive spatial period at most sixteen.
Members admit exact powers and last-cell-one counts at arbitrary
binary-supplied times, without replaying those times.

This is a restricted ambient-ring algorithm. The canonical embedding
has mass N-1 and primitive spatial period N; its period computation
is not reduced by this theorem.

## 1. A periodic predecessor has period p or 2p

Let a target x have primitive spatial period p on an N-cell ring.
Use the [closed carrier characterization](ring-predecessors.md):

    h_b(c)=b if c=0; 0 if c=1; b+1 if c>=2.

Across one p-cell copy, the exact outgoing carrier depends only on
the category of the incoming carrier: zero, one, or at least two.
The induced three-point map H has only fixed points and two-cycles.
Indeed any input other than one has rank at most two; if all inputs
are one, H is a power of the transposition of categories zero and one.
In particular H cannot have a three-cycle.

A closed carrier around the full N-cell ring must lie on a cycle of H.
Its category pattern repeats after one or two input copies. The actual
carrier values do too, since one nonempty copy forgets the magnitude
inside an incoming category. The emitted predecessor y consequently
has spatial period dividing p or 2p.

Conversely, the primitive period r of y must be a multiple of p:
the ring rule commutes with rotation, so the image of an r-periodic
configuration is r-periodic. Hence

    per(y) in {p,2p}.                                (1)

Applying (1) to an input and its image proves the theorem. It is not
a statement about temporal period, which can have arbitrary odd factors.
Spatial-period loss can occur at most v_2(N) times along a trajectory,
but the time between losses is not bounded here.

## 2. Reduction to the dyadic part of the width

Write `N=m r`, with m a power of two and r odd. If x reaches all ones,
(1) implies that its primitive spatial period divides m. Thus x=u^r
for some width-m word u. The radius-one rule commutes with repetition:

    F_N^t(u^r)=(F_m^t u)^r.                          (2)

It follows that x reaches all ones if and only if u does, with the
same first hitting time. This also proves the converse and preserves
every coordinate observation modulo the repeated block length.

More generally, any supplied repeated word D^q can be queried from
its primitive block, even when q is supplied in binary. Equation (2)
does not require odd q; the odd factor is used to bound the size of
the block needed to classify every width-N input.

At odd N the basin contains only the all-one word. At widths with
dyadic part at most sixteen, the finite catalogues below give a complete
decision. For larger dyadic part, an input of non-dyadic primitive
period is still excluded immediately. A missing entry in an incomplete
larger catalogue is explicitly unresolved.

| Base width | Rotation classes | Labelled states | Maximum collapse time | Ordinary initial return |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 1 |
| 2 | 2 | 3 | 1 | 2 |
| 4 | 6 | 19 | 5 | 6 |
| 8 | 16 | 99 | 15 | 16 |
| 16 | 772 | 12,195 | 623 | 436 |

## 3. Construct the basin modulo rotation

Start from O_m and repeatedly construct every predecessor using at
most 6m gates per target. Canonicalize each predecessor by its least
cyclic rotation and retain each representative once. Every predecessor
of a rotated target is the corresponding rotation of a predecessor of
the representative, so this explores the entire basin without storing
every spatial phase separately.

If a new representative y is a rotation by s of a predecessor of x,
then

    F(y)=rotate_left(x,s).                           (3)

Store this parent, its rotation s, and depth `depth(x)+1`. Depth is the
first all-one time. Any duplicate representative has the same depth
and the same parent rotation modulo the parent's primitive period.
The root's self-predecessor is the sole cycle in this reverse search.

When the queue empties, the recorded set is closed under every
predecessor. This proves completeness: any state reaching the root
would otherwise have a first unrecorded predecessor of a recorded state.
No enumeration of the other ring attractors is needed. A node cap
returns a partial positive catalogue, never a negative membership proof.

Each representative of primitive spatial period p accounts for exactly
p distinct labelled states. Thus the physical basin size is obtained
by summing these periods, without enumerating all rotations.

## 4. Powers, clocks, and observations

For each representative y and each power of two not exceeding its
depth, store a jump consisting of:

* the ancestor representative after that many steps;
* its accumulated rotation;
* a length-m vector of the number of times each coordinate equals one
  at positive times during the jump.

If two jumps have rotations s and r and observation vectors a and b,
their composition has rotation s+r modulo m and vector

    c_k=a_k+b_((k+s) mod m).                         (4)

This retains the phase information that would be lost by storing only
the rotation class. Binary lifting constructs the table from (3) and
answers a supplied time T with O(log(D+1)) jumps, where D is the maximum
recorded collapse time. Once all ones is reached, every further step
adds one observation and leaves the endpoint fixed.

The endpoint is returned as a primitive occupancy block and a repetition
count. The visit count and parity refer to the caller's last ring cell,
at times 1,...,T, including the final time and excluding the source.
They are not substituted for the physical extender count.

If B rotation classes are actually constructed, compilation uses
`O(m B log(D+1))` coordinate and observation operations, in addition to
integer costs at their actual bit lengths. Period tests and least
rotation use linear comparisons. Construction, failed capped work,
stored coordinates and every jump annotation are charged. Query work
is linear in the explicit input block plus m, and logarithmic in D,
with arithmetic depending on the bit lengths of T and the repetition
count. It does not depend linearly on T or the number of copies.

The crude bound B<4^m gives a `4^m poly(m)` construction, where
`m=2^v_2(N)`, followed by linear reading of an explicit input. This is
subexponential in N when m=o(N), but is a bound for this attraction
problem only. In the worst case m=N; no subexponential worst-case
canonical counting bound follows.

## 5. Quiet cuts connect this basin back to the original boundary

For a basin representative x of depth d, mark coordinates that stay
zero at all times 0,...,d-1. The mask for the all-one root is the full
mask, because its tested interval is empty. If (3) is the parent edge,
then the child's mask is exactly

    Q(y)_k=[y_k=0] Q(x)_((k+s) mod m).                (5)

An ordinary Catalan word u reaches O_m after d inverse sweeps, with
terminal zero until that final step, if and only if it is a rotation
of a basin member whose terminal coordinate is in this mask. Indeed
that cut's cyclic flux vanishes at every preceding step, so ring and
ordinary inverse sweeps coincide. Conversely a ring history with such
a cut is an ordinary inverse history ending at O_m. Reversing its
finite gates proves that the source is Catalan.

Therefore, if tau_m is the first positive ordinary terminal-one return
from O_m, the quiet phase states are exactly

    O_m, A_m O_m, ..., A_m^(tau_m-1) O_m.             (6)

There is exactly one such labelled state at each depth 0,...,tau_m-1.
This gives an independent way to certify the previously known initial
return clock; it is not a new formula for the full period p_m.

There is also an all-width stopping certificate. A new spatial period
2m in a reverse history can first appear only above a primitive-m
target with no predecessor on the m-ring. Such a target is a leaf of
the complete m-basin. (The all-one period-one exception is handled
before m>=2.) If every leaf has empty quiet mask, all its repetitions
and all further predecessors retain empty masks by (5). Hence no
larger spatial period can create a new quiet phase.

At m=16 both leaf classes have empty masks. This finite certificate
recovers the established all-width clock:

    tau_N = 1    if N is odd;
            2    if v_2(N)=1;
            6    if v_2(N)=2;
           16    if v_2(N)=3;
          436    if v_2(N)>=4.                        (7)

The new basin also contains collapse histories of depths 451 and 623,
but neither leaf history has a quiet cut. Their longer clocks cannot
be imported into the open-boundary canonical computation unchanged.

## 6. The repeated block in the saved long gap

The width-50 gap starts from B^3||(2,0), where

    B=(2,1,1,0,2,1,1,0,2,0,2,1,1,1,1,0).

The basin tool certifies F_16^303(B)=O_16 and a quiet terminal cut
through time 302. Consequently, for every q>=1 and every Catalan suffix v,

    I^(303)(B^q||v)=O_(16q)||I^(303)(v).              (8)

Each seam has zero flux until that final update. Intermediate times
through 303 have the corresponding smaller-block product identity.
The full last-cell observation comes from the suffix if v is nonempty;
if v is empty, the first positive terminal-one event is exactly 303.

This explains the repeated starting block and gives an exact reverse
interval with arbitrary suffix. It points back toward the all-one
checkpoint. It does not evaluate the opposite, 439,518-step forward
gap. The finite basin is retained as a power and membership tool;
boundary interactions beyond its quiet interval remain the counting
problem.

The boundary difference can be stated exactly. For any Catalan x of
width n, let b=x_last. Then x_0>0, b is zero or one, and the omitted
wraparound flux is -b. Therefore

    I_n(x)=F_n(x)+b(e_0-e_(n-1)).                     (9)

Ordinary dynamics is thus the critical ring interrupted by a unit
transfer at each terminal-one observation. At O_n, for n>=2, the first
corrected state is `(2,1^(n-2),0)`, of primitive spatial period n.
This boundary forcing can change the odd part of the spatial period;
the invariant from Section 1 does not constrain the forced system.
A useful continuation would compute the next terminal event between
these corrections efficiently. Merely enlarging the unforced all-one
basin does not provide that constructor.

## Verification

The tests verify primitive periods and rotations exhaustively on small
words, compare every small input/image spatial period, classify entire
small mass-equals-width shells by direct orbit following, and compare
all spatial phases and exact visit counts with literal powers. Reverse
closure certifies all 772 width-16 classes. Repetition and time queries
above 10^100 are evaluated without expansion. Capped catalogues never
certify missing states as outside.

The [saved independent audit](results/ring-spatial-basin.json) checks
227,238 input/image period pairs at varied masses. It verifies 141,538
power-and-phase queries across the complete small basins, including
140,816 at width sixteen, with exact endpoint and observation counts.
There are 797 quiet-mask certificates. The width-16 power checks use
251,794 independent padded inverse sweeps and 11,834,318 gates, while
its constructor uses 49,472 carrier and predecessor gates, 92,448
observation additions, and stores 104,800 observation entries. Query,
construction, and reference work are recorded separately.

The arbitrary-suffix identity is checked at every intermediate time
on 260 cases: q=1,2,3,7 and every Catalan suffix through width five.
This uses 78,780 full reference sweeps. The recovered initial terminal
clock agrees with independent ordinary dynamics at every width 1--96,
and is queried at width 2^100 without expansion. Powers at time 10^120
on 10^100 copies of B retain the exact count `10^120-302`.

A width-32 construction capped at 10,000 rotation classes remains
incomplete, with two pending classes and maximum recorded depth 5,151.
Its stored deepest member is independently verified, but no full
width-32 classification or maximum depth is claimed. The cap includes
3,691,072 stored observation entries; these are not free metadata.
All seven dedicated tests and 37 related tests pass, including the
boundary forcing identity on every Catalan state through width ten.
