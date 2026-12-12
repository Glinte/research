# When newly blocked particle gaps reopen

Write z_i=p_(i+1)-p_i for the internal particle gaps, 1<=i<n.
Call i blocked if z_i>=2, so the [gap gate](facilitated-sweep.md)
H_i cannot move particle i+1. Count time in inverse sweeps I.

**Deadline theorem.** Suppose i becomes blocked in the step from time
-1 to time 0. Take j to be the greatest blocked rank strictly below i
at time -1, or zero when there is none. Write b=i-j.

* The new value z_i is two, b>=2, and the b particles of ranks
  j+1,...,i at time 0 form a contiguous composition (a,u) with a>=2.
* Set T to the first extension time of this composition under I, padded
  with zeros. Then T<=2b-3. If j=0 the new gap first reopens exactly
  at time T. If j>0 the first reopening of either j or i is at most T,
  allowing j to reopen at time 0. Unless j reopens by T, rank i reopens
  exactly at T.
* In fact, agreement through only max(0,|u|+2-a) source ticks
  suffices to force reopening of i exactly at T, even if j then
  opens. A sufficiently large pile inside u removes the need to
  monitor j at all.
* The bound is sharp for every b>=2. In the
  [two even sectors](defect-front.md) every blocked internal rank is
  even and each complete blocked interval has odd duration.

The [algorithm](frontier_birth.py) reads births and predicts T from
the pre-step gaps alone. It also computes T for a supplied run with
binary-encoded occupancies in time polynomial in its input length.
These facts control new gaps, including behind other active gaps.
If the older gap reopens first the theorem gives no further deadline
for i. Long intervals can and do continue past such a reopening.

## 1. Binary segments in one inverse sweep

The gates act in decreasing index order. An initially blocked rank
remains idle when its gate is reached, since the gates to its right
cannot have changed it. Partition the old internal gaps into binary
segments between these ranks, also allowing the endpoints. Position
zero is a virtual left boundary, with the first particle fixed. The
positive terminal gap at n serves as the last right boundary.

On a segment s the inverse sweep outputs the following binary or
single-birth segment. The last column changes the boundary gap on
the right, which is positive at the start of this segment's update.

| s | new segment | boundary change |
| --- | --- | --- |
| empty | empty | 0 |
| v 1 | 0 v | +1 |
| 0^k with k>=1 | 1 0^(k-1) | -1 |
| v 1 0^k with k>=1 | 0 v 2 0^(k-1) | -1 |

Indeed a trailing nonempty zero string pulls one unit from the right
boundary and passes it to the leftmost zero of that string. A one
turns to zero while adding one to its right. When its right neighbour
was the recipient of the previous transfer, this creates a two.
With a zero now exposed on the right, the remaining prefix v simply
shifts right by one with a zero prepended. Applying that last rule
immediately after a terminal one gives the second line.

The last line creates every new blocked gap. The local composition
has gap string 0 v between particles j+1 and i, so b=|v|+2 and its
head a is at least two.

## 2. First reopening

As long as both boundaries are blocked, particles j+1 and i+1 stay
fixed, and particles j+1,...,i evolve as an independent inverse
sweep. To verify the right boundary of this statement, the gate
moving particle i needs only a positive next gap. It has one in the
original system. The completed local composition of width b is
Catalan and remains so, hence it too has a positive terminal gap.
The agreement includes the step on which a boundary reopens.

Thus i reopens as soon as the local composition first extends its
support by one position, unless j reopens first. Writing m=|u|, the
[reach bound](frontier-reach.md) gives

    T <= b-a+m+1 <= 2b-3.

For sharpness take n=b+1 with old internal gaps 1^(b-1) 0. The
new local run is (2,1^(b-2)), j=0 and the sharpness case of the
reach bound gives equality.

More generally, suppose j and i currently bound the same kind of
run (a,u) at a gap z_i=d>=2. If a>=d, then the required level
m+d is within W=a+m. With the same boundary qualification the
first reopening occurs within b-a+m+d-1 steps. This uses the
general reach bound even when the blocked interval began earlier.

## 3. A bound by the number of cells alone

For x=(a,u,0,...), a>=2, m=|u|, let T(u) be the time to occupy
zero-based site m+1. It is independent of a. A stronger cutoff is

    u_i > m+1-i   implies   T(u) = T(u_(i+1),...,u_m),
               1<=i<=m.                                      (1)

Here the tail after deleting through u_m is empty and T(empty)=1.

Mark a positive pile with value at least one more than its distance
to the target. When its right neighbour is positive, the marker stays
put and its value is unchanged or increases by one. A positive left
neighbour can take at most the one unit supplied by the right. When
its right neighbour is zero, the marker advances one site, now with
its old value minus one. The inverse gates to its left cannot change
that new pile. Hence the marker remains positive through arrival.
The motion of this marker and the entire word strictly to its right
are independent of everything to its left and of its exact value
above threshold. This proves (1) by using u_i as the marker in the
full word and as the head in the shortened word.

A marker on site j<=m waits for exactly the length of the positive
run immediately to its right, unless another pile already hits the
target. Each inverse sweep while waiting shortens that run by one.
Before the target is hit, the wait is at most m-j. Starting the marker
at zero with head m+2 gives the bound

    T(u) <= sum_(j=0)^m (m-j+1) = (m+1)(m+2)/2.             (2)

The head can always be chosen this large by head independence.
This is also a finite-time version of a consequence of the
[terminal-cap principle](terminal-cap-maximum.md). Any word confined
to sites 0,...,m with a pile strictly exceeding its distance to site
m+1 must visit that site within (2), even without a periodicity or
mass promise.

The rightmost deletion in (1) leaves a tail of length k<=m whose
entries obey the staircase bounds k,k-1,...,1. The possible residual
tails number at most sum_(j=0)^m j!. The evaluator uses the head two
and exactly one extra zero as a target. Until first entry, omitted
sites to the right are zero and inert. The reduced initial mass is at
most 2+k(k+1)/2. Thus it takes a scan of the binary input and O(k^3)
coordinate operations on O(log(k+2))-bit values, with O(k) such
working registers. No expansion of a large input pile is necessary.

## 4. How soon the older gap must reopen

Let s=max(0,m+2-a), so 0<=s<=m<=b-2. Suppose j=0, or that its
gap is blocked at times 0,...,s-1 while i remains blocked. Then i
reopens exactly at T, even if j reopens at time s or later.

Indeed if T<=s the independent calculation already applies through T.
Otherwise, for s initial ticks the local run contracts with a zero
to its left, gaining one at its head each tick. At time s it has at
least m+2 units on its original first site. This is one more than
the distance to the target, so the marker proof works from that time
onward under arbitrary changes on the left. The time T agrees with
the independent calculation in both cases. If some entry of u
exceeds its distance to the target, (1) supplies the same protection
from time zero by marking that entry instead.

Consequently any longer lifetime requires j>0 and a first reopening
of j by time m+1-a<=b-3. It also requires u_i<=m+1-i everywhere.
In particular, at birth the gap z_j must already be at most m+2-a,
since its right endpoint stays fixed while blocked and its left
endpoint moves at most one place per tick.

## 5. Parity

In an even sector, every positive cell followed by zero is the second
cell of a good pair, viewing an unpaired even head as preceded by a
virtual zero. The cumulative mass through that cell is even. This
applies at the left endpoint of every blocked gap. The pair alignment
flips each sweep. While the gap remains blocked its left endpoint
therefore changes parity and moves exactly one place. On reopening,
a gap at least two can only go from two to one. Each complete blocked
interval begins at two, moves in unit steps and ends at one, giving
odd duration.

Independently, if every entry of u is odd then T(u) is odd. Choose
a>=2 so the total mass is even. The resulting run lies in an even
sector, and its rightmost occupied cell is initially a pair end.
Immediately before first extension that same site must again be a
pair end, so the number of intervening sweeps is even.

## Replay

Run `python -m unittest test_frontier_birth`. Checks include every
transition through width nine, the sharp family through b=69, every
run tail through five entries in 1,...,5, and a 1,001-digit pile.
