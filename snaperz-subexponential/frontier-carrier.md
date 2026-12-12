# Exact periods of a cyclic capacity-one carrier

Consider q>=1 unbounded boxes of nonnegative occupancy and a one-ball
carrier. At each tick drop the ball if carrying one. Otherwise, pick
up a ball from the first box if possible. Move the updated box to
the end. Write a state as (c,x_0,...,x_(q-1)). A tick sends it to

    (d,x_1,...,x_(q-1),x_0+c-d),        d = [c=0 and x_0>0].

Call a tick **idle** if c=x_0=0. The map is invertible. A final
carrier bit one indicates a pickup. With final bit zero the final
box is positive precisely in the drop case.

**Theorem.** [frontier_carrier.py](frontier_carrier.py) computes the
primitive tick period, number of idle ticks and number of pickups in
time polynomial in q and log(M+2), where M includes the carrier's ball.

This is a box-ball system with a retained carrier. Equivalently place
a capacity-one box and q boxes each of capacity greater than M around
a circle and pass an additional large carrier from right to left with
periodic boundary conditions. At equal capacities the box and carrier
exchange contents. At the one-box the update is exactly the tick above,
and periodicity supplies the updated last box. The vacancy numbers
below are related to [Kuniba and Sakamoto's discussion of inhomogeneous
systems, Section 3](https://arxiv.org/pdf/0708.3287#page=17). That
discussion formulates a conjectural extension of a theta function
solution. The proof here uses elementary elimination and requires no
inverse-scattering theorem.

The [ordinary Snaperz application](frontier-boxes.md) transfers these
periods and carrier statistics to actual sweep clocks and terminal
observations at arbitrary width.

## 1. Induce at an idle tick

When q is odd, 2q consecutive nonidle ticks restore every box and
the carrier. Each box receives one ball and gives up one. Thus in
at most 2q steps we find an idle tick or the primitive period. When
q is even, first reach c=0 by at most one tick. With t the least
occupancy at even indices, the ensuing qt ticks are t whole turns
subtracting t at every even index and adding t at every odd index.
This is one arithmetic jump. A zero donor now causes an idle tick
within one turn.

An idle state is (0,0) followed by a word W of length n=q-1. Set

    t = min(W_0,W_2,...) if n is odd,        t = 0 if n is even.

Subtract t from the even-indexed entries of W, obtaining a normalized
word w. Thus a normalized word either has even length or has a zero at
some even index. For such a word let 2r be the first even index with
a zero, allowing the sentinel at index n when n is even. Split

    w || 0 = A || 0 || B,            |A| = 2r.
    S(w) = B || A',                  A'_j = A_j + 2(j mod 2)-1.
    l(w) = 2r+1,                     H(w) = sum(A).

From (0,0,w) the idle tick and the next r pickup/drop pairs give
exactly (0,0,S(w)), the first next idle state. Its elapsed tick count
is l(w). The statistic H will let us sum longer passages later.

For an unnormalized W, the initial idle tick is followed by t whole
turns on W || 0. They remove t at even indices and add t at odd
indices. The remaining r pairs do the same local update as on w.
Reindexing the result after the next idle box gives S(w) with t
restored at every even index. Indeed the entries in B start at odd
old index, and the even positions in the final A' part also come
from odd old indices when n is odd. The sentinel contributes a
new zero in an even position of S(w). Thus normalization conjugates
the idle map at fixed t, and each idle passage costs qt additional
ticks. It remains to count on normalized words.

## 2. Delete all largest neighboring pairs

For a nonzero normalized word the length is at least two. Let

    a = max_j (w_j+w_(j+1)),
    p = 1+(n+1)a-2 sum(w).

Delete any adjacent pair of sum a at index j, recording its mark

    Q = j a + w_(j+1) - 2 sum(w[:j]).

Repeat until no such pair remains. A deletion keeps the bound a on
all adjacent sums, since the newly adjacent neighbors were respectively
bounded by the second and first entries of the erased pair. The modulus
p is unchanged. The resulting shorter word v and multiset U of marks
are independent of order. Disjoint deletions commute and preserve each
other's marks. Overlapping candidates form x,y,x, and either deletion
has the same result and mark. Induction gives independence.

Every mark belongs to [0,p-1]. For even j, pair the j preceding
entries to bound twice their sum by j a. For odd j first use
w_(j-1)<=w_(j+1), then pair the other j-1 entries. These prove Q>=0.
The reversed word's corresponding mark is p-1-Q, proving the upper
bound.

The data (v,a,U) determine w. To insert a pair (a-z,z) at position
j of a shorter word V, put P_j=sum(V[:j]) and use zero for either
missing neighbor. The allowed mark interval is

    j a-2P_j + V_(j-1) <= Q <= j a-2P_j + a-V_j.

Indeed z=Q-ja+2P_j must satisfy V_(j-1)<=z<=a-V_j. The intervals
cover [0,p-1] in increasing order and share consecutive endpoints.
The two insertions at a shared endpoint give the identical triple.
Deleting the leftmost largest pair at every stage produces marks in
nondecreasing order. After deletion at j there is no new candidate to
its left, since equality at the joined neighbors would already have
given a candidate at j-1. If the next pair starts at j its mark equals
the upper endpoint above. If it starts later its mark is at least
that endpoint by the same ordered intervals. Hence descending insertion
recovers w. The argument includes repeated marks.

## 3. What an idle passage does to the marks

Let delete(w)=(v,a,U). The key identities are

    D = l(v) a - 2 H(v),             0 < D < p,
    R = number of Q in U with Q < D, counting multiplicity,

    delete(S(w)) = (S(v), a, {Q-D mod p : Q in U}),
    l(w) = l(v)+2R,
    H(w) = H(v)+aR.                                        (1)

Here are details. During a deletion, D calculated on the current
word does not change. Check one pair in the split A || 0 || B of
w || 0. The pair immediately before and including the pivot zero
cannot have sum a. Its left entry would be a, next to a positive
even entry in A. All other cases follow.

* A pair inside A has the same sum in A'. Deleting it shortens l
  by two and removes mass a from H, leaving D unchanged. Its position
  after applying S increases by n-2r. Substituting in the mark formula
  gives Q-D+p. The prefix of A before the pair loses one unit for
  odd j and zero for even j. Together with the altered second entry
  this supplies the +1 in p.
* A pair inside B shifts left by 2r+1. Deleting it leaves l and H
  unchanged, and the new mark is Q-D.
* A pair beginning at the pivot must be (0,a). The following entry
  is zero, possibly the appended sentinel. The pair becomes the
  initial (a,0) of S(w). Its mark goes from D to zero. Deleting it
  leaves the same pivot index, with the sentinel allowed.

In each case deleting before or after S gives the identical shorter
word. Normalization is preserved, since for odd n a pivot is retained
or replaced by the following zero of the same parity. The sentinel
case with that replacement can only occur at even n. Adjacent sums
in S(w) remain bounded by a. Inside A' the adjustments cancel, and
any new junction is through zero. After deleting all pairs, S(v)
has no pair of sum a, by the strict bound in v. This also covers
empty and all-zero residuals.

The left part of v has at most r(v) pairs each of mass at most a,
so D>=a>0. For the other side,

    p-D = 1 + |B(v)| a - 2 sum(B(v)),

where B(v) is empty or ends in the sentinel zero. Pairing its entries
from the left proves p-D>=1. Since the old and new marks both lie
in [0,p-1], the formula Q-D+p characterizes precisely Q<D. This proves
all of (1).

## 4. Sum a whole lap

The all-zero word has one idle passage, one tick and moved mass zero.
Suppose the shorter word v has primitive idle period N, total length
P in ticks, and total H equal to J. In one such lap each of our marks
moves by minus

    D_total = aP - 2J

modulo p. Let L be the order of this translation on the multiset U.
Then the longer word requires exactly L shorter laps. A return must
restore v and the marks, and together they suffice by unique insertion.

For computation, the order on a single mark is
K=p/gcd(p,D_total). A subgroup preserving the multiset has order
dividing both K and |U|, since its cycles on the circle have equal
length. Test the divisors of gcd(K,|U|) in decreasing order by
translating the multiset by (K/divisor) D_total. The first success
gives L=K/divisor. There is no need to factor a binary-sized p.

Over all L laps the starting and ending sums of the marks agree.
Therefore the total wrap count is exactly R_total=|U| L D_total/p.
Summing (1), the three longer statistics are

    N' = L N,
    P' = L P + 2 R_total,
    J' = L J + a R_total.

Undo normalization by adding qt times the final idle count to the
tick period. Since drops and pickups balance, the pickup count is
half the difference between tick period and idle count.

There are at most q/2 deletion layers. All moduli are at most
1+(q+1)M. Each lift uses polynomially many integer operations on
polynomial-bit operands. For example, each length P counts a cycle
on at most 2(M+1)^q carrier states and J<=M P. This proves the
claimed bit bound. The [tests](test_frontier_carrier.py) check
the deletion identities and their inverse, all orbits through nine
boxes and mass six, and 121-digit occupancies.
