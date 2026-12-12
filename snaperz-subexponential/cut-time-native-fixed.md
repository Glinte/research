# Exact reflection counts in each alternating sector

The [ordinary fixed-point recursion](reflection-fixed-points.md)
can be restricted to each native sector using two counts per size.
This gives a polynomial-time census of reversible native cycles,
exact ranks and unranking. It also counts the possible fixed
crossings of the [two-involution path](cut-time-pair-path.md) at
the first even cut. Selecting the canonical endpoints is a
separate problem.

Use the ordinary sweep A, particle retiming D and S_0 for aligned
good pairs, S_1 for staggered pairs. At width 2q>0 put

    B_s(q) = number of AD-fixed rows in S_s,        B_s(0)=1.

D exchanges the sectors by the [shared reflection check](cut-time-pair-path.md#physical-boundaries).
Thus an even p gives no native fixed points for A^p D. If p=2h+1,
conjugate AD by A^h and use B_(s xor (h mod 2))(q). In particular
K_(2q) has p=1-2q.

Every native cycle preserved by D has exactly two AD-fixed
rows. Indeed AD acts on the even cycle as time reversal about an
even phase offset since it preserves sectors. The congruence
2t=offset modulo the cycle length has two solutions. Thus

    reversible native cycles = (B_0(q)+B_1(q))/2.

The two counts are always equal modulo two. For q=1 through 6
they are 1,1,2,9,27,90 and 1,1,4,11,35,120 respectively.

## Parked forests

Write W_s(d,q) for the corresponding AD-fixed **parked** words of
width 2q+d, mass 2q, with the sector alignment s. An unpaired
initial site in staggered alignment has even occupancy, possibly
zero, and an unpaired final site is zero. Split at strict deficits
as in [the release algorithm](cut-time-releases.md). Each factor
has even mass. The first is a native Catalan word possibly empty,
and after its separator the sector alignment toggles. If it has
mass 2i, the remaining forest must be fixed by A^(2i+1) D by
[retiming a forest](reflection-fixed-points.md#1-two-reflections-and-a-parked-forest).
Conjugating back by A^i gives exactly

    W_s(0,q) = B_s(q),
    W_s(d,q) = sum_(i=0..q) B_s(i) W_(s xor 1 xor (i mod 2))(d-1,q-i).

## Removing the head

Let H=A^(-1) D. A maps H-fixed rows to AD-fixed rows and switches
sectors. To construct an H-fixed x, remove one head unit and call
the result y. By creation, x is H-fixed exactly when D y=y.
Its parked suffix bounds survive removal.

Write L(z)=A(z+e_0). The [matched injection peel](reflection-fixed-points.md)
on a positive D-fixed head a, at width at least two, gives

    y = (a) || L^(a-1)(0 || w),           A D w=w.                 (1)

For clarity, the initial positive run has length a. At a>1 one
can decrease the head and undo one injection on the tail. This
preserves D-fixedness because adding a head unit commutes with
injection on a positive head and D interchanges those operations.
Repeat to (1,0,w), which D takes to (1,0,A D w). The converse
and uniqueness follow by reversing the operations.

On parked words, injection alternates the following two classes
when the added mass fits.

* X has aligned pairs.
* Y has an odd positive head followed by an X word.

For a positive head b, L(b,z)=(b,L z), giving the two transitions
by induction when the first two cells are positive. More generally
this formula sends Y to positive X by the X-to-Y transition on
the tail. If X starts (0,b) with b even, its image is
(1+b,0) followed by the sweep of the remaining aligned word,
which has staggered alignment. This is Y. The inverses use the
same test on the second cell of Y. If zero, restore (0,b) and
undo the remaining sweep. If positive, retain the first cell and
undo one tail injection. A positive X is inverted by that last
rule. At width one the starting zero maps to one. All proper suffix
bounds are preserved by adding to the head and sweeping, and undoing
an injection also preserves parking.

Suppose first a=y_0>0. To form x add the head unit in (1). For odd
a the new head is even and the tail must be X. For even a the new
head is odd and the tail must be Y. The injection rule makes both
conditions equivalent to staggered w. It has width 2q-2, mass
2(q-a) and deficit 2a-2.

If y_0=0 then x starts with one, and y[1:] is D-fixed and belongs
to Y. Apply (1) to that suffix, now with odd a. The tail after a
must be X, again requiring staggered w. Its width is 2q-3, mass
2(q-a) and deficit 2a-3, forcing a>=3. For q=1 the suffix is
the single one and x=11. Conversely each displayed construction
is parked at all intermediate steps, yields the required sector
and ends at total mass equal to width.

Switch sectors once more to count AD-fixed points. All sums stop
at a=q.

    B_0(q) = sum_(odd a>=1) W_1(2a-2,q-a),
    B_1(q) = sum_(even a>=2) W_1(2a-2,q-a)
             + [q=1] + sum_(odd a>=3) W_1(2a-3,q-a).             (2)

The tables through width n take O(n^3) arithmetic operations on
O(n)-bit integers. Increase q first and d second. [The code](cut_time_native_fixed.py)
orders the branches in (2), and splits a forest index by quotient
and remainder after selecting the first factor size. Ranking reverses
these choices. Counts for an arbitrary signed phase take only
its residue modulo four. Constructing or ranking a row pays for
the actual conjugating sweeps.

## Fixed crossings at rank two

At width 2q>=4, use [formula (1) for the crossing](cut-time-pair-path.md#two-involutions)
with m=2. The left core is empty and r=0. The swapped integers
must both be 2j. The remaining even-entry code c has width 2q-2
and mass 2(q-2-2j). Its triangle is staggered, parked and fixed
by AD. Thus the exact number of fixed crossings is

    sum_(0<=2j<=q-2) W_1(2+4j,q-2-2j).

Run `python -m unittest test_cut_time_native_fixed`. Tests include
the complete fixed sets of AD, H and K through width twelve,
the native cycle counts and first-cut crossings there, and
rank round trips at width 128.
