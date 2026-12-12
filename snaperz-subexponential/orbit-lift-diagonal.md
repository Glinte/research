# One position rule for both eroders and all even root clocks

Write F_k for the [Fuss position sweep](fuss-sweep.md) on weakly
increasing positions w_j<=kj, indexed from zero. On these words
consider the following rule, making the empty word fixed.

    if w_last equals its upper bound, drop that entry
    otherwise take one F_k step

**Theorem.** This rule is conjugate to the ordinary eroder G at k=1
and to two eroding sweeps G^2 on the staggered even sector at k=2.
The corresponding *closed* maps A and A^2 are conjugate to F_k by
the very same coordinates. A removal step needs no position updates.

The [algorithm](orbit_lift_diagonal.py) uses a single full-width
F_2 orbit starting at (0,1,...,m-1) to obtain the root erasure
times at **all** widths 2,4,...,2m. Given a horizon t it uses O(mt+m)
small-integer operations, stores O(m) such integers, and recovers
every H(R_(2j))<=2(j+t) exactly. No terminal return query on shorter
words is required. The horizon can be large. This supplies neither
a subexponential upper bound nor the missing part of the period
beyond a root erasure.

## 1. Duplicating positions

Let D(w) list each position w_j twice. Let E(w) instead list the pair

    w_j, w_j+[w_(j+1)>w_j]

with the last indicator always one. Two identities on all 2-Dyck
words give a direct alternative proof of the even reduction.

    F_1 D(w) = E(w),        F_1 E(w) = D(F_2 w).           (1)

For the first identity consider a maximal run of copies of one
value in D(w). Its first position remains at that value. A preceding
gap of one copies the preceding output, which equals that value
since the last element of the preceding run advanced by one.
A larger gap preserves the input and the first rank is fixed.
Every intermediate element copies, and the final one advances.

For the second identity consider the first element of pair j>0.
An old gap d=w_j-w_(j-1) becomes d-[d>0]. Thus the F_1 cases of
keeping, copying at equality, or testing the next tie below the
threshold are exactly the F_2 cases for w_j. The second element
always copies. Its gap is one, or it is zero with the next
position equal. This proves (1).

## 2. The triangle and its image

Let B be the decreasing gate scan, which acts by F_1 on positions.
Use the [triangle C_n](round46.md) that takes B on the first
2,3,...,n-1 cells in this order. The established
[triangle identities](reflection-bridge.md) give

    C_n = U_n^(-1) A_n^(n-1),        C_n A_n=B_n C_n,      (2)

where U_n takes ordinary sweeps on the last 2,3,...,n cells. In
particular C_n preserves the last coordinate. Write P for conversion
from occupancies to positions.

At n=2m the staggered sector is taken by P C_n bijectively to the
words D(w). To see the doubling directly, let x be staggered and
y=A^(n-1) x, which is aligned. At index j, the prefix mass through
j in U^(-1)y equals that in I^(j+1)y, where I=A^(-1). Indeed the
first j+1 inverse sweeps in the inverse triangle use suffixes
starting at 0,1,...,j. Omitting the earlier gates on the left at
each step does not affect the later suffixes in the decreasing
scan. Subsequent triangle rows leave this cut unchanged. For the
final cut use total mass.

Consequently the jth occupancy in U^(-1)y is a-f, with a the jth
occupancy in I^j y and f the outgoing
[inverse flux](ring-predecessors.md) at j on that state. At a
nonfinal j this is the first site of a good pair. If positive, a
is odd with positive right neighbor, and f=-1. Otherwise a=f=0.
The final site is zero at its sampling time. Thus every output
occupancy is even. Conversely the staggered sector and the words
D(w) have the same size by the [paired count](paired-layers.md),
proving surjectivity. By (1) and (2) the aligned sector maps onto
the words E(w).

For k=2 define Y_2(x) by P C x=D(Y_2(x)) on staggered words.
For k=1 define Y_1(x)=P C A x on all Catalan words. By (1) and
(2) these are explicit conjugacies for A^2 and A respectively.
For staggered x one has Y_1(x)=E(Y_2(x)).

## 3. Erasing without a position update

A terminal coordinate of A x equal to one is precisely a final
maximal position in Y_1(x), by terminal preservation under C.
If A x=y||1 then

    C_n(y||1) = B_(n-1) C_(n-1)(y) || 1.

This follows just by separating the last row of the triangle.
Thus Y_1(G x) drops the final position, with nothing else changed.
When there is no deletion conjugacy gives F_1 instead.

Now take staggered x with Y_2(x)=w. The ordinary code is E(w),
whose last position is maximal exactly when w_last=2m-2. In this
case the last pair consists of the positions 2m-2 and 2m-1. Two
successive removals leave E(w without its last entry), since
w_(m-2)<=2m-4 if there is another pair. Otherwise there are two
F_1 steps because D(F_2 w) has no maximal final position. This
proves the theorem and gives the paired deletion event and its
clock as in [paired erasure](paired-erasure-clocks.md).

## 4. One orbit, many markers

Run F_k at the full starting width. Maintain a marker j initially
equal to that width. At each full-width time remove all consecutive
maximal final positions of the current prefix, including at time
zero. Then take the next full-width step.

This works because the first excluded rank j, whenever there is
one, is at position kj immediately after removal. If the preceding
rank is short of its bound, the gap exceeds k. The excluded rank
therefore stays put and the retained rank sees no tie. The full
and retained steps agree. The argument repeats even when older
excluded positions later change. In particular a finite word
erodes exactly when every rank visits its upper bound in the
closed orbit. For an erodible input of physical width n, if the
marker first empties at full-width time t then H=n+kt. In
chronological order the ith individual deletion at full-width
time s occurs at ordinary time ks+i, numbering deletions from one.

For an even root Y_2(R_(2m))=(0,1,...,m-1), since the
[root triangle](round46.md) gives m twos followed by m zeros.
Start one orbit from these positions. At time t, every rank i>=t
is at i+t by induction. At the next step all i>=t+1 have gap one
and no tie. This is true on every shorter root word as well.
Hence the first j ranks agree with the corresponding width-j
orbit through t=j-1, when rank j-1 first reaches 2(j-1).
From this first removal onward the preceding marker proof applies.

Use one marker per starting width j. For every position row,
a left-to-right scan gives the result of removing trailing maximal
ranks at every prefix length in O(m) work. Apply that lookup to
all markers. The lookup is nondecreasing in the prefix length,
so the largest marker empties last. This proves the claimed work
and space bounds for the whole table.

Run `python -m unittest test_orbit_lift_diagonal`. Tests check
(1) through seven paired ranks, both conjugacies on all Catalan
inputs through width nine, the deletion clocks against literal
erasure, and the simultaneous table against separate orbits and
independent ordinary erasure through width 64.
