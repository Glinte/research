# The individual particle moves form a median graph

Make an undirected graph on the Catalan states C_n using the
nontrivial [rank gates](facilitated-sweep.md) H_1,...,H_(n-1).
There is an exact shortest-path algorithm in polynomial time.
Two states differ by a set of binary coordinates indexed by
partitions in rectangles, and distance is the number of differing
coordinates. The coordinatewise majority of any three states is
again a state. Equivalently, the graph is a **median graph**. The
scheduled sweep follows a shortest path in this graph.

The coordinates are sparse at each state and very nonlocal. The
[closure theorem](median-closure.md) shows that even all pair
constraints on these coordinates cannot encode a proper invariant
set containing the canonical root. The measure here is the number
of individually chosen rank gates. A shortest path need not be a
segment of the prescribed sweep trajectory.

## 1. Coordinates

Number particles from one, keeping sites zero based. Write d_j=j-1-p_j
for the height before particle j in the Dyck word. The depth words
are exactly d_1=0, 0<=d_(j+1)<=d_j+1. For each rank 2<=j<=n and
each 1<=a<=d_j, include the label

    (j, w),    w_i = min(a,d_j,d_(j+1),...,d_i),    j<=i<=n.    (1)

Denote this set by E(d). Reading the largest a=w_j at each rank,
using zero if absent, recovers d. There are sum d_j<=n(n-1)/2
labels in any particular set.

At rank j, the possible w are all nonzero weakly decreasing lists
of length n-j+1 with entries in [0,j-1]. Indeed take the ramp
0,...,a ending at j, padding it on the left with zeros, and follow
it by the rest of w. Thus exactly binom(n,j-1)-1 coordinates occur
at this rank, for a total of 2^n-n-1. The [code](rank_geometry.py)
works only with the labels of its arguments.

In the depth word H_(j-1) changes just d_j between a-1 and a,
where a=d_(j-1)+1, provided d_(j+1)<=a and d_j is one of the
two choices. Set d_(n+1)=0 for this test. This changes exactly
the label of rank j starting at a. Earlier ranks have a running
minimum at most a-1 before they reach j. Later ranks do not read j.

## 2. Intersections and exact distance

For two label sets X and Y, one can delete the labels of X outside
Y by legal moves, taking decreasing a and then increasing j at
each a. To see this, consider the current word when about to delete
the label at (j,a). It still contains that label. A label with
larger starting value at the same rank would force this one, by
truncating its entries at a, so d_j=a.

If d_(j-1)>=a, the label at j-1 starting at a forces the one at
j by dropping its first entry. It too would have needed deletion
and would have been processed already. Thus d_(j-1)=a-1. If
d_(j+1)=a+1, the label there starting at a+1 forces the one at
j by the rise bound and by truncating the tail at a. Again that
label would have been deleted. This establishes all conditions
for the required gate.

This path stops at X intersect Y. Follow the reverse of the
corresponding descent from Y. Since every edge changes just one
label, this proves

    dist(x,y) = |E(x) symmetric difference E(y)|.                (2)

The implementation stores O(n^3) small integers and uses polynomial
work to construct the shortest path, of length at most n(n-1).
In a single ordinary sweep each rank is acted on at most once.
The changed labels are all different, so that path is shortest too.

As an immediate consequence, the minimum number of binary coordinates
in **any isometric hypercube embedding** is 2^n-n-1. Each label occurs
on some edge by descent to all ones. The edge endpoints' two strict
distance regions are exactly the two values of that label by (2).
Different labels give different bipartitions, since a witnessing edge
changes only one of them. Every hypercube embedding preserving distances
must realize all those bipartitions. This is a dimension bound, fully
compatible with the sparse encoding above.

## 3. Majority and projection

Let M contain precisely the labels present in at least two of three
states. At each rank there is at most one label for each a in M,
since any two majorities overlap. Also M contains all truncations of
every label it contains. Read d_j from its largest a as in section 1.
The rise bound holds since any two states witnessing a at rank j
also have depth at least a-1 at rank j-1 with **the same** truncated
label there. For a=1 the bound is automatic.

For each (j,w) in M, at every i>=j the two witnesses of (j,w)
share the rank-i label starting at w_i when w_i>0. Its shape is
the suffix of w from i on. Hence d_i>=w_i. At every strict drop
w_i<w_(i-1), both witnesses have depth exactly w_i there, forcing
d_i<=w_i since a larger rank-i label would need two votes. This
proves exactly the running minima (1), so E(d)=M. A majority is the
unique simultaneous point on shortest paths between all three pairs
by (2). The proof requires no recognition algorithm for general graphs.

For one useful projection, all ones has no labels and the root has
every constant shape at every rank. Thus the median of x and these
two endpoints keeps just the constant labels of x. Its depth word
is the suffix minimum at each position. The whole shortest-path
interval between the endpoints consists of nondecreasing depth words,
or equivalently occupancies positive up to a final run of zeros.
There are 2^(n-1) such states.

In fact the root trajectory and median operations alone generate
this whole interval using only the two initial ramps. Indexing the
depth word from j=1, projection of A^t R_n gives min(j-1,n-1-t),
and projection of I^t R_n gives max(0,j-1-t) for 0<=t<n. The
second claim uses the [inverse ramp](canonical-loop-markers.md),
whose particle t+1 has depth zero followed by a unit ramp.
Within the interval, taking median with the all-one or root endpoint
gives coordinatewise minimum or maximum. Every nondecreasing depth
word d is the maximum over i of

    j -> min(d_i, max(0,j-1-(i-1-d_i))).

These words lie below d by the rise and monotonicity conditions,
and attain d_i at j=i.

Run `python -m unittest test_rank_geometry`. Tests count labels and
check every gate through width nine, compare all pairs through width
six with independent graph searches, check every triple through
width five, and verify the interval formulas through width nine.
