# Subset chains and the trees traced by individual gates

At each rank of a [sortable permutation](sortable-sweep.md) keep the
**set** of values already seen. These sets lie on a graded lattice.
The ordinary sweep is promotion of a maximal chain. At each rank
the set walks on a tree. The allowed pairs of sets at **consecutive
ranks** also form a tree, now bipartite.

On any cycle, the number of visits to each individual subset
determines the number of visits to every such pair, even partway
through a sweep. Every move of one rank is a traversal of one of
the [median coordinates](rank-geometry.md). For an erodible cycle
there is an exact count of the different moves with either orientation
identified. It is the number of visited subsets minus n+1.

[Implementation](subset_promotion.py) · [Tests](test_subset_promotion.py)

The [Boolean trade](subset-trade.md) gives shorter subsets of the
packed lap with all the directed moves and the correct balances.

## Promotion

Use values 1 through n and write [i] for the first i values. The code
uses bit zero for value one. For each proper subset S put

    u = min([n] minus S),     v = min {b in S : b > u},

using n+1 for a missing v. The covers from S add one value in
[u,v). This is the 231 version of the construction of
[Simion and Schmidt, section 6](https://www.academia.edu/104332450/Restricted_Permutations).
Indeed, the greatest value n can enter only at an initial interval,
so two copies of the smaller diagram are linked along just the
initial-interval chain. Reversing the order of the chain and replacing
each set by its complement gives their 132 version. The arguments
below use only the explicit covers.

The order of additions on a full chain avoids 231. A violation
would put an earlier value below the current addition but above a
value still missing. This is precisely an addition beyond v.
Conversely each failure of the rule makes such a pattern.
The intermediate vertices are the prefix sets S_i of the permutation.
Every subset occurs, for example by first adding its elements in
decreasing order and then always filling the first hole.

Given two consecutive additions a,b in either order, put
l=min(a,b), h=max(a,b). Write X for the set before the additions.
Both orders are allowed exactly when

    X intersect [h−1] = [l−1].

In fact adding h first requires avoiding any selected value between
the first hole and h. Adding l first would block h unless l fills
the first hole. These conditions suffice. Thus rank-two intervals
have either one or two middle elements. Promotion as in
[Stanley, section 6](https://math.mit.edu/~rstan/papers/evac.pdf#page=17)
changes to the other middle element whenever possible, visiting
ranks 1 through n−1 in order. This is exactly the adjacent-swap scan
on avoiders. The packed chain adds values in decreasing order.
Visiting [n−1] at rank n−1 counts a terminal visit. Visiting
{2,...,n} there identifies the packed root, since an ascent before
a last 1 would give a 231.

## One tree per rank

Each noninitial subset Y of size i has one diamond

    X = Y minus {v},   P = X union {u},   Z = Y union {u},
    X < P < Z,        X < Y < Z,

using the u,v of Y. Every diamond occurs this way once. At rank i
take the edge from Y to its parent P. With r=u−1, the parent
increases the length of the initial interval by **exactly one**,
since r+2 is now absent. This includes v=r+2. The result is a tree
rooted at [i] with depth i−r. A gate crosses one edge or stays.

Here is the correspondence with the [profile trees](carry-return-profiles.md)
when all ranks are sampled. In the Dyck stack, just before opening
i+1, the pending closing values are the elements of Y outside [r].
List them as b_1 > ... > b_d. When b_g closes, exactly g−1 openings
are still pending below it, so b_g+g−1 openings have occurred. Hence
the running minimum of the opening depths from i+1 through j is

    number of g such that b_g+g−1 >= j.

This recovers b_g from the last j at which the minimum is at least g.
Moving to the parent deletes just the smallest b_g, clipping all
minima at d−1. Thus the ancestors other than [i], including Y when
noninitial, are exactly the median labels present at this rank.
Only the crossed label changes in a move. This describes single
particle gates. A [terminal atom](terminal-atoms.md) describes a
different, longer move.

## One more tree between consecutive ranks

Join each allowed cover from rank i to rank i+1. There is one edge
adding the first hole from every lower vertex, and one other edge
ending at each noninitial upper vertex. Indeed the only possible
addition that leaves a smaller hole is the first blocker v of the
resulting set. The edge count is one less than the number of vertices.

This graph is connected. Each parent edge at rank i has a common
upper neighbor Z, and each parent edge at rank i+1 has a common
lower neighbor X. Thus the graph is a tree. The same holds for
the subgraph on the vertices visited in any one orbit, as follows.

Let a full lap visit m_i different vertices at rank i. The walk
there crosses its m_i−1 used edges equally often in both directions,
since deleting any one edge separates the tree. At gate i, either
direction across the edge has **the same two outside sets** X,Z.
Consequently the histogram of adjacent-rank pairs does not change
when applying this gate to the lap, including the preceding gates
of the sweep. Only the two incident rank pairs can change and the
two directions cancel exactly. This proves the assertion at every
intermediate stage. In particular all used parent edges on either
side have their common neighbors in the visited graph, which is
therefore connected. A connected subgraph of a tree contains every
edge between its vertices.

Writing M for the sum of m_i−1, the lap uses M different undirected
diamonds, n+1+M vertices, and n+2M covers. On an erodible lap the
[contact test](periodic-contact-transfer.md) says [i] is visited at
every rank, since depth zero at opening i+1 means exactly that the
prefix is balanced. Thus every visited noninitial subset names a
crossed diamond in this case.

## Exact integral coordinates of the cover counts

The edge counts on a bipartite tree are determined by their vertex
totals. Subtract the count at a leaf from its neighbor and remove
the leaf. Equivalently, start with p copies of the straight chain
of initial intervals. For each noninitial Y let w(Y) be the number
of visits in the entire subtree rooted at Y. Add w(Y) times

    (X,Y) + (Y,Z) − (X,P) − (P,Z).

Indeed this transfers w(Y) visits from P to Y in the vertex
totals, changing no other rank. The subtree sums telescope to
the required distribution, so the cover counts agree by uniqueness.
This works for any multiset of maximal chains. The extra assertion
on a lap is invariance of all these counts at every individual gate.

More generally, on any multiset for which each individual subset
has equal input and output totals after one full scan, each gate
is already balanced in its two directions **in each diamond**.
Only that gate can change its middle vertex. The tree argument
applies to the multiset by summing changes on one side of each
tree edge. Conversely those diamond balances imply all the vertex
balances. No independence of adjacent choices is used here.

## The support leaves extra possibilities

At width 16 the packed lap visits 398 subsets and crosses 381
different diamonds. There are 333,798 full paths using those subsets.
Even requiring the entire orbit to use them leaves an extra cycle.
Starting at the permutation

    2 1 4 3 6 5 8 7 16 15 10 9 14 13 12 11

gives period 34 and all its vertices, covers and crossed diamonds
occur on the packed lap. This example misses a balanced prefix and
can be removed by requiring erodibility. The tests verify each
inclusion, all tree counts and the expansion on every cycle
through width nine. They use literal sweeps.
