# Eliminating two ranks by a parity test in every width

For n=m+2 with m>=1, the packed-root period is computable by an
alternating path on **ordinary Catalan rows of width m**. The first
matching is K, the contact reflection. The second uses the
[one-particle graph](peak-gap-graph.md) in width m, with a modified
threshold at which an arc of **even duration** permits continuation.
The weights of all skipped levels combine exactly. This also supplies
terminal counts and the row at floor(period/2).

The calculation applies to odd n. In the native even sectors only one
of its two cases is needed, recovering the
[pair contraction](cut-time-pair-path.md). The number of addressed
lower vertices still needs a bound.

## Lower data

Use b,H,d=H-b,S,I,J and the weight W from the one-particle graph on
R_m. Write ell_x for the F or U arc following the d(x) advances, so
W(x)=2d(x)+ell_x+1 and V(x)=ell_x [H(x)=m-1]. The two ends of I have
the same H and ell. Use K on all Catalan rows, and A for a sweep.

The new stopping set at level r is

    D_r = {x : b(x)<=r,   H(x)>r or (H(x)=r and ell_x odd)}.

Pair x with y in D_r by alternating J,I, starting with J and stopping
at the first vertex in D_r after a J step. As before a fixed edge
implies y=x and permits stopping there. The lower charges T,U are
the sums of W,V on the interiors of this walk. For an early stop at
a fixed edge take each interior vertex just once, including a fixed
I vertex once. U is even since an internal I edge with nonzero V
must have r=m-1 and even ell.

An endpoint in D_r is encoded by a width-m Catalan row c(x,r).
Assign it two numbers a and v using z=Ix.

| Condition | c(x,r) | a | v |
|---|---|---|---|
| r<H(x) | A^(r+1-b(x)) x | 2(r-b(x))+3 | 2(r-b(x))+2 |
| r=H(x) | Jz | 2d(x)+3+2(d(z)+ell_x) | 2d(x)+ell_x+1 |

These labels are all distinct. The first line covers the post-D
rows exactly, by tracing back the D run. The second covers exactly
the rows Jz with ell_z odd. Thus the remaining rows are precisely
Jx with ell_x even.

## The second matching and the answer

Use the following links and charges. A nonfixed link charges the
whole pair once. A fixed link charges one side.

* For a level pair join c(x,r) to c(y,r). Add T and the endpoint
  numbers a. If r=m-1, also count the endpoint numbers v plus
  T-U/2 as terminal visits. Otherwise count none. Include each
  distinct endpoint once.
* In the remaining case join Jx to Jz with z=Ix. Add W(t)+1 for
  each distinct t in {x,z}, with V(t)/2 visits apiece.

Begin at the packed width-m row, a fixed K. Take the second matching
first and alternate with K. Stop at the next fixed link of either
kind. K has zero cost. The total is p_n and the visit count V_n gives
(1+(V_n mod 2))p_n-n+1 physical pulses.

## Why the weights collapse

In the width-(m+1) graph change coordinates by the ordinary return
S, so motion I becomes Q and crossing J becomes P=S J S^(-1).
An upper Q vertex is a column C(x,r) for b(x)<=r<=H(x), or a free
row. The free components never meeting a column are disjoint from
the packed path. Suppress the free lists by the
[two-port rule](peak-gap-ports.md). Here is a description of the
remaining connections that keeps the orientations explicit.

* Label each column by (x,r). Its Q edge is the old lower walk
  stopping at H>=r, paired at the same level.
* Label each original tied crossing vertex by a Catalan row u by
  writing the vertex as pile(Ku,b(u)). Its J edge is K on u.
* Below the top, C(x,r) for r<H(x) meets precisely the crossing
  with label A^(r+1-b(x)) x. This is because its original coordinate
  S^(-1) C(x,r) equals C(x,r+1).
* At a top h=H(x) there are two ends, the column (x,h) and the
  crossing with label Jx. These are ports 1 and 0 of x respectively.
  The port rule joins them to the ends at z=Ix, **opposite** types
  for odd ell_x and **equal** types for even ell_x. At ell_x=1
  there are no intervening free rows. Here S applied to C(Jx,b(x))
  is C(z,h) directly, since the free lower stay after the advances
  makes the newly added particle fall.

This proves the link structure. Passing an even pair of tops
continues the old walk across just this I edge and then another
J. Hence the new stop is exactly D_r. On the other side the even
arc connects its two base crossings directly. The graph of all
links on lower Catalan rows has removed only vertices bounded by
these contacts in the packed component. The initial fixed crossing
at u packed is the packed width-(m+1) vertex of the old graph.
The direction from this vertex is its old motion first.

For the accounting, a column (x,r) contributes 1+ell' with ell'
the upper arc length from equation (4) of the one-particle graph.
Account separately for the 2d term at every original upper vertex
that has advances. These are exactly the base crossings with label
Jx, with charge 2(1+d(x)), even if the free list is empty. Each free
row in the new coordinates contributes 2 beyond those base charges.

On a single old level pair the two column costs therefore sum to

    2(r-b(x))+3 + 2(r-b(y))+3 + T_old,

and for r=m-1 the two corresponding visits have 2 in place of each
3. Use a single end in a fixed pair with the early-stop convention.
There is no terminal charge at a lower r. When an even top arc is
passed, its port-1 chain adds 2ell_x-4 and ell_x-2 terminal visits
at the terminal level. Including the two newly interior ends gives

    (2d(x)+3) + (2d(z)+3) + 2ell_x-4 = W(x)+W(z),
    (2d(x)+2) + (2d(z)+2) + ell_x-2 = W(x)+W(z)-(V(x)+V(z))/2

where the second line uses H(x)=m-1. Thus the accumulated charges
are exactly T and T-U/2 as claimed. At a fixed link, halve the
corresponding two-ended calculation. For odd ell_x the chain to
the base Jz adds 2ell_x-2 beyond the base charge 2(1+d(z)), and
ell_x-1 visits at the terminal level. This gives the second line
in the endpoint table. Finally an even port-0 chain adds 2ell_x,
and ell_x visits at that level, in addition to the base charges
at x and z. These are the stated W+1 and V/2 per end.

## Fixed links and cost

The [implementation](peak_gap_two_ranks.py) reuses the ordinary
restricted walks, traversing each passed even I with its charges.
This keeps the middle fixed edge available. At a fixed K row u the
centre is the inverse sweep of L(pile(u,b(u))). A fixed link at an
even top or base uses the fixed-chain rule with index 1 or 0
respectively. A fixed edge internal to an old level pair uses the
middle Q arc of that pair, whose left midpoint is the old lower
walk's centre. The one-particle centre formula therefore applies
directly. The omitted segments on each side of the middle agree
in length by reflection.

On the even packed path all original tied crossing vertices retain
a native lower x on the even-arc side. Indeed the orbit in the
larger width is native and these crossings are exactly the middle
of two consecutive suppressions at the last proper even cut.
Equivalently start at native x packed and use the even port-0
case. The lower I is the native motion, hence its partner z is
native with even ell. The next x is J K J z=P_stop² K z, with
P_stop the stopped sweep, since both suppressed steps are forced.
This is the native pair crossing, again a native vertex. In odd
width the initial lower arc has length one since A O_m ends in
one for odd m. Thus at least the first link is a level pair.

With B links and D total calls to the edge or chain procedures
at all lower levels, the cost including table construction is
(B+D) poly(n). This algorithm uses the parity test at the top
width and the existing recursive graph below it. A further
reduction would need to handle restricted walks as well.

Run `python -m unittest peak_gap_two_ranks_test` to check the
endpoint partition and every complete link through m=8, and
packed periods, visits and centres through n=30. For example width
29 uses 252 links, 172 of the level kind with 68 lower even arcs
passed at equality. Its period is 11279 with 7636 terminal visits.
