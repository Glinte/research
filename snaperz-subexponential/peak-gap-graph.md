# A one-particle reflection graph in arbitrary width

At width n=m+1, the [last release cut](peak-gap-release.md) gives
a weighted product JI of two involutions on width-m words. Its
packed path gives the period, physical terminal count and the
state at floor(period/2), including **odd widths and odd periods**.
The I edges use the same graph one width smaller, stopped at the
first sufficiently high vertex. This is the one-particle analogue
of the [even threshold matching](cut-time-threshold.md).

## Vertices and edges

Use A for an ordinary sweep and K for its
[contact reflection](reflection-bridge.md), with K A = A^(-1) K.
Let b(y) be the site of the last particle. K preserves b. A lift
L(y) appends one particle one site past b, adding one cell of
width. Write pile(u,r) for adding the last particle at r, leaving
all existing positions unchanged.

The vertex set R_m consists of Catalan rows whose final gap differs
from one. This includes the unique singleton in R_1. These are
precisely the rows after a fall U or a free stay F of the last
particle, since a D ends in gap one. They index all releases in
width m+1 by L. There are Catalan(m)-Catalan(m-1) vertices at
m>=2, since the nonvertices are precisely the one-particle lifts
from width m-1.

For x in R_m, take the initial d(x) consecutive D steps to the
peak H(x)=b(x)+d(x), then one F or U to the next vertex Sx. Thus
S is an ordinary first-return permutation. From the step entering
y=Sx define its **arc** to be the single F or the primitive U ... D
returning to that peak. Write ell(y) for its length and mu(y) for
the source of its final step. Define

    Q y = K mu(y),         I = S^(-1) Q S,
    J pile(u,r) = pile(K u,r),          J(1)=(1).               (1)

Q reverses the arc because K preserves the last site and reverses
the sweep. It is an involution preserving the arc length and peak,
and I is one as well. J is an involution since K preserves b.
Use ell_x=ell(Sx).

The release return from L(x) is L(J I x), taking

    d(x) + ell_x + d(I x) + 1          sweeps,
    ell_x [H(x)=m-1]                   terminal visits.         (2)

To see this, L(x) advances for d(x) ticks with the isolated D run,
then for the arc. On the final step of the arc its extra particle
joins at H(x). On the lower row the arriving arc ends at
A mu(Sx) = K A^(-1) S I x = K A^(d(I x)) I x.
The d(I x) initial advances on the
other end therefore reverse to that many joined falls. Now the
lower row is K I x and its next step would be F or D. The last
step removes the shared particle. It sends the lower state to
P K I x with P the stopped sweep. This is J I x, as follows also
from the shared-particle reversal.

Indeed A K_m is the [reflection at rank m-1](peak-gap-reflect.md).
On lower positions it acts by K_(m-1). It swaps final gaps zero
and one while fixing each larger gap, by the two-particle rule on
the right. Hence P K_m x=Jx on R_m. For post-F vertices this gives
Qy=A K_m y=Jy. The case m=1 in (2) is direct.

## Packed count

Alternating edges on a finite set with a fixed edge in the component
trace a path. The endpoint edges are fixed, including the case of
one vertex fixed by both involutions. The permutation JI traverses
every vertex of this path once per lap. Start at the packed width-m
row R, with JR=R and L(R) one step out of the width-(m+1) root.
Follow I first and stop at the next fixed edge. On the list of
distinct vertices sum

    W(x) = 2d(x) + ell_x + 1,         V(x) = ell_x [H(x)=m-1].    (3)

These are the primitive period and terminal visit count respectively
by (2), since I permutes the list. Equivalently a moving I edge
charges twice the two numbers in (2), a fixed I edge once, and J
charges nothing. The physical pulses are
(1+(sum V mod 2)) sum W - n + 1 for n>=2. In particular at a fixed
far J edge both sums are even. At a fixed far I edge the period is
odd exactly for even ell_x, and the visit count is odd exactly for
odd ell_x and H(x)=m-1.

## Recursive matching

Only Q on post-U vertices needs a long computation. At width m>=2
these are in bijection with

    C(x,r) = pile(K A^(r-b(x)) x,r),       x in R_(m-1),
    b(x) <= r <= H(x).

Indeed each width-(m-1) row has a unique representation by its
preceding vertex and the number of D steps since then, including
zero steps. Apply it to K on the first m-1 particles of the post-U
row. The last is tied to them. To decode directly, run those m-1
particles alone through their initial U steps and reflect by K.

At level r pair lower vertices with b<=r<=H by this restricted
walk, starting at x.

1. Cross J.
2. At the new vertex stop if H>=r.
3. Otherwise take I and repeat from step 1.

Since J preserves b and I preserves H, this path stays on vertices
with b<=r. Its edges are reversible. It reaches a stopping vertex
x' because the initial I connection is removed at x and the graph
is finite. If it crosses a fixed edge, it retraces the path to x.
Conversely any return to x has a middle fixed edge, since the walk
takes an odd number of edges. Thus one may stop at the first fixed
edge with x'=x. Write T for the sum of W on the **interior**
vertices of the full walk, with multiplicity, divided by two. With
an early stop at a fixed edge, count the interior vertices just once
up to that fixed edge.

Then the exact recursion is

    Q C(x,r) = C(x',r),
    ell(C(x,r)) = 2r-b(x)-b(x')+2+T.                           (4)

For the proof start after the opening U. Rank m makes r-b(x)
further U steps. The first m-1 particles are now Kx and the next
step is the crossing to L(Jx). On a lower release interval starting
at L(z), the final particle rises d(z) steps, stays for ell_z-1,
falls 1+d(Iz) steps and rises once on the final crossing. The peak
before that last crossing is H(z)+1. Thus the first level r+1 on
the ascent is reached precisely by the stopping condition H>=r,
including when the arrival crossing itself reaches it.

On the final ascent, r-b(x') steps from L(x') reach r+1, possibly
zero such steps. The row there is L(A^(r-b(x')) x'). If this row
is v, then the reflected source of its last D is K A^(-1) v =
A K v = C(x',r) by the final-gap swap. The skipped lower intervals
each pay half the sum of W at their two endpoints by (2). The
opening U, extra falls, first crossing and last ascent cost the
other terms in (4).

## Actual centres

For a fixed Q arc of length ell use its left midpoint, the state
at time floor(ell/2) measured from the source of the opening step.
For a fixed F this is simply the inverse sweep of its vertex.
For a fixed U arc (4) reaches a fixed lower edge. Use that edge's
centre given by the following rule. Use the same rule for the far
endpoint of the packed path.

* At a fixed J on x take the inverse sweep of L(x).
* At a fixed I on x let u be the left midpoint of its fixed Q arc,
  and let v=pile(u,H(x)+1). Take v for odd ell_x and the inverse
  sweep of v for even ell_x.

To check the time convention, measure the middle of a J crossing
at its **source**. A motion from L(x) over an I edge up to the
source of the next J has duration D=d(x)+ell_x+d(Ix). The sources
of the two J crossings bracketing the motion have distance D+1.
At fixed I the left midpoint between the sources is therefore at
offset floor((D-1)/2) from L(x), which gives the formula since
the extra particle is at H(x)+1 during the arc. In (4) a fixed
match has equal extra falls and final advances. Its left midpoint
is precisely the centre of the middle fixed edge by the same
source convention. In the packed path the initial fixed J source
is the root itself, giving the requested floor(period/2) phase.

The [algorithm](peak_gap_graph.py) uses polynomial work per edge,
with all smaller matching walks charged and arc answers cached.
Directed paths of zero lower skips and immediate fixed edges are
included. No uniform subexponential bound on the number of edges
has been proved. Run `python -m unittest peak_gap_graph_test` for
all columns, arcs and release permutations through the respective
lower widths 8, 9 and 8, and packed periods, visits and centres
through width thirty.
