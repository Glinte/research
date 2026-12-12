# A height restriction computes the partner at the next width

For even n the packed period, the terminal count and the **far
reflection centre** can be evaluated by a recursion on even width.
The only nonlocal matching needed at width m+2 is a walk at width
m stopped at the first edge of sufficiently large height. It is
enough to know the smaller involutions, heights and durations.
In particular the far centre can be built two particles at a time
by following a chain of fixed edges in these smaller matchings.

The [algorithm](cut_time_threshold.py) proves no subexponential
bound on the number of visited vertices. Its purpose is to remove
the need for a full ordinary trajectory in the matching of
[the two-particle contraction](cut-time-pair-path.md#contraction-by-two-particles).

## The release graph

Let E_m consist of native post-U rows at even width m. A U moves
the last particle one site left, a D one site right. Write b(x)
for its zero-based position. From x follow ordinary D steps until
the next U. Write H(x) for the position just before that U and
sigma(x) for the row just after it. Thus d(x)=H(x)-b(x) counts
the initial D steps. Use K_m for the reflection preserving b.

For y in E_m let mu(y) be the source of the first ordinary D
back to level b(y)+1. The excursion including the U ending at
y has length 2L(y). Put

    Q_m y = K_m mu(y),         I_m = sigma^(-1) Q_m sigma.

When Q_m y=y, the ordinary midpoint u=A^(L(y)-1) y is K_m-fixed.
Call it the centre of the match. In the graph on E_m for width
m+2 the two edges are I_m and J_m. To apply J_m, take the first
m-2 particles, apply K_(m-2), and place both remaining particles
at b(x). Use the identity at m=2. These are precisely the motion
and crossing edges of the two-particle contraction, with I_m
duration

    d(x) + 2L(sigma x) + d(I_m x).

The extra two ticks of a J_m crossing give a convenient weight
per vertex

    W(x) = 1 + d(x) + L(sigma x).                              (1)

On the packed path in width m+2, summing W over the distinct
vertices gives half the period. Indeed every vertex pays a unit
for its J edge. For a nonfixed I edge the two combined payments
after this unit give its whole duration. A fixed edge contributes
half its duration. The terminal count is the sum of L(sigma x)
where H(x)=m-1 over those same vertices. The end correction
vanishes since the last particle just made two D steps and
could not have occupied the last site one step earlier.

## Columns over the smaller graph

For x in E_(m-2), m>=4, and b(x)<=r<=H(x)+1, put

    C(x,r) = pile(K A^(r-b(x)) x, r),

where pile(u,r) appends two particles at site r, and K acts at
the smaller width. If r<=H(x) the last site of the core is r.
If r=H(x)+1 it is r-2. These are valid native post-U rows because
the added double pile is at a right site or the unpaired head,
and r<=m-2. In general E_m consists exactly of pile(u,r) with
u native of width m-2 and r-b(u) even nonnegative, r<=m-2.

All these columns are disjoint. To decode y=pile(u,r) in E_m,
take the following steps.

1. With gap zero keep u. With gap two and u about to make a D,
   replace u by A u. Otherwise the row is outside the columns.
2. Follow ordinary U steps on the core up to the source w of the
   next D. Return x=K w.

In the first case reversing those U steps supplies a D run
from x of length at least r-b(x). In the second it has length
exactly r-b(x)-1 since the initial core D becomes a U. This
proves the inverse. From gap zero the last particle follows a
core U, or rises if the core proposes D. At gap two it falls
onto the core precisely if the core makes D, and at larger gaps
it rises. These local claims also follow by sweeping the final
double pile. Consequently the nontrivial ordinary matches L>1
are exactly the columns with b(x)<r.

## Restricted matching

Fix r and consider the x in E_(m-2) with b(x)<=r<=H(x)+1.
Define lambda_r by the following alternating walk.

1. Start with J_(m-2).
2. At the new vertex x' stop if H(x')>=r-1.
3. Otherwise take I_(m-2) and repeat from step 1.

The visited vertices have b<=r, since J preserves b and I
preserves H>=b. Reversing the walk gives the same instructions
and its endpoint x'=lambda_r(x) is well defined by finiteness
and invertibility. It is enough to walk up to the first fixed
edge, in which case x'=x. Conversely a walk back to its starting
point has a fixed middle edge, since the total edge count is odd.

The exact recursion is

    Q_m C(x,r) = C(lambda_r(x),r).                              (2)

To prove this, look at the width-m system at its last proper
even cut. At C(x,r) the upper particle descends r-b(x) steps to
the beginning of a J pair at the lower site b(x), with lower
projection Kx. In the top case r=H(x)+1 its first fall coincides
with the last lower advance and the remaining falls are joined.
In the other cases it is already joined. The two J steps raise
the upper particle twice. They reach the release with lower
state Jx. The next interval has upper profile

    D^d (UD)^(L-1) U^(2+d'),

where d,d' are the two initial-run lengths of its I edge and
L the lower excursion half length. This is the k=2 case of the
[native block rule](cut-time-native-blocks.md). Its maximum upper
site is H+2. The first rise to r+1 occurs on the initial ascent
as soon as H>=r-1. Otherwise the whole interval lies below that
level and must be skipped. This proves the claimed stopping rule.

On reversal by K_m the final ascent becomes the starting descent
from C(x',r). Indeed the reflection at the lower cut is A^2 K_m,
so the release with lower row x' becomes the beginning of a J
pair with lower projection Kx' in the reversed walk. The descent
back to that pair has r-b(x') steps. Reversing the decoding rule
therefore gives C(x',r). This includes r=b(x), where the upper
particle turns immediately and the matched I list is empty.

If the interior vertices of the walk, counted with multiplicity,
have weight sum S using (1) at the smaller width, then

    2L(C(x,r)) = 2r-b(x)-b(x')+2+S.                             (3)

The opening fall and r-b(x) further falls cost r-b(x)+1 ticks.
Each skipped I edge pays its duration plus the two crossing
ticks. Reversed from the closing rise the other end costs
r-b(x')+1. This gives (3), including when a crossing supplies
part or all of the final ascent. When x'=x, only half the
interior weight is needed, obtained by counting the interior
vertices once up to the fixed edge.

## Constructing the actual far centre

For width m+2 the following rules turn the fixed edge where the
walk stops into a K_(m+2)-fixed row. They also apply in the
recursive calls with all widths decreased by two.

* For fixed J_m at x reconstruct its release by adding one particle
  at each of b(x)+1 and b(x)+2. Take two inverse sweeps.
* For fixed I_m at x let H=H(x), L=L(sigma x), and take the
  centre u of that Q_m match. Add particles at H+1 and
  H+1+[L even]. Take one inverse sweep.

In fact the crossing reflection A^2 C_m with C_m=A^2 K_(m+2)
fixes the release in the first case. In the second the middle of
the ordinary arch is fixed by C_m. The two added particles are
together at H+1 after odd time L or split at H+1,H+2 after even
time L by the displayed upper profile. These are the specified
[centre transitions](cut-time-fixed-heights.md) in actual
particle coordinates. Inside (2) exactly the same rules recover
the narrower Q midpoint because it occurs at the middle of the
unique fixed edge of that walk, adjusted by the same reflection
shift. Outside the columns and for the immediate turns the Q
midpoint of a fixed Q edge is simply its input.

Starting at x=R_m the incoming J_m edge is fixed. Walk from it
using I_m first, stopping at the next fixed edge without imposing
a height restriction. Its centre is A^(p_(m+2)/2) R_(m+2) by
the [half-lap path](cut-time-pair-path.md). All other choices in
(2) and (3) reduce width or use ordinary monotone runs of length
at most m.

Run `python -m unittest test_cut_time_threshold`. The tests check
every column, matched arc, length and midpoint through width
twelve, and packed periods, visits and centres through width
thirty.
