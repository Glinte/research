# One integer register compresses the wall matching

The [wall stacks](wall-stacks.md) can be contracted by one division,
at *any mass and wall*. A wider period is a sum of narrower run
durations with varying mass. The outer path uses a register t ranging
from zero through M-B_i at a narrower address i. Throughout all
recursive searches needed by that path, only t=0,1 are required.
The method is exact and supports jumping long lists, though there
is still no uniform bound on the number of addresses reached.

## External and internal edges

Use M for the mass, h for the narrower wall, Q for the positive
reflection, W for the zero reflection and D for the duration
including departure and return. Keep only the old addresses at h,
i.e. those with d=M-B_i >= 1. Put T=d+g_i. For each of them take
ports (i,t), 0 <= t <= d. The two involutions can be applied on
demand as follows.

* The external edge keeps t fixed. At t>0 go to W_(M-t) i at
  cost D_(M-t)(i)+t-2. At t=0 take the induced W_M edge on the
  old subset and add two to its cost. Induction means alternating
  W,Q starting and ending with W, up to the first old endpoint.
  Its cost includes all intervening g values and all D values.
* The internal edge leads to (Q i,s). Compute

      a, s = divmod(g_i-1-t, d+1),      0 <= s <= d,
      L = a+1,             H = a+[t>0]+[s>0].

  Use mathematical floor division even for a negative dividend.
  Its cost is (d-1)L+2H.

For the packed count at wall h+1 start at the all-zero narrower
address with register zero. Its external edge is fixed. Follow
the internal edge first and alternate, stopping at the next fixed
edge. At every distinct port visited, including the endpoints, with
external cost c, add

    c+(d-1)L+2H        to the period,
    (c+1)[t>0]+dL     to the positive terminal visits,
    [t>0]+L           to the positive run count.

Thus at the diagonal the top register is binary. For instance at
mass and width 34 the 3492 runs use 103 ports, agreeing with the
[positive-lift contraction](terminal-recursion-path.md). A register
with more than two values arises at walls further in.

## Proof by cutting the stack

Use addresses (i,u) at the wider wall, 0 <= u < T. Cut each W
edge with u=0. Also cut each Q edge with u>=g_i. Label the exposed
incidences as follows. These are associated with the *external*
edges of the rule above.

| Port | Wider address | External edge |
|---|---|---|
| (i,0) | (i,0) | W |
| (i,t), t>0 | (Q i,T-t) | Q |

When g_i=0 the same wider address with u=0 has two exposed
incidences. The internal path between them then has length zero.
The W cuts give the induced old edges directly by the stack rule.
For the Q cuts, the smaller mass in equation (2) there is M-t,
and changing from Q i to i conjugates Q W Q back to W. Their
positive duration is the birth value D_(M-t)(i)-1 plus t-1.
This proves the external rule.

The remaining low Q edges reverse [0,g_i-1] between the stacks of i
and Q i. The remaining short W edges reverse [1,T-1] between the
same stacks. Starting with an exposed incidence, view the current
coordinate as being on the stack of i just before a possible low
Q step. For t>0 the initial short W takes the coordinate to t.
There is one exception when T=t, equivalently g_i=0 and t=d,
where the two incidences coincide. For t=0 start at zero directly.
Each low Q followed by a short W increases the coordinate by d+1.
At a coordinate exactly g_i-1 the Q leads to port zero instead.
At a coordinate >=g_i the other external port has number T minus
the current coordinate. Thus the last low Q is used precisely
for the indices j>=0 with t+j(d+1)<=g_i-1. Their count is L.
The exit register is s and the number of short W edges is H,
including the initial step when applicable and omitting the
final W at exit zero. The exceptional coincident case has L=H=0
in either direction. Reversing the path gives exactly the
same L,H, and every internal segment meets an exposed incidence
because the paired steps are increasing. This proves the matching.

A fixed internal edge may represent a whole palindrome with a
fixed original edge in the middle. Counting its entire compressed
charge once counts its central edge once and the other original
edges twice. For an internal edge with distinct ends the charge
is added once at each end. These are precisely the multiplicities
of the original path. Positive visits charge one more than the
duration at each Q edge incidence. A low Q contributes d per
incidence and a short W contributes none, proving the three sums.

### A second period formula

The internal edge cost simplifies to

    T-2-t-s+2[t>0]+2[s>0].

In the sum over ports we may replace s by t because the internal
matching permutes this set. Thus the period is also the sum of

* T_(M-t)(i)+D_(M-t)(i) at t>0,
* T_M(i) plus the induced old edge cost at t=0.

Each positive-register term is exactly the weight of an ordinary
run and its following zero interval at a narrower wall. The
zero-register terms also include the intervening new runs.
This version keeps the entire duration charge at one smaller
mass on every port, with no division needed to compute the
charge itself.

## Recursion with only two register values

It remains to compute an induced old edge at the wider wall.
An old wider address (i,u) has d>=2 and u<=T-2. If u>=2 its W
partner (Q i,T-u) is old too, giving the answer at cost two.
For u=0 enter the port graph at (i,0) directly. For u=1 go
to (i,1) by the short W at cost two. Take the external edge.
Upon arrival at (j,t), recompute d,T there.

* At d=1 the whole stack is new. Use the internal rule above,
  staying within the two registers, and take another external edge.
* At d>=2 and t=0 exit at (j,0) at no additional cost.
* At d>=2 and t=1 use a short W at cost two. If T>=3 this
  exits at the old address (j,1). If T=2 this goes instead to
  the new incidence (Q j,1), and the walk continues externally.

Indeed the t=1 arrival has coordinate T-1 in the stack of Q j,
and is new. The exceptional T=2 gives d=2,g_j=0, so that its W
partner has coordinate one and is also new. These cases exhaust
all visits to new addresses when starting from an old one.
Stop at any fixed edge by charging the previous length twice
and this edge once. External calls reduce h. As in the original
stacks, each intermediate port in these first returns can occur
in at most two orientations for any fixed mass and wall.

The [implementation](wall_ports.py) memoizes only reached addresses.
Run `python3 -m unittest test_wall_ports test_wall_stacks`. Checks
compare external and internal walks with literal uncompressed
intervals, all old matches through input mass ten, and all packed
statistics through mass 24, as well as a diagonal check at 34.
