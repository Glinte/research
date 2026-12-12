# Growing packed periods by reversing stacks of terminal runs

At mass M, put the right wall at site h, with sites numbered from zero.
Use the ordinary sweep on the h+1 sites, where 1 <= h < M. We can
grow the *matching of the runs at the wall* from its narrower versions,
including their clocks. Each narrower address i supplies one stack
of addresses (i,u). For one of the two matchings every u>0 is a
reflection in an integer interval, with cost two. At u=0 use a
first return at the preceding wall. The other matching is independent
of the mass, even though its domain grows with mass.

The [algorithm](wall_stacks.py) needs no physical trajectories, no
tables of gate actions and no initial enumeration of the trees.
It gives the period and positive terminal count for every packed
start, including both parities on the diagonal. The number of
distinct recursive requests may still be exponential.

## Addresses

Use the [binary stopped code](peak-gap-code.md) throughout, including
the zero bits in unary chains. Pad by zeros to M sites when taking
codes. Restrict to the [stopped root basin](peak-gap-stopped.md).
On a positive terminal run the ordinary sweep with this wall is
exactly the stopped sweep P. Thus it eventually clears the terminal.
The rest of the run up to the next terminal entry uses the ordinary
padded sweep A. Both operations preserve the basin, so all phases on
the packed cycle qualify.

An entry y has terminal one with a positive left neighbor. Indeed the
first positive output there is a push. Conversely the inverse last
gate of such a row removes the terminal unit. Write the code of the
prefix before the terminal pile as

    C_i 0^T,     C_i = 1 0^i_1 1 0^i_2 ... 1 0^i_(h-1) 1.

The tuple i is the address. It has length h-1, with empty address
at h=1. The terminal stays positive for T steps and departs on the
next step, by the marker rule. Write y_i for its entry, e_i for its
last positive state. Thus e_i has code C_i. Write

    B_i = first mass at which the entry exists,
    g_i = T at that mass,        T_M(i) = M-B_i+g_i.

Here and below the same address denotes the corresponding entry
at any M >= B_i. These statements follow directly from the code.
Let c be the cost of C_i. The row with marker at h and this prefix
requires mass at least c+1. At c+1 the marker is a singleton. Undo
zero steps until its left neighbor is positive. Each step before
that first positive neighbor is free. Termination follows from
basin convergence and the [unary chain description](terminal-recursion-growth.md).
The next zero bit always costs one and preserves positivity of
the left neighbor, by the inverse gate rule. This proves existence
and uniqueness, with B_i=c+1. It also proves that the terminal
pile grows beyond one somewhere in a run exactly when M>B_i.
Call the address old if M>B_i and new otherwise.

## Two reflections

Use the [contact reflection](peak-gap-reflect.md) K in mass M.
It can be applied on the wall system or computed by padding. Indeed
the rank-j sample M-j ticks ahead is unaffected by removing the
wall. To see this, the final particle may differ after the first
tick, but a change propagates back at most one rank per tick by
[particle causality](controlled-peak-recursion.md). K preserves
the event of positive terminal and reverses the ordinary sweep.
Define the involutions Q and W_M as follows.

* K e_i = y_(Q i). The run length is preserved.
* Start at e_i and go to the next entry y_j in D_M(i) ticks.
  Set W_M(i)=Q j. This edge has the same D in both directions
  by reflection.

The ordinary successor of entries is therefore Q W_M. D includes
the departing and arriving steps. The number of intervening
terminal zeros is D-1. The mass subscript is sometimes omitted.

Q really is independent of M. Increasing M by one adds one unit
at site h of e_i, denoted by an operation J. For any row x ending
at h, let a(x) append a singleton at h+1 to the occupied span.
With K' in the larger mass, in padded coordinates,

    A K' J x = a(K x).                                         (1)

This is the [shared-particle reflection](peak-gap-reflect.md)
at rank M, since the reflected auxiliary pile of two is two ones.
Apply this to x=e_i. Inverting one sweep from a(y_(Q i)) first
merges its terminal singleton onto site h, then applies the inverse
gates of the earlier word. This is exactly the bit-zero predecessor
of y_(Q i), still an entry. Thus Q has not changed. In particular
it preserves B and g separately by bijectivity at every mass.

## The recursion

At h=1 put B=2, g=0, Q=W=identity and D=2. These are the direct
two-site rules. To move from wall h to h+1 use one stack per old
address i at h,

    (i,u),                 0 <= u < T_M(i).

The state after departure from this wider run is

    z(i,u) = P^(T_M(i)-u) y_i

at the old wall. Its code is C_i 0^u. Indeed the wider last
one bit deletes to that code. Conversely these z are exactly
the old-wall positive states with pile at least two. Along an
old run every step that keeps the wall positive leaves at least
two there, since the very first step is a push and later steps
cannot decrease the pile until departure. Indeed a stay of the
singleton would leave a zero to its left. Reactivating that
site by a single incoming unit then forces immediate departure.
A new run keeps only
a singleton. Each z supplies one wider entry by taking the one
predecessor and then the zero predecessors up to its entry.
Equivalently the code cost gives the same stack range.

### Positive side

If u < g_i then

    B_(i,u) = B_i+1,          g_(i,u) = 0,
    Q(i,u) = (Q i, g_i-1-u).

Otherwise put m=B_i+u-g_i, and use the narrower wall at mass m.
Set k=Q W_m Q i. Then

    B_(i,u) = m+1,            g_(i,u) = D_m(Q i)-1,
    Q(i,u) = (k,T_m(k)).                                    (2)

To prove this, work at the first possible wider mass, given by
the stack range. In the first case this is B_i+1, and z is
J applied to the old-wall state x at time g_i-u on the run
of i at mass B_i. In the second case it is m+1, and z=J y_i
with y_i taken at mass m. The reflected wider entry is a(K x)
in the first case and a(K y_i) in the second, by (1).

In the first case K x lies at time u on the old run of Q i
with another singleton stay to come. Appending a singleton
turns the stay into an immediate departure at the wider wall.
The state after departure is J applied to the old state one
tick later. Its code ends with g_i-1-u zeros after C_(Q i).
In the second case K y_i is the last positive state on the
run of Q i. The lower terminal now clears. The appended unit
stays through D_m(Q i)-1 ticks, until the lower reentry at k
pulls it in. After departure the row is J y_k. This proves
both address formulas, and reflection preserves the durations.

### Zero side

For u>0 the answer is

    W_M(i,u) = (Q i, T_M(i)-u),          D_M(i,u)=2.             (3)

Indeed z(i,u) with at least two at the old wall stays positive
on the next step there. In the wider system it immediately sends
a unit to the empty new wall. Reverse this return by reflecting
z in the narrower system. The state K z lies at time u on the
narrow run of Q i. Its code ends with T_M(i)-u zeros. This
identifies the opposite departure state and proves (3). Here
reflection of a row supported at or below the narrower wall
agrees with its padded reflection, by causality as above.

For u=0 start at i at the narrower wall and take a W edge.
Stop if its far address is old, otherwise take Q and repeat.
With final address j put

    W_M(i,0) = (j,0),
    D_M(i,0) = 2 + sum of W durations + sum of g across Q edges.

In fact z(i,0)=e_i, so the narrow terminal clears before any
new one is sent to the wider wall. Each intervening new run
keeps one unit, hence never spills. The first old run spills
at once from its entry. Its reflection is e_j. First return
is guaranteed since Q preserves the old subset and the initial
address is old. The two outside steps are the first departure
and the final spill. One can stop at a fixed W or Q edge by
charging it once and the path leading to it twice. The rest
retraces those edges by involutivity.

## Packed count

The address of h-1 zeros is W-fixed. This follows at h=1 and
then by the base-of-stack rule. The narrower fixed edge through
the packed root gives a wider one through the same root, since
its wider departure lands on precisely that narrower endpoint.
In particular its D is 2h. Begin there and take Q, W, Q, ...
until another fixed edge of either color. The distinct vertices
seen are exactly the cycle of Q W. This follows by going out
and back on the path with an alternating pair of steps, including
the fixed edges. Each address i on this list contributes

    T_M(i) + D_M(i)    to the period,
    T_M(i) + 1         to positive terminal visits,
    1                  to the number of positive runs.

On the diagonal M=h+1 the parity of the visits gives the physical
doubling bit. Width one is handled separately.

All recursion is on shorter addresses. With memoization the bit
cost is polynomial in M times the number of distinct requested
keys. Indeed for any M and h the interiors in the base-of-stack
walks are disjoint up to reversal, by the first-return permutation.
Each interior W request is thus traversed at most twice across
all these searches. All integers and address entries have O(M)
bits by the finite composition bound on the trajectories. This
is a conditional complexity result. In particular the uncontracted
top walk still takes one step per positive run.

Run `python3 -m unittest test_wall_stacks`. It checks all qualifying
entries through mass ten against actual wall sweeps, including the
reflected partner, first mass, plateau length and excursion time.
The packed checks cover every width through mass 23, among others.
