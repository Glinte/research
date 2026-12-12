# The return at every physical cut has three consecutive parts

Consider the packed lap at mass M and width N, with M>=N>=2.
Choose any site h with 1<=h<N. Look just before each
[active pull](peak-gap-active.md) of site h into site h-1.
There is an exact return rule based on the [wall matchings](wall-stacks.md)
at h. **Every active pull at every cut** has the same structure.
The pull empties the suffix head, the tail runs alone, then consecutive
unit injections precede a free run. The number of injections is
positive, and there is no further alternation before the next pull.

More precisely, the first part clears the suffix head and runs
its tail alone. The three lengths and next prefix depend only on
the prefix and the incoming head, even for an arbitrary nonnegative
tail. The two active parts of the suffix use a creation operator
and ordinary powers. This gives both an exact clock and a path
between two fixed points. With a one-site suffix this is the wall
count. With two it is the [integer register](wall-ports.md).
It extends the [six constant-prefix returns](unimodal-return-kernels.md)
to every cut by allowing the prefix address to change.

## The section

Retain the notation C_i, B_i, g_i, Q, W_m and D_m of the wall rule.
A pull state has the form

    decode(C_i) || v,         v=(a,z),    a>0.

Indeed the prefix before site h is admissible and its stopped
code ends in a one bit. This is equivalent to the isolated sweep
of the prefix ending in one. Its mass is B_i-1. Set m=B_i-1+a.
The prefix through the positive site is precisely e_i at wall h
and mass m. The [stopped basin](peak-gap-stopped.md) contains
the entire packed lap. Thus every pull of a positive pile at
this cut on the lap is retained.

Write A for a sweep on the appropriate width, J for adding one
to the head and then sweeping, and R for [particle retiming D](family-reversal.md).
Put

    b = W_m i,         j = Q b,         d = D_m(i),
    r = m-B_j+1.

The next pull has address j and suffix

    v' = A^(g_j) J^r (0, A^(d-1) z).                         (1)

The elapsed time is d-1+r+g_j. The suffixes after each tick are

1. (0,A^l z) for l=1,...,d-1,
2. J^l (0,A^(d-1) z) for l=1,...,r,
3. A^l J^r (0,A^(d-1) z) for l=1,...,g_j.

To see this, the initial pull leaves the head zero until wall
reentry at time d. The d-1 tail sweeps are therefore autonomous.
At reentry the preceding site supplies a unit. The earlier h
cells now have code C_j followed by m-B_j+g_j zeros. The first
m-B_j zeros each cost one in the code, and the final g_j cost
nothing by the first-mass rule. Deleting a charged zero sends
one unit over the cut and deleting a free zero leaves the cut
idle. The next one bit makes a pull. The suffix head stays
positive after receiving the first unit because every sweep
preserves head positivity. This proves first return as well as
(1). The argument uses no bounds on the rest of the suffix.

## A product of two reflections

With the same d,b,m,r, the two edges out of (i,v) are

    E(i,a,z) = (b, r, R A^(d-1) z),
    I(i,v)   = (Q i, A^(g_i) R v).

E preserves m and R reverses any sweep. The W edge has the
same duration in both directions. I uses the equality g_(Q i)=g_i.
Both preserve positive head, width and total mass and are
involutions on the whole indicated section. This can include
tuples violating a Catalan constraint, without affecting the
first return on a packed cycle. By the creation identity

    R(r,z) = J^r(0,R z),

the return (1) is I E.

For the packed start take i with h-1 zero entries and v the
packed suffix of mass M-h. This is the phase h steps before the
packed root by the inverse ramp. Its E edge is fixed since the
W edge crosses the packed root, d=2h, and the tail has zero mass.
Follow I,E,... up to the next fixed edge. The set of distinct
vertices seen is the full cycle of I E.

At each vertex charge the first part of the list above to E. To
I at (i,a,z) charge the last two parts, **starting instead from**
(0,R z), using a injections and g_i ordinary ticks. Use both
charges once per vertex for the period and count positive final
sites for the visit total. Indeed I's two lists at E x are the
physical last two parts after x. Summing over the path permits
reindexing by E. The durations assigned to I need not agree
at its two ends, so replacing two endpoint charges by twice
one of them could give the wrong answer.

## Short suffixes and kernels

At suffix length one, E gives W and I gives Q. At suffix length
two let t be the final occupancy. The tail sweep and its retiming
are trivial, so E preserves t and uses W_(M-t). Put d'=M-B_i.
Then I sends t to

    (g_i-1-t) mod (d'+1).

Indeed R(a,t)=(t+1,a-1) and the two-site sweep increments
the final site modulo d'+1. At d'=0 only t=0 is possible.
Suppress exactly these vertices. The E edges at t=0 then
use the induced W_M on old addresses, and the I edges are
the internal matches of the register formula. This proves
the second period formula there also by ordinary suffix dynamics.

For a kernel h the all-zero address is Q-fixed as well as
W-fixed. Its g is one less than the first terminal return time
of the h-cell all-one row. The reason is that y_i at mass h+1
is the all-one row, and e_i is the active prefix for the final
h consecutive pulls. Thus (1) specializes to d=2h, r=a and
the usual constant waiting parameter. The clocks and observations
continue to work when no kernel condition holds.

## Computation

The [counter](wall_cut.py) uses the arithmetic ports for the
left calls and shared binary powers for the two suffix calls.
At the diagonal all physical states at the cut have a parked
suffix. Retiming preserves parked words by the particle position
bounds, and all intermediate states of the injection list
are physical. Alternatively at arbitrary mass M the total number
of nonnegative words on s=N-h sites with mass at most M is
binom(M+s,s). Consequently all the right-hand power requests
cost exp(o(M)) bit work for s=o(M), apart from the calls from
the outer path, with an O(M)-bit exponent bound from composition
counts. The path length and the number of different wall queries
still lack the needed estimate.

Run `python3 -m unittest test_wall_cut`. It checks direct physical
first returns at all cuts, with arbitrary nonnegative tails of
total physical mass seven up to width seven, and every packed cut
through mass 17. There are also physical pulse checks at width 29.
