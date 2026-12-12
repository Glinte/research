# Exact erasure spectrum on all primitive period-26 erodible cycles

Here n is the Catalan width. Run the ordinary sweep followed by deleting
the final cell if it is one, until empty. Let S(n) be the set of times
to empty, over every phase of every erodible cycle of **primitive
ordinary period 26**.

For all n >= 118 the answer is one integer interval [L,U], with a
single exception.

* L = 77 floor(n/24) + LOW[n mod 24].
* U = 4n + HIGH[n mod 52].
* At n = 43 modulo 52, remove [U-37,U-26] from [L,U].

The two short constant tables and the [function
intervals](period26_inventory.py) take binary n. At n=563, for
example, the spectrum is [1774,2223] and [2236,2261].
The cutoff is sharp for this interval description. Width 117 is
[354,452] with 423 through 425 missing. All widths above 71 occur,
and width 71 does not. This is a fixed-period result for the
[first exponentially growing erodible family](particle-arch.md).
It does not determine the period of the packed input.

## Erasure time up to an additive constant

For a path in the particle graph through rank i, define C(t) by
deleting the ranks i down to 1 from phase t, using strictly later
contacts. This can be done without assuming that rank i permits
a separate terminal. In the actual complete trajectory these are
exactly the remaining deletion times whenever the first i ranks
remain at phase t, by [balanced-prefix
coupling](particle-pump-completion.md). Use time aligned to the
representative of the current vertex. Put M=max C and f=C-M.

For the root profile F^26, C is constant one. Along an edge from
v to w with rotation d, the new representative phase t corresponds
to old phase t-d. Let a(t) be the strictly positive wait to height
one of w. The transition is

    r(t) = a(t) + f((t+a(t)-d) mod 26)
    m = max r,     new M = M+m,     new f = r-m.

The [algorithm](period26_inventory.py) propagates f through all
259 successful vertices. It checks every edge, including those
returning to assigned vertices. Each vertex receives **just one**
possible f, and every increase m is positive. Consequently M at
any endpoint is one plus the sum of the edge weights.

For 48 terminal vertices f takes all values -25 through 0 and
t+f(t) is constant modulo 26. The five other terminal vertices
give exactly 1, 2, 13, 13, 13 paths, at widths 1, 2, 5, 6, 7
respectively. This last finite check first restricts the graph to
vertices that can reach those five. There are no surviving paths
there at width eight. The shorter period counts at 1, 2 and 13
already account for these paths. Conversely a path ending with
26 different erasure times needs primitive period 26. Thus every
primitive cycle contributes exactly the 26 consecutive times
[M-25,M] and the completion map takes the whole cycle to one phase.

The internal simple cycles in the 86-vertex component have the
following pairs of length and total increase.

    (24,77) (24,90) (46,166) (47,166) (47,167) (52,208)

Only the two length-24 cycles are disjoint. The minimum mean cost
77/24 and maximum 4 explain the two slopes. These slopes alone do
not determine the intervals or their holes.

## A finite recurrence proof

Use a bit set per vertex. At width n include bits M through M+25
for each reaching path, even at nonterminals. Call the resulting
vector V(n). At width one it has bits 1 through 26 at the root and
nothing elsewhere. Propagate by shifting across each edge by m
and taking unions. For S(n) take the union at the 48 full terminals
and shift down by 25.

A single vector equality checked at n=485 proves an all-width law.

    V(n) = (V(n-24) << 77) union (V(n-52) << 208).            (1)

Indeed the fixed forward transfer preserves unions and commutes with
both shifts. Thus (1) propagates by induction, including every
vertex. It descends to S(n) since the right shift removes no occupied
bits. This is stronger than observing a finite scalar pattern.

The [verifier](test_period26_inventory.py) checks the proposed interval
answer directly through 485 from width 118. To check its own recurrence
for n>=486, let a=U(n-24)+77 and b=L(n-52)+208. The first shifted
answer in (1) starts at L(n) and ends at a. The second starts at b
and ends at U(n). We check

    a <= U(n),     b >= L(n),     a-b >= 38,
    a <= U(n)-38    if n = 43 modulo 52.

The first shifted answer includes everything through b-1, even if it
has its own hole near a. The second includes everything from b on
apart from exactly the required upper hole, which the first cannot
fill. These inequalities need only 312 consecutive checks. After
312 widths both upper bounds increase by 1248 and both lower
bounds by 1001, so the overlap can only increase. This completes
the verification at all n.

Run `python3 -m unittest test_period26_inventory`. The test builds
the C++17 graph, performs both inductions, and checks the cycle
weights and [explicit message clocks](period26-code.md).
