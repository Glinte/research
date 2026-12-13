# Exactly one final tie in a packed particle lap

Start the [position sweep](pulse-lift-extension.md) at the packed
root of m particles and append a particle. Call the extension
single if the final two particles coincide just once during a lap,
namely at the root.

For **every** list of parent thresholds there is exactly one
residue class of appended thresholds giving a single extension.
This yields arbitrarily long chains with elementary period formulas.
Four successive single extensions require a threshold larger than
the starting period, so bounded thresholds cannot support an
unbounded chain.

If every threshold, including the appended one, is the same k,
the complete list of single extensions is

* m=1 at any k.
* m=2,4,8 at k=2.

Thus in the paired Snaperz problem the only physical widths with
a single final tie are 4,6,10,18. The general changing-threshold
chain supplies examples outside both physical specializations.

## 1. The unique residue and its period

Let B be the sum of the parent thresholds and P the packed parent
period. At time P-1 the parent is the maximal ramp with final
position B, by the inverse rule. Let w be the number of consecutive
times strictly below B immediately preceding that ramp, looking
cyclically backwards. Thus 0<=w<=P-1, and w=P-1 when the ramp
is the only terminal state.

**Theorem.** A positive appended threshold ell gives a single
extension exactly when

    ell = -B-w   modulo P.                                     (1)

Its period and terminal visit count are

    P' = B+ell+w+1,          V' = w+1.                         (2)

Indeed in (1) of the [extension proof](pulse-lift-extension.md),
psi fixes the packed root o. Write F for the parent sweep and
D for its level operation. The section returns in one edge if
and only if

    F^(ell-1) o = D^(-1) F^(-1) o.

The input phase on the right is exactly -1-B-w. In the crossing
table, take level d=B at the beginning of the w-step excursion
below B that ends at the ramp. The index j=-1-w there has
p_j<=B<=p_(j-1), including w=0. The input phase is j-B and
the level distance u=B+w. The level construction proves (1)
and the endpoint clocks give (2).

The proof also gives the entire child terminal word starting at
the packed root,

    0^(B+ell) 1^(w+1).

It rises immediately to maximum in B+ell ticks, remains there
until the last tick of the lap, then returns to zero.

## 2. Iterating this source of single extensions

The updated parameters after using (1) are

    B' = B+ell,   P' = B'+w+1,   w' = 0 if w>0 else P'-1.

These follow from the terminal word. In particular P' is one
more than a positive multiple of P. The least possible **next**
threshold is

    w+1    if w>0,
    2      if w=0.

In the second case the residue is 2 modulo P'>=2. This also handles
the initial threshold one by taking its next threshold two.

Consequently, when w=0 the third single extension has threshold
at least P'>P. When w>0 the second extension starts with w'=0,
so the fourth requires a threshold at least P''>P. The obstruction
holds for arbitrary choices of positive representatives in (1).

Starting at one particle and taking each least positive choice
gives successive thresholds and periods

    ell       1   2   2   2   6   2  14   2  30   2  62 ...
    period 1  2   5   6  13  14  29  30  61  62 125 126 ...

For j>=1 the period at 2j particles is 2^(j+1)-2 and at 2j+1
particles is 2^(j+2)-3, by the two-step recurrence. The binary
thresholds and clocks can be constructed directly with no orbit
traversal. The sum of thresholds is exponentially large in the
particle count in this example.

## 3. The lower bound on first terminal time at k>=3

Now take every threshold equal to k. In a system of r>=2
particles let H=k(r-1), the final bound. The last position at
time t never exceeds t. From the packed root the first tick puts
it at one and leaves the other r-1 particles packed. Until the
next tie, the preceding particles follow their own root trajectory
with a delay of one. Write x(t) for the final position of that
smaller trajectory.

On a separated tick t the final particle rises, waits, or copies
according as its gap from x(t-1) is below k, above k or exactly k.
Once it waits it cannot rise again before a tie, since x rises
by at most one. At the first copy, if y is the old final position,
then x(t-1)=y-k. The new final position is x(t)<=y-k+1.
Since y<=t, the delay at time t+1 is at least k. The delay
can never decrease. Thus a terminal visit **before H+k**
requires an uninterrupted initial climb to H.

For r>=3 this climb occurs exactly when

    x(H-2) = H-k.                                             (3)

Indeed during a putative climb the gaps t-x(t-1) at t=1,...,H-1
are nondecreasing. All must be less than k, which is exactly (3)
at the upper endpoint since x<=H-k.

For k>=3 and r=3, the two-particle input in (3) has
x(t)=t modulo k+1, and H-2=2k-2 is not k modulo k+1.
For larger r the time H-2 is (H-k)+(k-2), strictly before the
smaller bound plus k, so induction excludes (3) again.
This proves that at every r>=3 and k>=3 there is no terminal
visit before H+k. A single extension would reach H at time H,
so only the extension from m=1 is possible there.

## 4. Thresholds one and two

At k=1 the final particle copies on the second tick for r>=3,
since the preceding particles were still packed at time one.
The parent could only be m=1.

At k=2 equation (3) asks for the smaller system's terminal visit
exactly at its own bound. At two particles this holds on the
second tick, so induction proves the first terminal time is
B=2(m-1) for every parent size m>=2.

In (1), 0<B+2+w<=2P because P>=B+1. Equality to 2P occurs
exactly when P=B+1 and w=P-1, a single terminal visit. Equality
to P means the previous terminal before the ramp is at time
P-2-w=B, so exactly two visits occur. Conversely, if only one
visit occurs then B=P-1, and if exactly two occur the first is
B and the last P-1. Thus the criterion is precisely that the
parent have one or two terminal visits.

The [paired position theorem](../../../wall-returns.md) identifies this
number with the ordinary terminal count at width 2m. Duplication
has zero terminal bit, and the split phase reaches the ordinary
wall exactly at a paired terminal. The position retiming
[shifts that trace](../../../fuss-sweep.md) without changing the count.
By the [complete ordinary classification](../../../unimodal-return-kernels.md#7-consequences-for-canonical-histories-and-extension-recursion),
the even widths with one terminal visit are 2,4 and those with
two visits are 8,16. This gives m=1,2,4,8 including the direct
one-particle case.

Run `python -m unittest pulse_lift_extension_tests`. The tests
include every residue for parents of up to four particles with
thresholds one through three, direct laps of the growing chain
and finite comparisons with the uniform classification. They
also test every tie endpoint on that parent set, the linear
crossing table, the huge-threshold construction and both physical
specializations.
