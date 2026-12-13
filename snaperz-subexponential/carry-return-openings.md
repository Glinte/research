# All opening labels survive a change of scan

Use the ordinary sweep A and the [value scan](carry-return-values.md)
B, which runs the inverse physical gates from left to right. At
each spatial edge a record the labels of the Dyck openings that
cross, with direction. The two scans, at corresponding starts,
have **the same cyclic list of individual transfers**. A maximal
run of one-at-a-time transfers to the left in B becomes one
multiple pull in A. A single multiple transfer to the right in B
becomes a maximal run of pushes in A.

The change of coordinates S also splits over **every** balanced
cut. It has a tree recursion and a direct interpretation of the
labels received during a run. This gives independent smaller
clocks inside each run. It leaves the number of runs on the
packed cycle open.

## 1. Retiming by the height of the opening

Use one-based sites and labels. Put H_i(x)=sum_(j<=i) x_j−i for
the excess after site i. Write L_h for the [depth layer](depth-layers.md)
at height h, with h from 0 to n−2. In chronological order,

    A uses increasing h,         B uses decreasing h.

Indeed within a physical gate the elementary tests at that site
swap consecutive heights h,h+1 of its excess. The increasing
order gives the ordinary gate and reversing that order inverts
the gate. In the depth-layer proof the only possibly interfering
tests at successive ranks have equal heights or heights differing
by one with the larger height at the larger rank. The former
require increasing site order and the latter use the same site.
Hence sorting the inverse gates by decreasing h, keeping increasing
site within each h, gives B. Only L_h can change [H_i>h].

Define S by applying n−2 partial B rounds. Round j uses layers
n−2 down to j, inclusive. Use the identity for n<=2. Then

    S B = A S,
    [H_i(A^t S x)>h] = [H_i(B^(t+h) x)>h].                     (1)

For the first identity, each side uses the same layer counts and
the same projection to every adjacent pair of heights. On h,h+1
both chronological lists are (h+1,h) repeated h+1 times, followed
by h+1. Distant layers commute. For the second, the first h partial
rounds can be completed to h full B rounds by putting all missing
layers at the end. A layer omitted in round j has height at most
j−1 and commutes with every later retained layer. These omissions
and all subsequent partial rounds leave the threshold h alone.
Apply this to B^t x using the first identity.

At h=0, (1) preserves all balanced cuts. In fact for Catalan words
u,v and the wrapper P(v) adding one outer pair,

    S(u || v) = S(u) || S(v),      S(P(v)) = P(S B(v)).         (2)

The first up-step after a balanced cut has depth zero, separating
all positive layers. Within a wrapper the depths after the initial
zero are the old depths increased by one. Lowering the positive
layer indices by one in S gives a full B followed by S there.
In particular S fixes the all-one occupancy.

## 2. Transfer lists

An up-crossing of threshold h at edge i means H_i changes from at
most h to above h. It transfers one opening left from i+1 at
level h. A down-crossing transfers one right. In either case the
label is

    min { j > i : H_j <= h }.                                   (3)

Indeed take the closing of that opening in the Dyck word.
Excesses strictly to the right of i are unchanged by this gate,
and still have their input values when the gate acts. A label
can cross i only once per sweep. Process multiple upward crossings
in increasing h, downward crossings in decreasing h.

By (1) each B crossing at tick t, from B^(t−1) to B^t, occurs in A
at tick t−h with the same direction and, by (3), the same label.
Here and below repeat the lap cyclically. In B every upward step
is by one. Consecutive upward steps therefore map to a single A
tick. Conversely a positive jump of r in A maps to r consecutive
upward B steps. Similarly a negative B jump of size r becomes r
successive downward A steps. This correspondence preserves order
at one edge. Between consecutive nonflat B steps the final
threshold of the first and the first threshold of the second
differ by at most one. A tie in the resulting A times can occur
only for consecutive upward B steps, grouped in the prescribed
order. The total number of labels crossing in each direction and
the individual counts by label agree.

For example, consider the head edge of a B state (1) || v
with v nonempty Catalan. The corresponding A state is (1) || S(v).
Its head gate pulls all the openings of the first site of S(v)
at once. Consequently B takes exactly head(S(v)) successive
single openings, with these same labels in decreasing order
translated by one. Then the B head resets to one. The complete
head return takes 1+head(S(v)) ticks.

## 3. Independent powers inside a run

Suppose a B transfer left is about to occur at edge i, with
input u || v, |u|=i. Thus the last site of B(u) is positive
and v begins positively. Let

    v = P(y_1) || z_1,
    B(y_j) = P(y_(j+1)) || z_(j+1)       while y_j is nonempty,
    y_r = empty.

The first prime exists because the mass of v is at most its
width. Only z_1 need not be Catalan. With K(u)=B(u)+e_last, the
whole maximal remaining run of left transfers has length r, labels
i+1+|y_j| for j=1,...,r, and endpoint

    K^r(u) || 0 || B(z_r) || 0 || B²(z_(r−1)) || ... || 0 || B^r(z_1).

Indeed one transfer strips the first wrapper. The resulting
trailing zero of y_1 remains zero after B since an isolated
Catalan word ends with at most one unit after B. Thus the new
right word is B(y_1) || 0 || B(z_1). The left last site has
at least two units, so the next transfer takes place whenever
the right head remains positive. Induction gives the formula.
At y_r empty, the next right head is zero, ending the run.

The length can also be found before building any of the smaller
words. It is

    r = 2d + [the next entry is one],

where d is the length of the initial run of entries >=2 in v.
Indeed a transfer replaces v by B(v−e_first). Initial head one
therefore gives one transfer. With head at least two, each
successive positive adjacent site gives another transfer on that
suffix by the same rule, while the head stays constant. When
that adjacent site is empty, the head becomes one, then zero
one tick later. This adds two to the count of the suffix. The
recursion cannot exhaust all sites with values >=2.

## 4. A closed form for the left clock after erasure

For a Catalan left input x followed by a positive pile c,
the independent power K^t(x || c) has a particularly simple
description. Run the [ordinary eraser](eroding-prefix-invariant.md)
on S(x). Write s_1,...,s_m for the successive deletion times,
where m=|x|>0. If it empties and t>=s_m then

    K^t(x || c) =
        (2+t−s_m, 1+s_m−s_(m−1), ..., 1+s_2−s_1, c−1+s_1).

Indeed by (1),(2) these are also the deletion times of x with
B replacing A. Until the first deletion the right pile gains
one per step. On that deletion the new adjacent pile receives
one unit and has size two. It remains at least two under the
continuing injections, accepting a unit from the old right
pile every tick, so the old pile stays fixed. The same rule
now applies to the remaining shorter prefix with its new
right pile initially two. At the final deletion the head
becomes two and thereafter grows by one every tick.

The [implementation](carry_return_openings.py) computes the
retiming by (2), and also gives the independent run construction.
Pricing the erasure times and all requested powers is still
necessary for a counting algorithm on the original packed orbit.
