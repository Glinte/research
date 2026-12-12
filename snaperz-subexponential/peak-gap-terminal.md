# A closed recursion for both terminal run lengths

A canonical lap can be read on one path between two fixed points
of involutions on **erodible words of width n-2**. The zeros and
ones in its terminal history have separate weights. Both kinds
of edge use first returns on the same physical width n-1, with
terminal threshold two or one. Removing another site closes on
just those two thresholds, with variable prefix mass.

This refines the [two-width run computation](event-fiber-counting.md)
by eliminating its width-n call. The recursion below also works
without any table of erodible states. Its worst-case size bound
still permits exponential work.

## 1. Two threshold permutations

For an admissible word u of j cells, put delta(u)=mass(u)-j.
Admissible means every cell becomes positive somewhere on its
finite ordinary orbit. This is the [binary code domain](peak-gap-code.md)
and delta>=0. Let V_(j,s) consist of those words with delta<=s,
including just empty at j=0. In particular V_(j,0) is the
erodible set of width j.

For h>=1 lift a word u in V_(j,s) to

    (u, h+s-delta(u)),

of width j+1 and mass j+s+h. Iterate ordinary sweeps to the next
time the last site has at least h units. Return the earlier j
entries and charge the elapsed time. Denote the map and weight
by R_(j,s,h) and d_(j,s,h). At a given j,s abbreviate by R_h,d_h.

The lift is admissible by positive extension. At the return,
the earlier prefix is still admissible, so this is a first return
permutation of the entire stated domain. Its threshold is the
maximum possible terminal occupancy exactly at s=0.

For u in V_(j,s), let H(u) be one [marker step](peak-gap-code.md),
and write L_s(v)=(v,1+s-delta(v)). If j=0 all maps fix empty
at cost one. If H takes bit zero, both R_1 and R_2 return H(u)
in one tick. For bit one put v=H(u), of width j-1. Then

    R_1(u) = L_s R_(j-1,s,2)(v),

    R_2(u) = L_s Ret_(V_(j-1,s)) (R_(j-1,s+1,1) R_(j-1,s+1,2))(v).    (1)

Here Ret denotes positive first return and the rightmost operation
acts first. Both weights are one plus the sum of all the indicated
lower weights, including each step of the first return.

For the proof, a zero bit means the prefix sweep ends in zero
or at least two, so the positive terminal pile remains above
threshold. At bit one it is [pulled](peak-gap-active.md) into
the prefix. This costs one tick and produces

    (v, h+s+1-delta(v), 0).

For h=1 the earlier j cells now run until their terminal value
is at least two. This is the first lower call in (1). On that
step one unit enters the final cell, leaving the lift L_s in
the earlier j.

For h=2 use surplus bound s+1 for that same lower call. Once
the final cell has one unit, the earlier j cells continue to
the first positive value at their own terminal. This is the
threshold-one lower call. If its returned word w has delta(w)<=s,
its lifted last entry is at least two, so the second unit enters
the final cell, completing the return. Otherwise delta(w)=s+1.
The lifted last entry is one, forcing a pull and restarting at
(w,2,0), exactly the next iteration in (1). The two possibilities
give the test for the first return to V_(j-1,s).

## 2. Terminal runs at width n

Put m=n-2 for n>=2, and use j=m,s=0. For v in V_(m,0),
the word X(v)=(v,2,0) is the start of a zero run following a
positive terminal run. Indeed the final inverse gate restores
two adjacent ones here. Conversely a terminal one can disappear
only through that pull. These states are erodible by
[root append](erodible-power-rank.md), and deleting that root
preserves the erasure core.

From X(v) the first d_2(v) states have terminal zero. At that
time the earlier n-1 cells hit terminal two, sending one unit
into the final cell and leaving

    (R_2 v,1,1).

The following d_1(R_2 v) states have terminal one. The next pull
produces X(R_1 R_2 v). Thus the run-pair permutation is

    Q = R_1 R_2,      zero weight d_2(v),     one weight d_1(R_2 v).   (2)

The canonical cycle starts in this description at U_m, the
[binary decoding](peak-gap-code.md) of m ones. Indeed X(U_m)
is I^m R_n, with I the inverse sweep. The first zero run has
weight 2n-3 and R_2 U_m = O_m, the all-one word. The m falls
reach the packed root of mass n at width n-1, then n-1 ticks
reach its terminal maximum two. At n=2 both prefixes are empty
and both weights are one.

## 3. A common reversal and opposite run

There is a common involution E_(j,s) reversing **all** R_h.
Lift at h=1, apply the [particle reflection](family-reversal.md)
D A^(j+s), and retain the first j entries. At s=0 this is simply
the [erasure reflection](reverse-erasure.md) E_j on the earlier
word.

Indeed in the lift at h, the threshold event is that particle
r=j+s+1 lies in the last site. D A^(r-1) preserves that position,
reverses time, and acts on the first r particles by the same
reflection as for h=1. The particle formula reads the i-th rank
from time r-i. During these r-i forward ticks later particles
beyond r cannot affect that rank, by the rank sweep's dependence
on at most one further rank per step. The right wall is identical.
This proves the claim at arbitrary h, including preservation of
admissibility since each rank is sampled on the original cycle.
For s=0 the identity is the usual K(u||1)=E(u)||1.

Write E=E_(j,s). On an edge of either R_h the duration is unchanged
by reversal. Thus the following two maps are involutions with
weights equal at both ends.

    J_1 = R_1 E,    weight d_1(E v),
    J_2 = E R_2,    weight d_2(v).

Their product J_1 J_2 is (2) at j=m,s=0. At U_m, J_2 fixes the
start since E O_m=U_m. Charge that loop once. Follow J_1, J_2,
J_1,... until reaching another fixed edge, charging nonloops
twice and that last loop once. This follows the whole component
because two involutions give degree two counting a fixed edge
once, and the starting loop leaves at most one path. Equivalently
the orbit of the product visits each vertex once, using every
nonloop in both directions. The singleton with both loops is
allowed.

The sum is p_n and the weight on color one is the exact number
of terminal visits. If there are b vertices, there are b positive
runs, and the opposite loop has color one exactly when b is odd.
More precisely, the terminal run lengths round the lap are the
initial loop, the successive nonloop weights, the opposite loop,
then the nonloop weights in reverse. This follows by following
alternating edges from the initial loop and back. Thus the final
loop is the run centered opposite the packed root. The physical
midpoint bit is one precisely for a color-one final loop of odd
weight by [terminal parity](canonical-membership-counting.md).

## 4. Implementation and resource bound

[peak_gap_terminal.py](peak_gap_terminal.py) implements (1) with
an optional local cache and counts by the path above. For example

    from peak_gap_terminal import count
    print(count(28))
    # Count(period=7520, visits=78, runs=78, end_color=2, end_weight=6625)
    print(count(29))
    # Count(period=11279, visits=7636, runs=173, end_color=1, end_weight=5822)

Each recursive expansion loses one site. Without caching its
invocation count is exactly the returned weight because each
expansion has base cost one. With a full cache, at each (j,s)
the calls to the lower positive first return in (1) trace
disjoint excursions. Their starting v are distinct because
the bit-one parent of v is unique. The total number of lower
iterations for that layer is at most |V_(j-1,s+1)|.

Along the recursion j+s<=m. At every fixed l the disjoint union
of V_(j,l-j) over 0<=j<=l has size S_(l+1), the
[stopped basin size](peak-gap-tree.md), by completing each prefix
with the remaining positive pile. These sizes at least double,
so the full cache and the total lower iterations are O(S_(n-1)).
All clocks have O(n) bits by composition counts at width and
mass at most n. The work bound is polynomial in n times S_(n-1),
still exponential. Run `python -m unittest peak_gap_terminal_test`
for the two-threshold recursion, the common reversal also at
threshold three, and direct canonical checks through n=30.
