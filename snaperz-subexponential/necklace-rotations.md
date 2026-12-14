# Two rotations of balanced binary words

Take all words W with n−1 zeros and n−1 ones. Define Z(W) by
advancing the mark on the circular word 00W to the **next cyclic
occurrence of 00** and removing that header. Count overlaps, taking
a full turn if necessary. Define P(W) in the same way using 01.

Starting at W = 1^(n−1) 0^(n−1), iterate P Z until the first return.
Use +1 for a one and −1 for a zero, and let d(W) be minus the least
prefix sum, including the empty prefix.

* Count one towards the ordinary period whenever d(W) ≤ 1.
* At these visits toggle epsilon if W ends in a one.

[Implementation](necklace_rotations.py) and [checks](test_necklace_rotations.py).
The cycle has at most ceil(n/2) times the ordinary period. This changes
the representation and gives exact tests for shortening the rotations.
The resulting literal algorithm still scales with the period.

Equivalently write W as n runs of ones with n−1 separating zeros.
The vector b of run lengths is any weak composition of n−1 into n
parts. For Z, write b = U || 0 || V at its first zero and return
V || 0 || U. For P, move a unit from the first positive part after
the head to the head and rotate so the donor is first. If there is
no donor, do nothing. These formulas follow by reading the two
headers around the circle.

## Why the product counts

Use the [cyclic Fredkin turn](facilitated-sweep.md#a-cyclic-binary-tape)
on words with n ones and n+1 zeros. At a leading one it swaps bits
two and three, then in all cases rotates one position to the left.
Write the current word as a z c U. Remove bit z into a register and
use a c U as the circular tape with the mark on a. The turn swaps
z with the next tape bit c just when a is zero, then advances the
mark by one.

A change from register zero to one happens at 001W. This leaves 00W
on the tape. A change back happens exactly at its next 00, leaving
01 Z(W). The subsequent change to one is at the next 01. Thus P Z
is the first return to 001. Both changes always recur since a tape
with z=1 has two more zeros than ones and a tape with z=0 is balanced.

Every turn orbit has a cross section of words X0 with X Dyck of
length 2n. It advances the ordinary sweep A every 2n+1 turns. The
word X always starts with one and ends with zero, so the two turns
just before this section always start at 001W, where X=1W0.
Conversely 001W is two turns before this section exactly when
d(W) ≤ 1. This gives the period. For n≥2 the last site is occupied
exactly when W ends in one, giving [terminal parity](counting-results.md).
At n=1 the empty W gives period one and epsilon zero.

During a full round from X0, the chronological leading bits are
precisely Y0 for Y encoding the output y=A(x). A triple 001 in this
output is a turn at 001, in both directions, since both zero controls
are idle. In addition to the one at the section boundary, there is
one for each empty site followed by a positive site in y. This proves
the sharper identity

    number of P Z steps in the round = number of positive runs in y.

## Independently shortening the two rotations

Write D_h = {W : d(W) ≤ h+1} for h≥0. Take the first returns Z_h
and P_h to D_h **separately**. Induce their product P_h Z_h on D_0
and decode X=1W0. The resulting rule A_h is the following scan of X.

At each successive bit with two bits after it, swap those next two
bits if the control is a one **or** its ending height is greater
than h. Use the already scanned prefix to compute the height.

Indeed the extra swaps correspond to suppressing the exchange with
the register at a high zero. They preserve the marked Dyck section,
since the next two bits may be interchanged from any positive
height without violating the path constraint. Neither boundary zero
can trigger an extra swap. To test a potential register change, cut
001W or 010W just after the first global minimum to find X0. If
d≥2 the minimum is inside W and has value −1−d. In the cut word the
initial zero of the triple then ends at height d−1. For d≤1 it
ends at height at most zero, by the same minimum rule with ties
resolved at the first minimum. Thus the suppressed changes are
exactly those outside D_h. Every retained register change recurs
under this reversible scan, and the section at 001 before X0 is
always retained. This proves the claimed induction.

### The two ends of the interpolation

At h=0 decompose X uniquely as 1 U 0 V with U,V Dyck. Then

    Z_0 exchanges U and V,
    P_0 moves the first primitive Dyck factor to the end,
    A_0 sends 1 U 0 V to U 1 V 0.

For P the mark in the circular word 01W points to a cut between
primitive factors precisely when W is retained. For Z the circular
word 00W can be written U 0 V 0 with the second zero of the header
the separator just before U. The two separators are intrinsic. They
are the unmatched zeros after cyclic cancellation of adjacent 10,
which has a unique outcome since disjoint cancellations commute.
Both are preceded by zeros. A second header zero is a separator
exactly when the remaining word after both header zeros has depth
at most one. This follows by writing 1W0 in its first-factor
decomposition for one direction and reading the Dyck pieces between
the separators for the other. The formulas follow even when the
two resulting words coincide. On noncrossing matchings A_0 simply
rotates the endpoints one place, so its order divides 2n.

At h≥n−2 the ordinary sweep is recovered. Already at h=n−3, for
n≥4, the change to the packed period is nonzero. The only possible
effective extra swap is at a zero following n−1 initial ones and
with one of the next two bits a one. After the swap there can be
no further effective gate, since there is just one one in the
remaining suffix. Thus A_(n−3) postcomposes A by transposing

    A(root) = (n−1,1,0,...),     v = (n−1,0,1,0,...).

These have different [three-cell colors](query-costs-and-barriers.md),
so their two cycles join. The new packed period is p_n plus the
ordinary period of v. In particular there is no monotone progression
from the elementary matching rotation to the packed period. At
n=9 the periods at h=0,1,6,7 are 9,2693,64,31 respectively.

## Why the rotations alone cannot restrict the state set

Each rotation has order dividing lcm(1,...,n), by counting the
occurrences of its header on a circle. For Z there are n+1 zeros
and at least one one when n≥2, giving at most n cyclic occurrences
of 00. At n=1 both permutations are the identity.

Nevertheless the group generated by P and Z is transitive. Regard
an edge W as joining the necklaces 01W and 00W. Either rotation
visits all edges at its own endpoint. On the balanced necklaces
one may perform 001 → 000 → 010, first changing 01 to 00 and then
a different 00 back to 01. One may also reverse this move. Every
balanced necklace has a Dyck cut with zero used as the opening
bit. Inductively flatten 0 U 1 V to 0 (01)^a 1 (01)^b. Commuting
0 past the a pairs 01 by the displayed move finishes the flattening.
All balanced necklaces are therefore connected through (01)^n, as
are all the edges. Any useful restriction to the packed orbit must
account for the order of the two rotations.
