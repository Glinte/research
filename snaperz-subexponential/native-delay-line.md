# A native six-sweep delay line and exact deficit transport

There is an arbitrarily long, cap-five delay line inside the even sector.
Its undisturbed clock has primitive period six. Any set of two-unit
deficits on its positive sites moves left without interaction until the
first deficit reaches the driver. Every six sweeps moves each deficit
one positive-site rank. This gives exact endpoints, clocks, and terminal
counts across a long interval of active boundary interactions.

This family is **noncanonical**. Its fixed leading four coordinates
already fail the existing canonical section criterion. The result is a
mathematical detour and a transport identity, not a complete pulse counter
or an all-width classification of cap-five cycles. Collisions at the
driver change the rule and are not hidden in a smaller-power oracle.

## 1. The clock and its finite ending

All indices below are zero based and temporal subscripts are modulo six.
Put f=(1,1,1,1,0,-4). Use the following driver H and receiver R:

| t | H(t) | R(t) |
| --- | --- | --- |
| 0 | (1,1,3,5) | (0,0,1,1) |
| 1 | (2,0,2,5) | (1,0,2,0) |
| 2 | (1,3,0,4) | (1,3,0,0) |
| 3 | (4,0,0,3) | (1,3,1,0) |
| 4 | (3,1,0,2) | (1,3,1,1) |
| 5 | (2,1,3,0) | (4,0,2,0) |

The driver emits signed flux f_t into its right neighbor. A negative
flux means that a singleton on the left pulls units from the right.
For k>=0, define the background at time t by

    B_k(t) = H(t) || (4+f_(t-i-1) : 0<=i<k)
                 || R(t-k) || 0^(3k+4).

It has width and mass 4k+12. Each delay cell shifts the outgoing flux
one tick, and the receiver absorbs this phased flux and emits zero.
Thus A B_k(t)=B_k(t+1). The six distinct driver prefixes prove that the
primitive period is six, even when k=0.

Here is the complete one-cell check. Let s=t-i-1; a is the old delay
occupancy, e is its occupancy just before its own gate, and b is the
old right occupancy. A push emits +1; a pull emits -b.

| s | a | incoming | e | new a | outgoing |
| --- | --- | --- | --- | --- | --- |
| 0,1,2 | 5 | 1 | 6 | 5 | 1 |
| 3 | 5 | 0 | 5 | 4 | 1 |
| 4 | 4 | -4 | 0 | 0 | 0 |
| 5 | 0 | 1 | 1 | 5 | -4 |

In the last row b=4. This holds at the receiver boundary too, as its
first entry at phase five is four. The receiver's four gates, including
its gate against the first trailing zero, can be checked in each of its
six phases. Their final flux is zero. The driver check is also six
finite gate calculations, with its right neighbor equal to four at the
only phase when it pulls.

At phase zero the delay word repeats (0,4,5,5,5,5). The driver has prefix
surplus six after its fourth cell. Every complete delay block increases
surplus by eighteen; a partial block first loses at most one. The four
receiver cells can lose at most four further units of surplus. The
trailing zeros decrease surplus to zero. This proves the Catalan
condition. The phase-zero pairs are (0,even) or (odd,odd); the receiver
table covers both possible boundary alignments. Therefore B_k(t) lies
in native sector t mod 2 and never exceeds occupancy five.

## 2. Arbitrary binary deficit patterns

List the positive phase-zero delay sites as

    s(a) = a + floor((a-1)/5),       a=1,2,...,q_k,
    q_k = k-ceil(k/6).

They are 1,2,3,4,5,7,8,9,10,11,...; site zero and every sixth site are
zero. Set s(0)=-1, the last driver coordinate. Choose any set D of h
distinct ranks from {1,...,q_k}. Subtract two units at physical
coordinates 4+s(a), a in D, and remove 2h trailing zeros. The resulting
state X_(k,D) has width and mass

    N = 4k+12-2h.

It is still Catalan and in sector zero. Indeed, the smallest possible
delay block is (0,2,3,3,3,3), whose partial surplus first loses one and
then never decreases; the same driver and receiver estimates apply.
The padding has length 3k+4-2h >= k+4. Pair parities and zero locations
are unchanged.

**Transport theorem.** If D is nonempty and a0=min D, the following is
the complete ordinary state through time 6a0, inclusive. Start with
B_k(t), shorten its zero padding by 2h, and subtract two at each
coordinate 4+p(a,t), where, for t=6u+r, 0<=r<6,

    p(a,t) = s(a-u) - 1_{r >= s(a-u) mod 6},  if a>u,
    p(a,6a) = -1.

Thus the endpoint after 6a0 sweeps is phase zero with deficits at
s(a-a0), a in D. In particular its first deficit has reached the
driver, and all remaining ones retain their rank separations.

**Proof.** A deficit at a background-five cell leaves a push a push:
the effective value is six or five and becomes four or three. The
outgoing unit is unchanged, and the deficit stays in that cell. A
background-four cell is pulled by its left neighbor, which is a
background-zero cell with effective occupancy one. Pulling two fewer
units moves the deficit into that neighbor; the old cell still resets
to zero. A background-zero cell carries no deficit. These are all
cases in the preceding table.

Consequently a deficit moves one coordinate left precisely when its
current background occupancy is four. Its destination was zero, so
two deficits cannot collide. This proves superposition for arbitrary
subsets, not just separated defects. In one six-sweep block a site
congruent to one modulo six skips the preceding zero; all deficits
move to the preceding positive-site rank. The formula follows by induction.
The driver is unchanged until the first such move into coordinate
three. The rightmost delay cell's outgoing flux remains the prescribed
one, so the receiver is unchanged throughout. This proves both ends
of the finite-line identity.

The terminal coordinate is zero at every time in this interval. Both
the exact terminal-one count and its parity are therefore zero.

## 3. What happens at the first collision

For a single deficit of rank a, the first occupancy above five occurs
at exactly time 6a+4, when the last driver coordinate becomes six.
After arrival, its leading five coordinates through the next four
sweeps are

    (1,1,3,3,0), (2,0,2,3,5), (1,3,0,2,5),
    (4,0,0,1,5), (3,1,0,6,0).

The remaining delay cells continue their harmless pushes and pulls
up to this event. Thus there are arbitrarily long cap-five intervals
inside the native sector even for orbits that eventually leave cap
five. Their primitive periods exceed 6a+4 (and hence are at least
6a+6, since the sector alternates). This does not prove unbounded
periods for cycles that remain capped at five for their entire orbit.

Several deficits can change the collision. If the next deficit is
one rank behind the first, the fifth coordinate in the middle three
states is three instead of five, and the last entry of the final
driver prefix is four instead of six. Therefore one must not extend
the single-deficit escape clock to arbitrary patterns. The collision
is a real branching event; the transport interface stops at arrival.

## 4. Construction cost and canonical scope

[native_delay_line.py](native_delay_line.py) stores k and the ordered
deficit ranks. It computes a transport clock and symbolic endpoint in
O(h) arithmetic operations, materializes any promised-time state in
O(N+h) coordinate work, or answers a coordinate query with O(log(h+1))
integer comparisons and a constant number of arithmetic operations.
Integer bit costs depend on log(k+t+1). No orbit discovery, lookup of
a width-dependent period, or source sweep is used. Literal replay of
the longest single-deficit interval costs Theta(k^2) local gates;
the explicit endpoint construction costs O(k).

Every starting state has prefix (1,1,3,5). This matches none of the
436 autonomous prefixes or thirty affine positive-parameter prefixes
in the [I_16 certificate](section-prefix-recognizer.md), and cannot
have drain shape (a,1,1,1). For a nonempty deficit set N>=18, so that
certificate applies and excludes the canonical orbit at every width
in the family. Undisturbed backgrounds are also noncanonical: their
six-cycle never reaches a root whose occupancy is N>=12.

The useful connection is an exact binary shift register in a moving
periodic background, valid up to its left boundary. It is not a
conjugacy of the full finite permutation to a shift: arrival changes
the driver, and the receiver and mass accounting are part of the
construction. The next substantive question is whether the driver
collision admits a closed, parameterized family of transformations.

## 5. Verification

Five tests pass. The [independent scalar audit](results/native-delay-line.json)
checks all 66,573 nonempty patterns through delay length eighteen,
comparing 864,639 complete states through their first driver arrivals.
It also checks the following four-sweep collision in every case. The
transport replays use 52,419,618 local gates; collision checks use
17,223,444 more. These are verification costs, not constructor work.

The local certificate checks twelve driver cases, six receiver phases,
twenty decorated bulk gates, all end-alignment residues, and the exact
canonical prefix exclusion. Those finite cases support the all-width
proof; the finite pattern audit is an independent implementation check.

A 4,010-cell control replaces 4,998 source sweeps (20,036,982 local
gates) by a direct 4,010-coordinate endpoint. Separately charged scalar
replay verifies that endpoint and the escape four sweeps later. A
symbolic control uses delay length 10^100+37 and two supplied deficit
ranks; clock and coordinate queries require no source sweeps or full
state materialization. Source hashes accompany the audit.
