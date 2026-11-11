# Exponential unordered-summary collisions inside the joint promise

**Theorem.** At every even width n>=16, there are at least

    2^floor(n/16)

distinct Catalan states with the same complete transition-count vector
and final state of the known sector DFA as the canonical phase A_n^14 O_n.
They also have exactly the same multiset of aligned occupancy pairs,
separately within each even/odd pair-position class. This includes the
complete single-cell occupancy histogram, with no cap on occupancies.
Every constructed state also satisfies

    c=0, chi=eta=0, sector=S_0,

and has the same terminal coordinate and root-marker value as that
canonical state. No erasure trajectory or canonical orbit is needed
to construct or certify this family.

Consequently, any sound filter based only on these features retains
exponentially many states even after erodibility, both known colors,
and the sector test. Arbitrarily many additive transition counters,
arbitrary statistics of these pair histograms, arbitrary weights or
moduli, and arbitrary joint nonlinear readouts are included. The result
concerns survivors, not an all-width count of
foreign states. It obstructs enumerating the survivors, while leaving
symbolic aggregation and general exact canonical membership open.

The construction also preserves arbitrary specified prefix and suffix
windows, at a cost of fixing the blocks they touch. If their lengths
are a,b, the number of free blocks is

    f=max(0, floor((n-b)/16)-ceil(a/16)).             (1)

Thus a+b=o(n) still leaves 2^(n/16-o(n)) indistinguishable survivors.
These are extra window values, not counters whose increments depend
on position or on a richer product automaton's evolving state.

## 1. Two blocks with the same counter data

Let R_j=(j,0^(j-1)). Define two width-sixteen root compositions

    Z_0 = R_4 || R_4 || R_4 || R_4,
    Z_1 = R_4 || R_4 || R_4 || R_2 || R_2.

Eleven ordinary sweeps give

    B_0=A^11 Z_0=(1,1,1,1,3,1,0,0,1,1,1,1,3,1,0,0),
    B_1=A^11 Z_1=(1,1,1,1,3,1,0,0,3,1,1,1,1,1,0,0). (2)

At each of the eleven positive times, both block trajectories have final
coordinate zero. The finite certificate stores and independently replays
all their local gates. Both output blocks lie in S_0 and have chi=eta=0.

Write c_s(B) for the vector of edge traversal counts when the sector
DFA reads W(B) starting in state s. Its initial state is 0 and its
aligned-sector loop state is 3. Direct finite checks give

    delta_(W(B_0))(0)=delta_(W(B_1))(0)=3,
    c_0(B_0)=c_0(B_1),

    delta_(W(B_0))(3)=delta_(W(B_1))(3)=3,
    c_3(B_0)=c_3(B_1).                              (3)

These are equalities of the full integer transition histograms, before
any counter weights, modular reductions, or nonlinear decoder are
chosen. The two physical blocks are different, so each choice records
one recoverable bit even though the feature vector loses that bit.

In aligned-pair notation put U=(1,1), V=(3,1), and Z=(0,0). The blocks
are respectively UUVZUUVZ and UUVZVUUZ. They differ by exchanging pair
positions four and six, both even, using zero-based indexing. Thus their
pair multisets agree within each parity class, and their first eight
occupancies agree exactly. Concatenating sixteen-cell blocks preserves
this global pair-position parity. The final tail is common as well.

## 2. Why independent substitution preserves erodibility

For any balanced Catalan words u,v, if the final coordinate of A(u)
is zero then

    A(u || v)=A(u) || A(v).                         (4)

The internal sweep of u leaves zero at the boundary. The next gate
has left input zero and is inactive; the suffix then undergoes its
ordinary internal sweep. Applying this at each boundary proves the
same statement for any finite list of such blocks and an arbitrary
final Catalan suffix.

The eleven-step zero-terminal certificates for Z_0 and Z_1 therefore give

    A^11(Z_(b_1)||...||Z_(b_k)||T)
      =B_(b_1)||...||B_(b_k)||A^11(T)                (5)

for every bit word b and every Catalan tail T. This is an exact global
sweep identity, not an approximation by independent subsystems.

Every concatenation of roots is erodible by the proved
[root-append theorem](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).
When T is a root composition, the left input in (5) has c=0. Ordinary
sweeps preserve c, so the right side has c=0. This avoids the false
assumption that arbitrary erodible blocks can be concatenated safely.

## 3. The canonical comparison at every even width

Write n=16k+r, where r is even and 0<=r<16. Let

    T_r=R_4^floor(r/4) || R_2^((r mod 4)/2),
    Y_r=A_r^11(T_r),                                (6)

with empty tails allowed. Define

    X_b=B_(b_1)||...||B_(b_k)||Y_r.                  (7)

Every X_b is Catalan and erodible by (5). The all-zero bit word is
canonical, because three sweeps from O_n give

    A_n^3 O_n=R_4^floor(n/4)||R_2^((n mod 4)/2).

Equation (5) then proves X_(0^k)=A_n^14 O_n. The tails require only
the eight fixed widths 0,2,...,14; the certificate includes their
eleven-step traces. No period of width n is used.

The block and tail sectors are aligned. The block colors are zero by
their first four entries, so the whole word has chi=eta=0. The first
coordinate is one, giving root-marker zero for n>=16. The final
coordinate depends only on Y_r, or is zero when the tail is empty.

Equation (3) makes the complete DFA histogram independent of b:

    c_0(B_0)+(k-1)c_3(B_0)+c_3(Y_r).                (8)

The final DFA state is equally independent of b. All 2^k choices are
distinct, proving the theorem. More generally the same feature collision
holds for any deterministic base automaton satisfying the two block
histogram identities (3), with its own initial and loop states. It is
a sufficient certificate, not a classification of all architectures.

## 4. Windows and randomized filters

To preserve the first a and last b occupancies, set every block touching
either window to B_0. Exactly the blocks with indices

    ceil(a/16) <= i < floor((n-b)/16)

remain free. The fixed tail is unchanged. This yields (1), including
overlapping windows, where the free count is zero. A decoder given
these window values in addition to all previous features still receives
identical data on the entire remaining family.

Randomization does not create information absent from those data. For
any randomized filter whose decision uses only the listed features and
random coins, every family member has the same acceptance probability
as the canonical comparison. If that probability is at least 1-delta,
the expected number of retained family members is at least

    (1-delta) 2^f.                                  (9)

This uses linearity of expectation, not independence between filter
stages or candidate decisions. A filter with no false negatives retains
every family member almost surely. The same reasoning applies to any
joint readout or cascade restricted to these data.

## 5. Scope of the result

This closes the erodibility/color gap for the **survivor-enumeration**
obstruction of this counter architecture. The previous
[two-loop collision family](sector-counter-collisions.md) consisted of
certified foreign states of color chi=1 and was removed by a known filter.
The new construction survives every listed promise, but does not prove
that all nonzero bit words are foreign. One cannot subtract the canonical
contribution without further information about the canonical period or
the family's intersection with that orbit.

Exact and approximate score/clock exclusions require a certified foreign
collision at the width in question. Finite orbit checks can supply those
at selected widths; they do not by themselves give an all-width score
obstruction. Likewise, symbolic counting of this explicit family is
easy, but it is not a canonical counter. Neither return durations nor
the missing membership distinctions are supplied by the construction.

Order-sensitive state refinements, counter feedback, extra invariant
features, and symbolic aggregation with an exact correction remain open.
No subexponential pulse-counting algorithm follows.
