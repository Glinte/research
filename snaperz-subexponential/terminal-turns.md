# Counting on a path of short terminal moves

Take n≥2 and d=n−2. The [counter](terminal_component.py) adds
two nonnegative integer weights per vertex on **one path**. There
are two edge rules, each an involution. Taking either edge or
computing the weights uses O(n²) coordinate work, with no orbit
search or long terminal wait. The sums are the packed period and
the number of terminal visits. At even widths only one of the
two sizes of vertex is needed.

    from terminal_component import packed
    print(packed(16))
    # {'period': 466, 'epsilon': 0, 'pulses': 451, 'visits': 2, 'vertices': 44}

The [two-terminal-section reduction](peak-gap-pair.md) already
gave a path at one smaller dimension. Its edges needed first
return queries, sometimes taking almost a whole lap. Here the
turns in each such wait are explicit. Each interior turn can
also be represented by two positive integers, a smaller terminal
state whose next visit is close, and a word acted on independently.
The period weight is between 1 and 3n−4. **Listing every vertex
therefore still costs at least p/(3n−4)**. Any large speedup
with this representation would have to count vertices in groups
or bound their number on the packed input.

## The two moves for a single gap

Use the ordinary sweep A, inverse I, [particle retiming](family-reversal.md)
D, [reverse erasure](reverse-erasure.md) M and E=I^r D on a
width-r Catalan word. Let K(a,y)=(a,I K y), U its inverse, and put

    ρ = U A D K.

This is the involution of the [even rank cut](cut-time-pair-path.md).
All maps include empty. A word is parked if every suffix has mass
at most its width. Its deficit is width minus mass. The maps U,K
preserve parking by the gate bounds, and D does by its
[forest decomposition](reflection-fixed-points.md). Thus ρ acts
on parked words of every fixed length and deficit.

A **turn** of size d is a pair (z,c) of Catalan words of total
width d. Let m=|c|, let a be the head of c or zero at empty, and
require

    A z, ..., A^(a+1) z all end in zero or are empty.           (1)

The first move is

    F(z,c) = (E A^(a+1) z, (a,ρ(c[1:]))),                      (2)

using empty for the second output at m=0. It is an involution by
time reversal. It preserves (1) because the terminal bit of E x
is that of A x. The a+1 tests on the new left word are therefore
the same tests in reverse order.

To **read** a turn, start at z and undo M with the following bits
in left-to-right order,

    0 (0^c_0 1) (0^c_1 1) ... (0^c_(m−1) 1).                 (3)

For 1 append a singleton. For 0 sweep by A, requiring the result
empty or ending in zero. If all instructions succeed, the turn
is **external**, labelled by the result u. Each Catalan u of
width d labels exactly one external turn. Indeed the reversed
instruction word is Dyck followed by 0, so [first release](terminal-release.md)
gives the unique inverse, denoted enter(u). Its physical meaning
is proved below.

For a failure, take k to be the index of the failing group, zero
based. By (1), 1≤k<m. Use the values

    P = word just after the k-th append,
    s = number of successful zeros in group k,
    i = 1 + sum(c[:k]) − k,        j = c_k − s,
    Y = c[k+1:].

P ends in one. Its first positive forward terminal visit is exactly
at s+1. The second move on such **internal** turns is

    (P,i,j,Y) ↦ (E A^s P, j,i, ρ Y).                          (4)

The terminal clock s stays unchanged. Indeed for 0≤h≤s+1 the
terminal bit at h from E A^s P is the bit at s+1−h from P.
By construction s+1≤c_k≤d. Evaluating (4) thus needs only a
short ordinary power on its left side.

### Why these are complete coordinates

Take *any* nonempty terminal Catalan P with first positive
forward return at s+1, positive i,j, and parked Y with

    |P| + |Y| = d−1,       deficit(Y) = i+j+s−2.              (5)

These conditions are necessary by the read rule. In particular P
has length |z|+k and the suffix Y starts at surplus i+j+s−2 in c.
To invert the coordinates, run M on P until the first excess i
of zeros over ones. This comes within 2|P|+i bits by padding
zeros at empty. Write the bits as

    1 0^e_1 ... 1 0^e_k.

The initial bit is one, so k≥1. Let z be the residual. Then

    c = (e_k−1, e_(k−1), ..., e_1, j+s) || Y.                (6)

The k entries through e_1 have sum k+i−1. For each of their
nonempty prefixes of length b, the last b runs in the bit word
contain at least b+1 zeros. This follows by cutting immediately
after the one preceding those b runs of zeros. The excess just
before that one is below i. Thus c satisfies the prefix bounds
up to the new entry j+s, and (5) completes the Catalan check.
Reading (3) now reaches P just after k appends. It fails as
prescribed after s more zeros. Conversely the positive prefix
bounds on the original code give exactly this first-excess
property in the reverse read. This proves bijectivity. The
calculation also works for k=1, when the list e_(k−1),...,e_1
in (6) is absent.

## Following the turns in one terminal gap

Start at u || 11 and count inverse ticks to the next terminal
one. Start the graph at enter(u). Use F, then read the result.
Exit at an external turn. At an internal turn use (4) to get
the next input to F and repeat. On each **result of F** add

    b(z,c) = 3m+2−a                         external,
             2k + sum(c[1:k+1])             internal.           (7)

Then the total is the exact gap q. The exit label u' determines
the physical endpoint E(u' || 1) || 1. In particular, if the
first reflected turn is external the [first-release lower
bound](terminal-release.md) is exact. Otherwise there is at least
one later attachment and the bound is strict.

Here is a direct proof. A last prime is born at the first tick
and its length may grow further. Call the first release after its
birth, or after any later growth, a turn. Consecutive releases
without any intervening growth give only one turn. Immediately
**before** such a release at time t the physical state associated
with a turn w=(z,c) is

    z || P₀(A(1 || v)),        v=K c,                        (8)

where P₀ encloses one prime. Just after release it is
B(z) || P₀(v), B(z)=I(z || 1). For the first turn, (8) at
t=m+1 follows from the first-release formula, since the right
word immediately before losing a singleton is A(1 || v).
The proof that the next turn again has form (8) with (1)
will follow from (6).

### Reading a reflected turn up to failure

For clarity denote the input to F by (z₀,c₀) and its result by
(z,c), so that z₀=E A^(a+1) z and v=K c₀. If v is nonempty
define

    L(v) = (v_0, U D(v[1:])).

In these coordinates L(v)=c since D I=A D. With no attachments,
the release and wait bits of the inner word v are

    (0^c_1 1)...(0^c_(m−1) 1) 1.                            (9)

Indeed each positive residual head after v_0 gives a wait,
subtracting a unit there after I. A zero gives a release and
removes that residual head before applying I to the rest.
These are exactly the [drain operations](frontier-retention.md).
After those m−1 releases there is a singleton with one final
release. Equivalently, if the current L word is (h,b,T), a wait
changes it to (h+1,b−1,T), and a release at b=0 gives (h−1,T).

After the initial a+1 zeros of (3) the E image of the read word
is z₀. After the first append it is B(z₀), using
E(x || 1)=B(E x). This accounts for the release at (8).
Every further successful zero of the read corresponds to applying
I to the actual left word, which ends in zero by the terminal
identity for E. A one corresponds to B again. Thus (9) describes
the exact physical steps until the first failed zero.

On success the left word before the final release is E u', so
the endpoint is B(E u') || 1 as claimed. The time after (8)
through that visit is 1+2m−a by (9). At m=0 there is only
the initial zero of (3), u'=A z, and (8) directly releases to
B(z₀) || 1, giving the same formulas.

### What the failed zero does

Suppose (3) fails with data (P,i,j,Y). Just before the failed
zero, the actual left word is P'=E A^s P and ends in one.
The current inner word y satisfies

    L(y) = (i+s, j, Y).

This follows by counting k−1 further releases and
sum(c[1:k])+s waits since the first release. Write y in the
[head and run coordinates](terminal-release.md#an-update-by-prepending-the-arrival-counts)
as (h,J^j(0,K T)), where h=i+s. Then T=ρ Y. Indeed
D J^j adds j units to the head after applying D, and
U(j,D K T)=(j,ρ T), giving the last two fields of L(y).

The failed zero is an attachment. Use the first-release rule
on the current left word P' with target excess j. It reads

    1 0^f_1 ... 1 0^f_r,

and leaves z'. The new inner code on the next release is

    (f_r−1, f_(r−1), ..., f_1, i+s) || ρ Y.

This is exactly (6) applied to (4). In particular the new turn
satisfies (1). There is no intervening release after this
attachment until that turn, so the construction cannot skip
a terminal visit. Finiteness of the actual return proves
termination without assuming a bound on the number of moves.

Before the failure, k releases and sum(c[1:k])+s waits have
elapsed since time t in (8). Reaching the next pre-release time
takes a further j+r ticks. Its inner width m' differs by r−k.
Thus the increment of **t−m** is 2k+sum(c[1:k+1]), as in (7).
Initially t−m=1. At the final turn the elapsed time still due is
1+2m−a, so the last weight is 3m+2−a. This proves the total.
For internal turns (5) also gives the symmetric expression

    b(z,c) = 3m+2−a − (2|Y| + mass(Y) + 4).

The subtracted term is the same at both ends of (4), while the
base 3m+2−a is the same at both ends of (2).

## The whole packed component

Use one copy of the turns of size d and, for d>0, a lower copy
of size d−1. Use (2) as the first matching on both. Use (4)
as the second matching at internal turns. Complete the second
matching on external labels as follows.

* At a top label u let y=E u. When y is empty or ends in zero,
  pair u with I y at the top.
* Otherwise pair u with the lower label y[:-1]. Thus every lower
  label w goes to E(w || 1) at the top.

These are disjoint pairs, with loops allowed. For the first
case E I y=A u and this ends in zero exactly when y does, by
the terminal rule for E. The packed starting vertex is
enter(1^d) at the top. It is fixed by (2), since z is empty and
c is the packed root (empty at d=0). Starting with the second
matching, alternate until the next edge fixes its source. This
lists the component once, including both endpoints. In fact
each vertex has at most one edge of each type, and the starting
vertex has only one possible nonloop edge. The singleton case
works too.

Write e=1 on external turns and e=0 on internal turns. Use
the following vertex weights.

| Copy | Period | Terminal visits |
| --- | ---: | ---: |
| Top | b | e |
| Lower | b−e | b−e |

For the proof use the [two terminal involutions](peak-gap-pair.md)
H=E T₁ and Q=T₂ E on width d. A Q edge from u has target u'
above and time q−1. Indeed the inverse gap from u || 11 has
penultimate state (E u') || 20. The forward transition from
that state to u || 11 takes q−1 ticks, so T₂ E u'=u.
This also gives the width-zero convention Q(empty)=empty
with weight one.

For H, start the inverse terminal gap at (E u) || 1. Its endpoint
is H(u) || 1 by the [terminal reflection](canonical-membership-counting.md)
K₀(x || 1)=(E x) || 1, with K₀=I^(n−1) D at width n.
Its duration is the weight of H at u. At y=E u empty or ending
in zero, H therefore just takes the quick top edge of duration
one. Otherwise H is the passage through the lower copy, with
weight the entire lower gap from y[:-1].

Consequently the top external labels of the component are
precisely the old H,Q component from 1^d. The old period is
the sum of one H and one Q duration per label. This counts
nonloop edges twice and each loop once. The H durations alone
count terminal visits. To see the weights after expanding, within
one copy each gap reads b on the output side of every F it takes.
Traversing back from the other external label reads b on the
other sides. If the two labels coincide, the traversal turns at
a fixed edge and already reads every vertex once, including a
fixed vertex of F just once if present. Equivalently, two reads
of the same output vertex would reconstruct the same past all
the way back to the unique external starting label, since the
two moves are involutions. Thus summing over the gap starts
in this copy counts every vertex in these passages exactly once.

At the top subtract one per external label for Q. H contributes
one per top external label plus the excess over one of every
lower gap, which is b summed over the lower copy minus one per
lower external label. The table follows. At n=2 it gives period
two and one terminal visit directly. For n≥2 use the parity of
the terminal total to obtain epsilon, then (1+epsilon)p−n+1.
At even n every top external label is aligned or empty, since
it represents a [native terminal pair](paired-erasure-clocks.md)
of the packed trajectory in one of the two reflected coordinates.
Its E image is staggered or empty. No lower vertex is visited.

## Checks and cost

Each read uses at most 2d+1 bits, each involving at most one
width-O(d) sweep. The first-excess conversions, reflections and
triangles likewise use O(n²) coordinate work by the diagonal
formula for D. The path only needs O(n) coordinates, in addition
to O(n)-bit totals. Every weight is at most 3n−4 and the
period weights are positive. Counting S vertices takes
O(n² log(n+1) S) bit work from n including construction.

Run `python3 -m unittest test_terminal_turns test_terminal_component`.
The [edge tests](test_terminal_turns.py) enumerate both coordinate
systems at sizes through eight, including turns outside the packed
component. They check the first failure and every pre-release
time in the gaps, both terminal edges through size nine and
packed returns through width 24. The [path tests](test_terminal_component.py)
check both matching rules, the enumeration without duplications
through width 25 and both totals through width 27. The separate
[gap implementation](terminal_turns.py) also exposes individual
returns, the first-failure links and their costs.
