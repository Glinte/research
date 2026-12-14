# An unconditional bound for the section mask and its first extensions

Use inverse time on the packed lap at width n and cyclic indexing.
Write \(N(W,k)\) for the number of distinct k-words of W,
\(U_r=(u_1,\ldots,u_r)\) for the simultaneous
[charge words](rank-clock-charges.md), and
\(M_r=[x_{r-1}>0][x_r>0]\). Use a row of this table throughout.

| Case | m | Lower base a | Upper base z | Extra bits e |
|---|---:|---:|---:|---:|
| General | 1 | 1.42968412400 | 1.42968412405 | 32 |
| Native even | 2 | 1.25240900607 | 1.25240900610 | 16 |

**Packed upper bound.** For every k and \(n\ge18\),
\[
              N(U_{17},k),\ N(M_{17},k)
                       \le \operatorname{poly}(n) z^k.          \tag{1}
\]
For \(n\ge20\) the same holds for \(U_{19}\) with base
\(z 2^{e/(466+m)}\). These estimates also hold for the
simultaneous readings of the first r piles and \(M_r\), for
\(r=17,19\) respectively. The constants are absolute. For
example the site-17 bound at \(k=2n\) in the native case is
below \(2^{0.65n}\) for sufficiently large n.

**A limit on the local argument.** Pool k-words from complete
Catalan trajectories through the sixteen-zero section, of a
common width \(n=3k+72\) or \(3k+73\). In the native case
use only even k, the first width and trajectories in the
alternating sectors. For both \(M_{17}\) and \(u_{17}\) alone
the limsup of the k-th root of this count is at least a.
In particular arbitrary legal section inputs allow almost the
whole exponential rate in (1). The construction varies the
initial row and makes no packed-orbit assertion. The upper
bound is still exponential, so a subexponential counting result
would need further restrictions.

## A list of hole gaps

Use the [section code](rank-charge-seventeen.md). At visits
\(S_j\) the head is \(16+c_j\), followed by sixteen zeros.
Set \(c=c_j, b=c_{j+1}, D=466+b, A=450+b\), using offsets
relative to \(S_j\). The mask from offset 16 to offset
\(D+16\) exclusive reads
\[
                      B_j\,1^{b-1}\,0^{32}.
\]
B has 435 bits and its last bit is the next B's first.
The holes \(z_1<\cdots<z_s\) are the zeros of B, with
zero-based offsets. All c's and hole offsets are multiples
of m. The **gaps** are the successive differences in
\[
                         -c,z_1,\ldots,z_s,434+b .             \tag{2}
\]
Every gap is at least two. The indicators of gaps equal
to two have period two, including both end gaps.

Indeed a hole inside B has site 16 occupied with pile at least
two by the Catalan bound. Site 17 therefore becomes positive
next tick. The last drop at A also has site 17 empty, so
the last gap is at least two. At a hole its incoming pile
is the preceding gap minus one. This follows since the
pile at 16 starts at c, grows by one per collision and
resets to one at a hole. The newborn site 17 lasts for the
following gap minus one ticks with 16 continuously present.
It sends its birth pile minus one to site 18 at its drop.

For two successive holes in B, site 18 at the start of the
**second** newborn run is thus positive exactly when the
gap before the first hole exceeds two. Its support persists
across the intervening empty tick of 17. This same positivity
holds exactly when the gap after the second hole exceeds two.
That proves the rule, an instance of the
[ordinary episode identity](rank-gap-return.md) with the two
section endpoints made explicit.

## Counting sections by length

Call a list regular if every gap in (2) is at least three.
Label a visit by a type using its excess and the first bit p
of its B. The last bit of the preceding B is also p.
The margin h is the **minimum permitted offset of an interior
hole** measured from that endpoint in a regular list.

| Case | p | Excess | h |
|---|---:|---|---:|
| General only | 1 | 1 | 2 |
| Both | 1 | 2, then steps of m | m |
| Both | 0 | \(2+m\), then steps of m | \(2+m\) |
| Both | 0 | 2 | no regular list |

Excess one with a zero endpoint is impossible by (2).
For p zero, the endpoint itself is a hole. The next one must
be at least three ticks away. For p one the first hole must
be at least three from the virtual endpoint in (2). The same
calculation applies at the other end.

For types i,j the number \(L_{ij}\) of regular B words is
zero if either margin is missing. Otherwise it counts subsets
of the multiples of m from \(h_i\) through \(434-h_j\),
separated by at least three. In a half-open interval of length
w beginning at a multiple of m this count satisfies
\[
             f(w)=f(w-m)+f(w-m-2),\qquad f(w)=1\ (w\le0)
\]
by excluding or choosing the first position.
Thus \(L_{ij}=f(435-h_i-h_j)\).

For an upper matrix H add the following allowance to L.
For each fixed pair of endpoint bits count all B words with
internal gaps at least two and the period-two rule on
**internal** gaps. Start at the first hole, appending holes
in increasing order while remembering the last two gap flags.
Include the all-one word. Subtract the count with all internal
gaps at least three, given by f using margins m at a one and
\(m+2\) at a zero. This difference covers every list with
an internal gap of two. If only an end gap is two, the
period-two rule forces at most two holes. Add 100000 to
cover all those words since \(1+435+\binom{435}2<100000\).

For a base v multiply each row i by
\[
                  w_i(v)=\sum_{c\text{ of type }i}v^{-466-c}.
\]
Use a single term for a fixed excess and a geometric sum
otherwise. The [certificate](rank_section_capacity.py)
checks by exact rational arithmetic that

* at \(v=z\), the weighted H sends a positive vector strictly
  below itself componentwise,
* at \(v=a\), the weighted L with the last type deleted sends
  a positive vector strictly above itself.

The vectors are generated by ten rounded iterations. Only the
final inequalities are used, so rounding has no effect on the
validity. For the upper bound the sum of weights over all
finite paths converges by geometric comparison. Thus the
number of labeled paths of total cost
\(\sum (466+c_i)\le k\) is \(O(z^k)\).

Supply a window's initial offset, its two partial sections
if present and its first complete section if present. The
remaining complete sections have total cost at
most k, since each cost equals the duration of the preceding
complete section. A bounded number of extra letters on the
right handles the [charge lookahead](rank-charge-seventeen.md#recovering-the-charges).
Every separately supplied letter costs at most \(n2^{435}\)
possibilities. This proves (1), including partial sections of
arbitrary length. The section data give the physical prefix
through site 16 too, since the incoming mask at 17 and the
known left support advance the pile at 16 from its birth.

## Two more sites with one shared allowance

Suppose supports are known through site \(r-1\). Given an
initial pile there and one initial support bit at r, infer
the support at r while advancing the pile at \(r-1\), using
also its left neighbor's pile. On a drop the new right
support is the indicator that the dropping pile exceeded one.
An empty site preserves the right support. With both
\(r-2,r-1\) positive the right bit is exactly next support
at \(r-1\). Hence the only unknown bits are on positive
ticks of \(r-1\) following another positive tick there, with
\(r-2\) empty **on both ticks**. Indeed a positive left
neighbor would have persisted. At native width a bit is
already forced to one when r plus time is even.

Apply this first at 18, then 19. Supply initial piles and
one extra tick of the input if needed. Site 16 is empty
on \([A+1,D+16)\), a run of 31 ticks. If the last bit of
B is one then 17 is positive there, costing at most 30
unknown bits at 18. Every zero at 17 is isolated near this
join. If the last bit is zero, 17 is absent on
\([A,D+16]\), a run of 33 ticks. This costs nothing at 18
and at most 32 unknown bits at 19. All other zeros at 17
are isolated. Thus the two sites **together** cost at most
e bits per join, using parity in the native case. At most
\(k/(466+m)+O(1)\) joins matter. The resulting fluxes
determine the charges with at most \(n+1\) choices per site
for the last clipped collision count, proving the extension.

## Realizing every regular path

Use loops beginning and ending with \(p=1,c=2\). Each step
chooses a regular B and the prescribed allowable excess.
The weighted L comparison implies that the sum of loop
weights diverges at a. Indeed the matrix has all entries
positive. Attach one edge from the chosen starting type
and one back to it to every path. On the first added edge
restrict the departing excess to two, at fixed positive cost.
The total cost k of a loop equals its total tick
duration since the end excess equals the initial one.
Consequently the limsup of the k-th root of loop counts is
at least a.

Here is an explicit realization on one Catalan row per loop.
Set \(S_0=0\) and place the successive section times using
their durations. Mark a set J of ordinary ticks by including

* \(S_j+16+z_i\) for every **nonzero** hole offset,
* \(S_j+A\) for the final drop of each section.

The marks have gaps at least three. At a zero initial bit
the hole is already present from the preceding drop, so no
extra mark is included. Use head 18 followed by sixteen zeros.
At sites \(17+t\), \(0\le t<k+18\), put
\[
               0\text{ if } t\in J,\qquad
               3-[t-1\in J]\text{ otherwise}.
\]
Append a zero, one pile making up the required mass n, and
zeros to width n. Use \(n=3k+72\), adding one only to make
the general example odd when needed. The mass before the
makeup pile is \(3k+72-4|J|\). Each hole and following two
cells have mass five, and the long margins at both ends
make the prefix inequalities hold including the appended
zero. At native width every marked tick is even, giving
pairs \((0,2)\) among ordinary \((3,3)\) pairs. The makeup
pile is even and is paired with the preceding zero.

### Motion of the holes

Off the left boundary use the
[rigid zero calculation](ring-transport.md). Through the
required cone, at sites \(i\ge18\) there is a zero at tick t
exactly when \(t+i-17\in J\). The adjusted label at a positive
site is its pile plus the indicator of an empty left neighbor.
It stays at least two. To verify propagation, an isolated
zero with positive adjacent piles a,b and positive next
neighbors updates the triple by
\[
                         (a,0,b)\longmapsto(0,a-1,b+1).
\]
Here \(a\ge2\), and the new middle label is a.
Elsewhere positive sites persist and recover their adjusted
label when their left neighbor is absent. Distance three
between zeros suffices.

At the boundary it therefore suffices to check that site
17 is positive two ticks before each mark and has pile at
least two one tick before, with 16 then positive. These
conditions allow a zero at 19 to reach 18 and then 17.
An extra absence at 17 between marks leaves 18 positive
with its label at least two. The checks can be made jointly
with this propagation by induction on ticks.

Indeed the left section response from a start with given c
is fixed through offset 451. On the first 16 ticks, 16 is
empty and the support of 17 persists. In B, 16 stays
positive. Every marked hole resets its pile to one. Each
hole including a zero initial bit supplies 17 with at least
two units at rebirth, by the preceding gap in (2). With
16 present, 17 keeps its pile until the next moving zero.
At the first section it starts positive with pile three.
Thus the specified B occurs, and the absence of further
marks until A gives the prescribed drain length. More
explicitly from offset 451, 16 has a positive left neighbor
and remains occupied precisely until it drops at A, as in
the [section response](rank-charge-seventeen.md#a-delimiter-visible-in-the-collision-bit).
The next section is then at \(D=A+16\).

If the last B bit was zero, site 16 has pile one at A and
17 remains empty until the hole at the next offset 16.
The next moving mark is at least three ticks after that
offset. Otherwise 16 sends a positive pile at A. Even if
this pile is one, it grows on the next tick since 16 is
empty and 18 occupied. There are 31 such inactive ticks
before the next B. These facts give exactly the boundary
checks above. The right padding cannot interfere by
radius-one propagation.

The mask from tick 16 for k ticks recovers the loop by
its 32-zero delimiters, with the final end known. To read
the same loop from the k charges at site 17 beginning at
tick zero, supply the initial remaining collision count
there. The [adjusted prefix recurrence](rank-prefix-input.md#exact-evolution-on-a-strip)
recovers the first seventeen piles and site-17 support.
All section starts and B words through the last return
are then known. Losing at most \(n+1\) possibilities does
not change the lower rate. This proves the claimed pooled
bound.

## Checks

The [tests](test_rank_section_capacity.py) verify the two
rational inequalities in both cases, the extended gap rule
and shared-bit estimate on packed samples through width 40,
and prescribed trajectories including both kinds of section
join and both parities.

    python3 rank_section_capacity.py
    python3 -m unittest test_rank_section_capacity test_rank_charge_seventeen
