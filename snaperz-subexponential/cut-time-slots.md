# Many reflection centers on either side of the root radius

For n>=2 the packed root is fixed by [contact reflection](reflection-bridge.md)
F and lies n-1 ordinary sweeps from the nearest terminal in either
direction. Call this distance the radius of a nonterminal F-fixed
word with terminal visits.

The following strengthen the [center construction](cut-time-centers.md).
All the families in the three statements are erodible, belong to both
root colors and the sixteen-cell suspension, and at even width satisfy
the native sector condition.

1. At all sufficiently large n there are Omega(R^n) centers of
   radius greater than n-1, where R is about 1.21061. Even at one
   common radius there are Omega(R^n/n) such centers.
2. At every even n>=142 there are at least 2^floor((n-100)/42)
   centers at a common radius **less than n-1**, of size n/2+O(1).
3. At width n=128d there are at least binom(8d,4d)/4^d centers
   of radius n+4d-1 whose two exterior histories agree throughout
   the whole gap, including the terminal visits. The observed sites
   are the first n/4 and the last n/32.

In particular, the first statement gives exponential growth of the
number of *distinct reversible orbits* even within the stated
promises. On each orbit F reverses the action, so at most two of
the centers can belong to it. On the canonical orbit the root
already accounts for one of these. These are counts of candidates,
without identifying the canonical opposite endpoint.

## 1. A binary schedule with no search for admissible positions

Use the [peak notation](cut-time-peaks.md). For a length-n schedule
q on the alphabet {0,2}, simultaneous admissibility and validity over
the empty word hold **exactly** when the positive positions i satisfy

    i = 3 modulo 4,      i <= n-5,                           (1)

with indices starting at zero. Every such q satisfies rho(q)=q.
In particular at mass 2r the exact number is

    binom(max(0,floor((n-4)/4)),r).

To see this, write B=A² and C=1300. Suppose the prefix constructed
up to a successful positive hold is w. It is aligned, ends in C
and B w is nonterminal. This is also the starting condition on the
empty word, omitting the assertion about C. If j cells are appended
through the next positive hold, an odd j leaves the last one
terminal on the first sweep. For even j both sweeps factor because
B w ends in zero. On the appended all-one word O_j, B produces
copies of C and a final 11 precisely when j=2 modulo 4. Thus a
successful hold needs and suffices to have j=0 modulo 4.
After success, the new word ends in C. Its next B step cannot be
terminal by the [native boundary rule](cut-time-native.md#2-one-positive-hold-and-the-first-lifts),
since both B C and B(11 || C) end in zero. This proves the
induction. Strict parking after removing the final two zeros is
now exactly the last-position condition. Each packet 20 sees an
odd reflection phase and so is fixed.

For this or any later admissible, valid, self-reflected schedule
of even mass s define

    P = Gamma(q),        M = I^(s/2) P,        Y = U((),q).

The peak formulas give Y=A^(n-1) P, A^s F P=P, and an exact gap
2n+s-2 from F Y to Y. Hence F M=M and the radius is n+s/2-1.
Distinct choices at one mass give distinct peaks by invertibility
of the tail triangle, hence distinct centers. Different masses
give different radii. All Y are erodible by extension and sweeping.
For even n our positive holds end in the aligned sector, followed
by an even number of appended ones. Sector membership of the orbit
follows. In the constructions below all positive indices are at
least 19 and n-s>=17. Thus P starts with (n-s,0^16), giving the
[section and color promises](section-prefix-recognizer.md).

In particular, restricting (1) to i>=19 already gives
2^floor((n-20)/4) schedules at all n>=24. The all-zero schedule
accounts for the root.

## 2. Add a third choice according to a residue

One can improve the base in that count by allowing selected waits
of four. The construction keeps an even-width prefix w of U, of
width m, with B w nonterminal. Let s be the total mass of the
schedule so far. Start with sixteen zeros, so w=O_16, and keep

    phase = m + s/2 modulo 3.

Reserve six terminal padding zeros. While at least eight further
cells are available beyond this reserve, choose a continuation
as follows.

* Four zeros are always allowed. The new word ends with O_4 and
  B sends that terminal block to C, so the invariant holds.
  The phase increases by one.
* The four letters 0002 are always allowed by section 1. The
  phase increases by two.
* At phase one, 0004 is also allowed. Indeed after the first two
  sweeps we have a word ending with C, so the next two sweeps
  succeed. Call the resulting word v. Append two zero waits
  if B v ends in one, four otherwise. The new B-output ends in C
  in both cases by the native boundary rule. This choice costs
  six or eight cells, and the new phase is zero or two respectively.

Finally pad the schedule by zeros to length n. Each packet of
mass four is followed by enough zeros for the separated packet
rule. At its position i=m+3 it sees reflection phase

    1+2i+s = 7+2m+s = 3 modulo 6,

which fixes 4000. This phase formula follows by adding the packet
masses to twice the number of preceding cells in the separator
identity. A mass-two packet is still fixed at every odd phase.
All schedules are admissible and self-reflected. Total wait is
at most two thirds the number of cells added after the initial
sixteen, so the head bound in section 1 holds for n>=22.

Distinct choices cannot merge. At the first differing decision,
the fourth letter differs, and the deterministic padding following
a 4 depends only on the prefix up to that letter. With k cells of
remaining budget, excluding the reserve, let a(k) and b(k) be
uniform lower bounds for the number of continuations in phases
zero or two, and phase one respectively. Use one for both at
0<=k<8 and thereafter take

    a(k) = a(k-4) + b(k-4),
    b(k) = 2 a(k-4) + min(a(k-6),a(k-8)).

Let x>2 be the positive root of x³-x²-2x-1=0 and put R=x^(1/4).
The two sequences R^k and (x-1)R^k satisfy these same recurrences,
using the smaller exponent k-8 in the minimum. Multiplying them
by a sufficiently small fixed positive constant and inducting
gives b(n-22)=Omega(R^n). Here log_2 R is about 0.27573.
Removing the root and grouping by total wait proves statement 1.

## 3. Short radii at every large even width

For even n>=142 let l=floor((n-100)/42), m=n-42l. Then
100<=m<=140. Set r=(16-m) modulo 21 in the range from 0 to 20.
Use the binary schedule at width m with positive positions

    19,23,...,19+4(r-1),

empty for r=0. The final index is at most 95, so (1) holds.
The native interval from F Y to Y has paired gap H=m+r-1,
congruent to 15 modulo 21. Apply the
[two equal-length extension choices](cut-time-transmission.md#4-native-extensions-of-widths-six-and-twelve)
l times. They act identically on the two reflected endpoints,
so the new endpoints are again F-images of each other and the
midpoint is F-fixed. Its ordinary radius is

    H+21l = n/2 + m/2 + r - 1 < n-1,

since 21l>r. All extensions preserve erodibility and the native
sector. They preserve the first seventeen cells of Y, and hence
the section promise by [prefix recognition](section-prefix-recognizer.md).
The colors also follow from [native erodibility](color-floor-profiles.md).
For the common radius the 2^l distinct terminal words give the
same number of distinct midpoints.

## 4. Two exterior histories

Take n=128d. Place r=4d positive letters among the 8d positions

    84d+3, 84d+7, ..., 116d-1.

Write s=8d, m=116d, h=4d, H=n-s=120d. By (1) every choice works.
We detail the history argument because the number of bits needed
on the right can be reduced from the arbitrary suffix estimate.

Align time zero at P. Through the whole gap, from -(n+s-1) to n-1,
the first 32d cells agree with those of the packed root of width H
evolved for the same times. Indeed the schedule packets 20 appear
as 11 in K, since they are at odd indices and have separating zeros.
Through either the forward or inverse root ramp they leave the
first 84d cells unchanged relative to that root, up to 84d steps
in either direction. On the forward side the positive run then
keeps those cells unchanged until H-1 steps. This follows directly
from the [prime ramp and inverse separation](cut-time-centers.md#2-left-histories).
A further step costs at most one common cell by the one-cell
dependence bound on the right, in either direction. There are at
most s such steps forward and at most n+s-1-84d=52d-1 backward.

For the last h sites in forward time, the ramp keeps these entries
independent of the choices through H-1. The remaining s sweeps
are covered from Y by the inverse light cone since Y ends with at
least n-m=s+h ones. In inverse time use the
[drain calculation](cut-time-centers.md#3-right-histories). Its
distinguished pile after the first inverse sweep has value H-1
and left word 1. A hold increases the pile by one and acts by I
on the left. An advance decreases the pile by one and applies

    J(x) = I(x || 1)

to the left word. For each q entry take that many holds followed
by one advance. Through the first m entries there are enough units
since H-m=h. The rightmost h entries remain zero by the untouched
padding. At inverse time 1+s+m the full word is

    x || (n-m-1) || 0^(n-m-2),
    x = E(w || 1),        w = U((),q[:m]).

Here E=I F. Indeed before processing an entry with constructed
prefix v the left word is E(v || 1). The holds give E of the
updated prefix by reversal, and J appends the next one in E
coordinates. All remaining actions are advances until the pile
becomes one. Through the next h-1 advances the last h sites are
still zero, since the pile then has value s>=h+1.

By [singleton insertion](height-queue.md#3-the-delayed-inverse)
the last h entries of J^(h-1)(x) are determined by the first
h reverse-erasure bits of x. Every later advance updates the last
h entries using just those h. This suffices to recover the complete
right history, as the pile value and the padding are known.

The required reverse bits are the h forward deletion bits of
w || 1 by the [erasure reflection](reverse-erasure.md).
They are determined by the h forward deletion bits of w by one
singleton queue. Since w is aligned, its first bit is zero and
subsequent bits occur in equal pairs. To check the pairs, after
the first sweep the word is staggered. A pair of sweeps with no
deletion returns to that sector. If the first produces a terminal
aligned word v || 11, dropping the last one leaves v || 1. Its
sweep is A v || 1, and the second drop again leaves a staggered
word. The empty word supplies zeros forever.

There are therefore only h/2=2d bits to store. Taking a largest
class of these tags proves statement 3. This is an existence
argument for the large class. The [code](cut_time_slots.py) computes
a tag or constructs a chosen schedule, with an explicit enumerator
for small checks. Run `python -m unittest test_cut_time_slots`.
