# Repeated gains inside a rectangle of fresh factors

Consider [A and P](rank-gap-phrases.md#a-single-rectangle-and-two-cuts-near-its-right-edge).
The rectangle test A counts disjoint blocks of consecutive finished
phrases at one site, all realizing the same connected range of ranks
in a rectangle with both exterior cuts free. We can replace A by two
tests. The first uses just simultaneous occupancies of adjacent sites.
The second only needs many repetitions of **one common binary pattern**
in the rectangle, on a clock that deletes some ticks.

Use the inverse packed lap from the root, in order from 0 to \(p-1\).
This reverses outputs 1 through p, so reverse all phrase intervals
too, keeping the **original** definitions of freshness and of the
phrases. At site j use L, S and U for left, center and right support,
with exterior zeros. Let D be the largest individual factor ratio
of the words
\[
                            (LS,SU)
\]
over sites, counting ordinary factors without wrap and taking at
least one. This is a projection of \(W=(S,U,LS)\).

At \(j>0\) each tick with \(LS=0\) starts a unit. Include in it the
b immediately following ticks with \(LS=1\). There is no cut unit at
the beginning since the root has \(LS=0\). Record one bit per unit,
\[
                 E=[(L,S,U)=(0,1,1)]\quad\text{at its start}.
\]
It marks a gain of one in the center pile. Let c indicate a birth,
meaning S changes from zero to one on the step from this first
tick to the next tick. Map a time interval to all units touching
it, including partial ones.

Fix an integer \(T\ge1\). Let \(H_T\) be the same maximum as A, at
sites \(j>0\), with the following additional requirements. Take
one if absent.

* In the rectangle choose **one** interval of complete units on
  which E has period d, for some positive d.
* Each counted block touches at least \(Td\) units. Its image and
  margins of half its image length on each side, rounded down, must
  lie in that same periodic interval.
* On **each** such image including its margins, neither b nor c
  has period \(qd\) for any \(1\le q\le T\). Both marks must resist
  all these periods, even if they do so for different reasons.

**Theorem.** For an absolute constant C,
\[
                  H_T\le A\le (2nDT)^C H_T.                     \tag{1}
\]
In particular a failure of subexponential growth for A with
subexponential D forces, along some subsequence, exponentially
many disjoint fresh blocks each spanning exponentially many
repetitions of one common pattern of gains. The two marks must
both break periodicity, even at exponentially many multiples
of this period. One can choose T exponential with a sufficiently
small positive exponent in (1).

Equivalently, subexponential D, P and \(H_{\lceil 2^{\delta n}\rceil}\)
for every fixed rational \(\delta>0\) characterize subexponential
growth of the [support counter's bound](support-mirror.md#counting-from-support-words).
Indeed D is at most that bound plus an absolute constant. The
converse follows from (1) by taking arbitrarily small \(\delta\)
and using the A and P criterion. All growth questions here remain
open.

## Even widths need just the two masks

At even width the factor ratio of W is at most \(8D+1\).
In the [alternating sectors](support-alphabet.md#two-ticks-at-even-width)
call \(j+t\) even a right tick and odd a left tick. Then
\[
 S(t)=
 \begin{cases}
 (SU)(t) &\text{on left ticks},\\
 (LS)(t)\lor(SU)(t+1)&\text{on right ticks}.
 \end{cases}
\]
Indeed a positive left member has a positive right neighbor.
A zero right member stays zero on the next tick, a positive odd
right member has a positive left neighbor and a positive even
one stays positive on the next tick. The unpaired even head and
empty terminal obey the same rules. Thus a length-\((k+1)\)
mask factor, one parity bit and one final U bit suffice for k
letters of W. At zeros of S fill U backwards by persistence.
There is at most one start lacking the extra tick, giving the
claimed bound. Along even widths D alone therefore characterizes
the desired support bound.

## Two marks on a palindrome

Number the units \(0,\ldots,m-1\), using cyclic subscripts for this
identity only. Then
\[
                 E_i=E_{-i},\qquad c_i=[b_{-i-1}>0].             \tag{2}
\]
In particular the gain word after removing its initial bit is a
palindrome. This uses the packed orbit.

Apply the [support reflection](support-mirror.md#what-one-edge-sees)
at the left edge of the center. In its reflected output each
retained pair reappears in order, and a retained 01 keeps the
third bit U. Only a 10 can emit following copies of 11. It emits
a positive number exactly when the center receives a positive pile.
The reflected output starts at clock \(1-n\), since the mass
strictly left of j is n at the root. The reflected row at clock
a is the inverse row at \(1-n-a\), by the two packed ramps.
So the output reads the same lap backwards beginning at time zero.
The matching retained unit is \(-i\), and the following copies
of 11 on that side are exactly the preceding run in inverse order.
This proves (2). The head uses a different starting clock and is
unneeded since there \(W=(1,SU,0)\).

The two words \((E,b)\) and \((E,c)\) separately have binary
concatenation grammars of size \(g=\operatorname{poly}(n,D)\).
Indeed a grammar for the two adjacent masks follows from the
[factor bound](local-history.md#4-bounding-the-number-of-phrases).
On retained ticks read E as SU and emit the previous unit,
keeping its bit and length in the state. Flush the last unit
at the end. Each b is at most n since every 11 tick increases
the mass strictly left of j by one. Taking one version per input
state of each rule gives the first grammar. Reverse it, rotate
the E projection to start at unit zero and use neighboring
letters for the shifted mark in (2). More explicitly the reversed
list of b's gives c by testing positivity, and at each location
the **preceding** E in the reversed list, cyclically, gives the
required E there. This only uses one extra boundary bit.

On any interval of complete units the joint word \((E,b,c)\)
determines W with just the first S and last U supplied. At a
retained tick the next S is \(S\lor c\). During a following
11 run the center stays positive, with U equal to
\(1^{b-1}0\), then becomes empty. Indeed a positive center with
positive left neighbor keeps that neighbor positive and becomes
empty exactly when U is zero. At retained ticks with positive S
use E for U. Finally fill U backwards through zeros of S by
persistence. The [checks](rank_gap_signal_tests.py) verify (2)
and the decoder through width 24, including all complete unit
intervals through width 10.

## Counting inside a single rectangle

Fix a maximizing family for A. At the head the disjoint fresh
intervals are already bounded by \(\operatorname{poly}(n,D)\)
by [phrase counting](rank-gap-phrases.md#phrases-pooled-across-sites).
Elsewhere group by image lengths in \([k,2k)\) for dyadic k.
There are \(O(n)\) groups. In one group, any range of \(O(k)\)
possible image starts contains at most \(O(n+1)\) blocks. Indeed
all the associated time intervals fit in \(O(k)\) units of length
at most \(n+1\), and disjoint intervals touching k units have
length at least \(\max(1,k-2)\). Thus we can pay directly for
starts within \(6k\) units of the rectangle ends.

For each remaining start x use the enlarged unit interval
\([x-2k,x+4k)\). In each of the two grammars take the lowest
rule occurrence containing it. Group by these two rules, by
eight equal bins of image lengths, and by bins of the two
start coordinates u and v relative to their respective rule
seams. For the coordinates use integer bins of width
\(\max(1,\lfloor k/(16T)\rfloor)\). Both coordinates are within
\(4k\) of the seam. There are \(O(g^2 T^2)\) groups.

If \(v-u\) is fixed in a group, all its enlarged intervals in
first-rule coordinates have a common intersection containing every
block image. On this intersection the joint marked word is fixed.
There are at most four decoded W words there. For each such word
only one physical occurrence of the intersection can contribute.
A second occurrence at a different time would copy the entire
fresh block in the later occurrence from an earlier start in
ordinary time. Thus the group costs \(O(n+1)\) blocks.

Otherwise the common intersection contains all block images with
at least k units on each side. Every positive difference of shifts
\(v-u\) is a period of its E projection, by equality to the same
second-rule projection at both shifts. These differences are
below \(k/(8T)\). Take d to be the least period. It divides every
shift difference, since each difference gives two equal rotations
of a whole primitive d-block inside the intersection.

For each \(q\le T\) group the shifts modulo \(qd\), giving at most
q classes. If one block in a class has b periodic with period \(qd\)
on its image with margins, the **whole class** costs \(O(n+1)\)
blocks. Indeed take the interval spanning all images in the
second rule's coordinates. Its c word is fixed. Translate this
interval into first-rule coordinates by each of the shifts. All
translations lie inside the periodic b interval of that one block.
In fact relative to its start they extend by less than
\(2k/16\) on the left and less than \(2k/16+k/8\) past its
end on the right, by the two coordinate bins and the length bin.
The margins suffice since distinct shifts require \(k\ge32\).
These translations give identical b words by their common residue.
Thus, as in the fixed-shift case, the joint word is fixed on a
common interval containing all images. The same proof exchanges
the two rules when c is periodic. This pays for all exceptions
to the final requirement in \(H_T\) with \(O((n+1)T^2)\) blocks.

For the remaining blocks extend each occurrence of the original
intersection to a maximal d-periodic interval of E on the full
unit list.

For this fixed d there are only \(O(g^2)\) different joint marked
words on these maximal intervals. Use the
[whole-run argument](rank-factor-runs.md#recording-whole-runs-on-one-side-at-a-time)
in each grammar separately. A maximal interval of length at
least \(2d\) can be located with both failed extensions in one
rule, except at the two ends of the list. At most two such
intervals cover the seam of any one rule since distinct ones
overlap in fewer than d positions. The two restrictions have
exactly aligned endpoints.

Again there are at most four decoded W words per joint word,
and only a single physical occurrence per decoded word can
contribute fresh blocks. Intersect that occurrence with the
rectangle, keeping complete units. This is a common d-periodic
interval still containing all the required margins, by the
enlargements inside the rectangle. Its blocks therefore contribute
at most \(H_T\). Summing over the groups proves (1).
