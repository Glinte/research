# The two clocks must admit the same delays

Suppose the single-edge [prediction score F](rank-flux-erasure.md)
is subexponential but the remaining [window bound](rank-product-windows.md#the-bound)
is exponential along a subsequence. Then on **one stretch**
of a packed lap, exponentially many nearby shifts must
preserve both durations and the mass on the left.
Even when each operand repeats on a much shorter scale
than the stretch, we can require every shift to resist
verification on the **original** scale.

There is one possible correction to exchanging the two
physical halves. The last amount may move by a further
shift. This shift must preserve both clocks, right
support at both ends and the discharge flag. If there are
few correction shifts we get many actual legal exchanges.
The [correction theorem](rank-window-correction.md)
trades all remaining shifts of this kind for a local
score on repeated schedules.

## Test on a single stretch

Use the visible list at one nonhead site, the notation
and two equations of the [window test](rank-product-windows.md#two-equations-and-two-schedules).
On this list put
\[
  U=(H,a,G),\qquad V=(u,T,I,s,J_{\rm int}),\qquad
  D=\sum_{i<s}(1+\gamma_i),\qquad C=q_s I.
\]
Here G names the list of silent episodes in the gap,
each with its length and offset from the gap start.
The field \(J_{\rm int}\) names the list of interior
collision lengths \((\gamma_2,\ldots,\gamma_{s-1})\),
empty when there are fewer than three discharges.
Use these D and C **also when studying gaps**. Write S
and R for the schedules with m and \(m^*\) respectively.
Let P be the total particle count strictly to the left
at the empty tick just before the visible birth. On the
visible list
\[
                   P_{i+1}-P_i=m_i-m_i^* .
\]
In fact the occupied episode changes P by \(b-h\).
An intervening silent episode has \(b=h=1\), and the
other empty ticks have no net effect between births.

Fix either pair of operands
\[
             (X,Y)=(H,u)\quad\text{or}\quad
             (X,Y)=(a,I\lor\neg(uT)).
\]
Choose a dyadic k and a stretch with indices
\([-16k,16k)\) relative to a visible episode. Use
\(J=[-8k,8k)\) and \(K=[-6k,6k)\).
Take a set of distinct shifts \(0\le d\le 2k\) including
zero. Give each a correction \(e=e(d)\) with
\(|e|\le2k\) and \(e(0)=0\). Require the following.

1. For every d and index t in J,
   \[
   (S,R,P)_{t+d}=(S,R,P)_t,\qquad
   (S,R,P,V)_{t+d+e}=(S,R,P,V)_{t+d}.
   \]
2. For every d the following record on J occurs on the
   actual packed lap at this same site, with P omitted
   from the occurrence requirement.
   \[
       \big(S_t,R_t,U_t,V_{t+d},D_{t+d},C_{t+d+e}\big).
   \]
   This occurrence is difficult on \([-k,2k)\) in the
   chosen test at budget L. In particular it must exhibit
   the [distance obstructions](rank-product-windows.md#what-every-difficult-interval-must-contain)
   on **both** schedules.
3. No positive difference of d values is a period of
   X or of Y on K. The condition concerns the two raw
   operands, even if an annotation would already
   distinguish the shifts.

Let \(N_L\) be the largest size of such a set over all
choices, with minimum one.

**Theorem.** For the ratio \(R_L\) of difficult operand
pairs, uniformly in L,
\[
                     R_L\le\operatorname{poly}(n,F)N_L .
\]
Thus deterministic \(\operatorname{poly}(n,F,L,N_L)\) bit
work from n suffices for counting. The new parameter can
use a **single common index shift** on the two schedules.
It does not charge the number of ways to place a pattern
of one duration relative to the other.

## Template count

Take \(g\ge2\) bounding the grammar sizes of
\[
          (S,U),\qquad(S,V,D),\qquad
          (R,U),\qquad(R,V,C).
\]
These are polynomial in n and F by the
[reading argument](rank-product-windows.md#why-the-readings-are-small).
Keep the full U and V in those scans. They are available
together with the indicated fields. In particular the
right reading in reverse time sees both support bits,
with their roles exchanged. It also sees the interior
transfers in reverse order. These equal the corresponding
interior collision lengths, since after each nonfinal
discharge the pile resets to one. The two left readings
know all silent episodes by the
[recovered tick history](rank-flux-erasure.md#reinsert-the-silent-episodes),
since reflection preserves their lengths and reverses
their placements in the gap. Name complete lists at the
lowest grammar join where they become complete, with one
correction at the cut. Equal lists use the same name.
This only concerns size on genuine histories.

Choose one difficult occurrence of each different
length-k target \((X,Y)\). Put \(h=100(n+g)\).
Discard at most \(2hk\) starts near the ends. Around
each other start take an interval of radius hk on
each of the four readings. Descend to the lowest
grammar rule containing it. Within the rule group starts
in bins of width k. There are \(O(gh)\) rule and bin
choices per reading, since the intervals straddle the
rule seam. In each group of four such choices fix one
reference occurrence. In coordinates relative to its
target start, any other occurrence i reads the same four
templates at translations
\[
                     x_i,\quad y_i,\quad x'_i,\quad y'_i,
                     \qquad |x_i|,\ldots,|y'_i|<k .
\]
Each translation ranges in a bin of k consecutive
integers. These matches hold with ample margins, in
particular on the interval of radius \((h-2)k\).

Define differences
\[
     d_i=y_i-x_i,\quad d'_i=y'_i-x'_i,\quad
     r_i=x'_i-x_i,\quad s_i=y'_i-y_i .
\]
On the reference core of radius \((h-6)k\), every
nonzero absolute difference of two entries in one of
these lists is a period of the indicated stream.
\[
 \begin{array}{c|cccc}
    \text{list}&d&d'&r&s\\ \hline
    \text{stream}&S&R&U&V
 \end{array}
\]
Indeed each indicated stream is shared by the two
corresponding readings at every occurrence. Comparing
two such matches in their common template gives the
translation on the core. One may also first compare
to the reference with all four offsets zero.

## Discarding repeated phases

As in the [difficult delay bound](rank-disjoint-offset.md#removing-offsets-that-contribute-few-new-words),
select one occurrence i and discard all occurrences j
for which \(d_i-d_j\) is zero or its absolute value is
a period of X or Y on the reference interval \([-4k,4k)\). Do this also
for \(d'_i-d'_j\) in the same step. Repeat to exhaustion.

Each selection accounts for at most \(4k\) target words.
For example, with a period of X give just \(y_j\).
Read the Y part at that position in the second template
and X at \(y_j-d_i\) in the first, which has the same
X word as \(x_j=y_j-d_j\). Both length-k slices fit
in the core. For a period of Y specify \(x_j\) instead.
For the other two cases use the third and fourth templates
in place of the first two. No annotated letter has been
moved using a period of its projection.

## Locking the two schedules together

This step handles the possibility that the two copies
of U, or the two of V, are themselves periodic and
their annotations drift. If there are at most \(2g\)
selections we are done with this group. Otherwise S
and R have least periods at most \(2k\) on the core,
from their respective lists.

Suppose r varies on the selections. Then U has least
period \(p\le2k\) there. Write q for the least period
of either S or R. We claim
\[
        \operatorname{lcm}(p,q)\le g(p+q),\qquad
        q<p,\qquad q/\gcd(p,q)\le 2g.                      \tag{1}
\]
For the first inequality the joint reading of U with this
schedule has at most \(g(p+q)\) different factors of
length \(p+q\) by the seam count. In the first
\(g(p+q)+1\) starts within the core, two give equal words.
Their distance is divisible by both p and q. Indeed
equal length-p blocks of a p-periodic word of least
period p start in the same phase, by primitivity of its
repeated block. The core length covers the entire search.

If \(q\ge p\), we have \(p/\gcd(p,q)\le2g\). All selected
d values for S, or \(d'\) values for R, are congruent
modulo q. To see divisibility of their differences, both
the difference and q are at most \(2k\), so a full
q-letter block repeats at that difference. But now at
most \(2g\) residues modulo p are possible. A repeated
residue would give a period of U, hence X, forbidden
by selection. This proves \(q<p\), and the remaining
inequality follows immediately.

The r values differ by multiples of p by the same
primitive-block argument. Thus r has at most \(2g\)
residues modulo the period of each schedule. A constant
r also has this property. The argument for s is identical,
using the joint readings with V and the exclusion of
periods of Y. Refine the selections by r and s modulo
**both** schedule periods at cost at most \((2g)^4\).
Now differences of r and of s are periods of both
schedules when nonzero. Since
\[
                       d'_i=d_i+s_i-r_i ,
\]
differences of d are multiples of both schedule periods
too. This is the synchronization needed for the test.

## Realizing the shifts on one stretch

In each refined class take the selected occurrence o
of smallest \(d_o\) as the actual stretch, with its
target beginning at zero. For entry i use
\[
             d=d_i-d_o,\qquad e=s_i-s_o .
\]
These have the required ranges. Read the witness i at
coordinates \(t+x_o-x_i\) relative to its own target
start. The first reading agrees with the stretch at t.
The second agrees at \(t+d\), and the fourth at
\(t+d+e\). The latter equality follows from
\(y'_i-y'_o+x_o-x_i=d+e\).

All shifts in part 1 of the test preserve their stated
fields throughout J. Indeed the reported periods hold
in the reference core and therefore also on radius
\((h-10)k\) in the chosen occurrence. The V period
for e comes from the s list. To include P observe
that a step of size w preserving both schedules, for
\(w=|d|\) or \(w=|e|\) positive, has constant net mass
change in each successive w-block there. Repeat from
any required start for \(n+1\) blocks. The margin
suffices since \(w\le2k\), and P stays between zero and n.
An integral nonzero net change is impossible.

Thus the i witness gives exactly the occurrence in
part 2. Its difficult target begins at \(x_i-x_o\),
so it lies inside \([-k,2k)\). Difficulty persists on
extension. For part 3 both X and Y on K contain the
reference interval \([-4k,4k)\) used in selection,
since their respective translations have magnitude
below k. Thus a period at a difference of d values
on K contradicts the selection rule.

There are at most \(N_L\) entries in this class.
Summing the \(4k\) charge over classes and template
groups and including the original boundary loss proves
the theorem.

## The remaining correction

Every shift satisfies on J
\[
  H_t u_{t+d}=0,\qquad
  (a_t-a_{t+d})I_{t+d}=C_{t+d+e}-C_{t+d}.                 \tag{2}
\]
Indeed the occurrences in part 2 are genuine and the
two original discharge equations use \(aI=D+C\).
For \(e=0\) the [physical exchange rule](rank-visible-splice.md#the-exact-exchange)
therefore allows keeping the strict prefix and taking
the strict suffix d records later. The same holds if
C is unchanged by the correction. Both time delays
are constant on J, from the equal z and m on the
original reading and z and \(m^*\) on the reflection.
The argument applies also to odd widths. A silent
episode in the gap can last many ticks, but has unit
pile, no right support and no outgoing flux throughout.
It changes neither endpoint mass. Where no silent
episode occurs the prefix sees only the prescribed
empty site. At a visible episode the sole transfer is
independent of a, and the multiple case agrees by (2).
Matching P makes the exchanged rows have the correct
total and prefix inequalities.

Even with a nonzero e, the s and \(J_{\rm int}\) fields
pin down all interior discharges. At a multiple the
only variable in D once V is fixed is \(\gamma_1\).
Moreover any actual correction changing C requires
\(I=T=1\) at that position, since C is zero otherwise.

In particular suppose F is subexponential but the
least budget with \(R_L\le L\) is at least \(2^{cn}\)
along a subsequence. Use \(L=\lfloor2^{cn/2}\rfloor\).
The proof gives a refined class of exponentially many
selections. There are two possibilities, allowing a
further subsequence.

* Some value of \(s_i\) occurs exponentially often.
  Restrict to those selections and choose o afresh.
  Then every correction vanishes and the same family
  gives exponentially many legal exchanges, all difficult
  on the stated interval.
* There are exponentially many distinct \(s_i\).
  Then S, R, P and V on J have a **common period**
  at most \(2k/(\#\{s_i\}-1)\), by the closest two values.
  Every positive difference of \(s_i\) is a period of S,
  R and V on the large core, so the mass argument still
  applies on J. This period is strictly larger than L,
  since otherwise Y alone passes the arithmetic test.

This alternative only uses the two separate schedule
grammars with each side. In particular it demands no
grammar for the paired durations or for the cut mass.
