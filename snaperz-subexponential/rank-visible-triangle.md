# Three simultaneous shifts forced by the visible mark

Consider an even-width packed lap in inverse time, including
the root and omitting the return. Fix \(1\le j<n\). Use
\[
  A=M_j,\quad B=N_j,\quad C=M_{j+1},\quad D=N_{j+1},
  \qquad N_i(t)=M_i(-t)
\]
with cyclic reflection. Write E for the largest plain mask
factor ratio and \(E_v\) for the corresponding
[visible-mark ratio](rank-visible.md). An episode is an
occupied run at j. Denote its birth tick by g, its initial
pile by h and the right support by \(U=S_{j+1}\). An episode
is selected if the left neighbor is absent at birth, and
ordinary otherwise. Mark the first A hit of a selected
episode when the preceding episode was ordinary and
\(U(g)=1\).

**If the mark costs an exponential factor while E is
subexponential, three offsets must vary together.** There
are exponentially many disjoint windows aligned on the same
A pattern. The B and C patterns both shift. Their shifts
are individually distinct, and the difference of the two
shifts is distinct across all windows. The shifting patterns
must actually change the mark on a common list of eligible
A runs. Meanwhile the endpoint pattern of nonsingleton
episodes must have a short period on the windows.

This restricts attempts to separate \(E_v\) from E. For
example the two independent divisibility bits in the
[sole-discharge construction](rank-sole-strip.md) could not
suffice if each of A, B and C still used just one of the
two bits per fixed-length piece. The growth of \(E_v\)
on packed laps remains open.

## A mark readable from any two of three masks

For a target interval of length k, supply one of the pairs
below with \(4n\) extra ticks on both sides. In each case
there are at most \(\operatorname{poly}(n)\) possibilities
for the marked A target, independently of k.

* **A and B.** The [cut clock](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
  gives the incoming flux from an initial mass. Each positive
  flux gives a birth amount h. For each A run its parity of
  length distinguishes a selected episode (even) from an
  ordinary one (odd). A selected episode needs a mark exactly
  when the preceding episode was ordinary with \(h>1\).
  Indeed an ordinary episode sends \(h-1\) at its drop, and
  U persists across the empty ticks until the next birth.
  Scan the flux and A, keeping the previous ordinary transfer
  bit and the current large-birth bit. Supply boundary flags
  for a partial episode. Run lengths are at most n since each
  hit increases the prefix mass by one.
* **A and C.** Given parity, the
  [left ticks of C](rank-single-even.md#what-c-alone-gives)
  and their two neighbors locate all nonsingleton occupied
  intervals. Every selected episode is among them. On such
  an interval starting at g carry \(C(g)=U(g)\) to the
  first A hit. Use A run parities as before. At most one
  initial run or interval in either scan needs boundary
  information.
* **B and C.** Reverse the padded words and use increasing
  negated times. They are then A and D. The
  [opposite scan](rank-clock-opposite.md#a-scan-using-just-the-opposite-pair)
  supplies both remaining masks. Reverse the recovered raw
  bits back and use the preceding rule. In particular the
  mark is always computed in the original time direction.

The pair **A and D** also works by the opposite scan directly.
The margins allow the scan's \(3n\) ticks and a further n
for the mark, using boundary flags for earlier partial runs.

In particular, suppose on equal length pieces each of
A, B and C is determined by one of two separate letter
sequences, with the choice fixed per mask. Two masks then
use the same input sequence. If its factor ratio is R and
the piece length is m, the pair has factor ratio \(O(mR)\).
A factor needs its start in a piece and at most
\(\lceil k/m\rceil+1\) input letters. Charge final boundary
starts separately. By the pair rule the marked ratio is
\(\operatorname{poly}(n)O(mR)\), charging the first and
last \(4n\) starts separately too. This argument requires
the reflected mask B among the three readings.

## The simultaneous test

Use either the three readings A, B, C or all four. Test
these pairs, in the respective versions.
\[
       \mathcal P_3=\{AB,AC,BC\},\qquad
       \mathcal P_4=\{AB,AC,BC,AD\}.
\]
Fix a dyadic k at least \(8n\) and use relative coordinates
\[
       J=[-12k,12k),\qquad I=[-10k,10k).
\]
Choose centers \(x_i\) of the same parity with disjoint
intervals \([x_i-16k,x_i+16k)\) inside the lap. For every
reading W choose even shifts \(s_W^i\), with
\(s_W^1=s_A^i=0\) and \(|s_W^i|<2k\).

1. Require \(W(x_i+t)=W(x_1+t+s_W^i)\) for every t in J.
2. For each tested pair XY and every two indices i and h
   with \(i\ne h\), require
   \[
        0<|(s_X^i-s_Y^i)-(s_X^h-s_Y^h)|<2k .
   \]
   This difference must be a period of **neither** X nor Y
   on I about any chosen center.
3. In the common A pattern take the even runs starting in
   \([0,2k)\) whose preceding run is odd. Require that both
   preceding runs start at or after \(-k\) and that there
   are at least three A zeros just before the odd run.
   Also require that the block of consecutive even runs
   starting here ends before the next odd run starting in
   \([0,2k)\). Keep it only if at least one of its runs has
   more than \(2+2[b_{\rm prev}=1]\) preceding zeros, using
   the length of the immediately previous A run.
   On this fixed list read the bits \(U(g)\) at the births
   of the even runs' episodes. Require the bit vectors to
   be pairwise distinct.

Use \(H_r\) for the maximum list length of centers, at least
one, in the r-reading version over all sites and allowed k.
Then
\[
              E_v\le \operatorname{poly}(n) E^r H_r ,
              \qquad r=3,4 .                                  \tag{1}
\]
The three-reading version forces the changing shifts of B,
C and their difference. The four-reading version additionally
requires D to move relative to A on these same windows.

### Why these particular runs suffice

In a window centered on the common A pattern only the first
two A starts in \([0,2k)\) could lack the two required
predecessors. For an eligible even run the preceding odd
run fills its entire episode. Thus the birth g lies after
that odd run and the episode ends within n ticks of the
even run's first hit. The indicated U bit is available
from C on J.

The zero gap before the odd run is its preceding empty
length. This length is odd by alternating parity. If it
is one, the mark is forced by A alone. At the intervening
empty tick the sender to the left discharges and stays
positive, since the following episode is ordinary. Its
preceding collision length is the length of the A run
before the gap. If this discharge is fresh, the length is
even by parity of the birth and discharge ticks, and hence
at least two. The amount sent then equals that length plus
the sender's birth pile minus one. Otherwise the amount
equals the length by the
[nonfinal discharge rules](rank-single-reflect-even.md#matching-the-amounts).
For a head sender the latter equality follows from the
head update after its preceding reset. Thus \(h>1\) on
the ordinary run exactly when the run before the gap has
length greater than one.

The [short chain rule](rank-visible.md#deleting-marks-using-only-a)
fixes the mark if the whole block of consecutive even
runs passes the upper bounds on preceding zeros. At most
one otherwise eligible start lacks a following odd run
inside the interval. Use up to n extra ticks from the
common A pattern to finish measuring any run starting
in the interval. Thus for a fixed eligible bit vector,
at most eight marked words on \([0,2k)\) are possible.

### A short period despite the changing mark

Let W mark the last tick of every nonsingleton episode.
It is readable as
\[
                    A(t-1)A(t)(1-A(t+1)).
\]
It is also readable from C and parity within distance two
by the left-tick rule. For a list of h centers in the test,
W is common on I by A. Each difference of C shifts is a
period there. Indeed the C readings give the same value of
W at any two positions differing by that shift difference,
by using the same position of the reference word. The
shifts preserve parity and J gives the needed margins.
For \(h>1\) the closest two of the h distinct C shifts
are at distance at most \(2k/(h-1)\). Meanwhile condition
3 requires at least \(\log_2 h\) eligible runs. Each
therefore has a distinct selected block that defeats
the short chain rule.

## Counting by the shift test

Fix a dyadic k and one site. For \(k<8n\) the pair rule
on A and C bounds the number of marked words by
\(\operatorname{poly}(n) E^2 k\), using the two separate
factor counts. For larger k take one occurrence per
distinct marked k-word. Use the
[template construction](rank-offsets.md#a-linear-number-of-templates-at-one-scale)
with centered windows of length \(40k\) and bins of k
starts on each raw reading. Ignore \(O(k)\) boundary
starts. This gives \(O(E^r)\) groups. Reflection adds
at most one extra start per length. Within a group a
target starting at t has coordinates \(u_W\in[0,k)\) in
the respective fixed templates, which extend at least
from \(-18k\) to \(18k\). Refine by the parities of these
coordinates and of t at constant cost.

Center each candidate at \(x=t-u_A\). Its W coordinates
on J are \(v+u_W-u_A\) at relative tick v. Select a
candidate and remove the following conflicts, then repeat
until none remain.

* Overlapping \(32k\)-tick windows cost \(O(k)\) starts.
* A repeated bit vector in condition 3 costs at most \(8k\)
  targets. The possible marked words on \([0,2k)\) were
  just bounded, and the target starts at \(u_A\).
* For a tested pair XY take \(d=u_Y-u_X\) of the selected
  candidate. Remove every candidate whose corresponding
  difference \(d'\) equals d or for which \(|d'-d|\) is
  a period of either template on \([-8k,8k)\). If X has
  this period, the coordinate \(u_Y\) alone for the removed
  candidate gives the two padded inputs. Read X at
  \(u_Y-d\) instead of \(u_Y-d'\). Both padded intervals
  fit the period window. The same count uses \(u_X\) when
  Y has the period. Thus by the pair rule this removal
  costs \(\operatorname{poly}(n)k\) distinct targets.

The retained candidates realize the simultaneous test.
Take as shifts the differences of \(u_W-u_A\) from the
first retained candidate. Differences for a tested pair
are differences of its d values up to sign. Each actual
reading on I contains the tested template window, so a
failure of periodicity there persists on I. This proves
all conditions. At most \(H_r\) selections per group give
(1) at dyadic k. Extend shorter factors to the next dyadic
length and charge the missing boundary starts to finish.
