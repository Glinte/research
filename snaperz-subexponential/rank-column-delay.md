# A bounded delay from a small pile to a short occupied run

A sequence of occupied runs with single empty ticks between them
can force a second sequence of events several sites to the right.
The delay in **run indices** is bounded by the number of particles
in the suffix. This excludes the long stretches of the
[one-column obstruction](rank-single-reflect-obstruction.md)
even inside a finite trajectory. The argument works at odd and
even widths, with no reflection or return assumption.

## The delay theorem

Read any inverse Catalan trajectory of width n. Fix a site j
numbered from zero. Write L, S and U for support on the left,
at j and on the right, with exterior zeros. Take a nonempty
list of r complete positive S runs, indexed from zero. Require
each to be preceded by an empty tick, and **exactly one** such
tick between consecutive runs. For each run record

* its start \(g_i\), length \(\ell_i\), and first pile \(h_i\),
* the number \(a_i\) of initial ticks with L absent.

The left support stays present once it appears within a run.
Assume throughout the list
\[
           \ell_i\ge3,\qquad a_i\in\{0,1\},\qquad h_i+a_i\ge3 .
\]
Then there exists **one** delay
\[
              0\le d\le\min(r-1,n-j-2,\lfloor(n-j)/2\rfloor)
\]
such that for every \(0\le i<r-d-1\),
\[
             \boxed{[h_i+a_i=3]=[\ell_{i+d+1}=3].}          \tag{1}
\]
If any \(a_i=0\) and \(r>1\), the delay can be taken positive.
The shape of the rows preceding the list and the dynamics after
it are unrestricted.

## Two possibilities on the right

At a positive pile x the [inverse rule](local-history.md#1-enough-local-information)
is \(x'=1-L+xU\). At an empty right site the new pile is
\(\max(0,x-1)\). A final positive tick of S therefore has
\(L=1,U=0\). Write \(e_i=g_i+\ell_i-1\).
On every tick strictly between \(g_i\) and \(e_i\) we have
\(L=U=1\). In particular there must be a site to the right.

If U is present at the start of a run it persists up to
\(e_i-1\). The pile at \(e_i\) is \(h_i+a_i\), so the drop
sends a positive amount right. This right support persists
through the empty S tick and into the next run. If U is
absent at the start then \(a_i=1\), since S persists. Its pile
resets to one and stays one until the drop, which hence sends
nothing. U again retains that value of support up to the
next start. Thus **the same initial U bit applies to the whole
list**.

**Initial U absent.** At the next site we have positive runs
on \([g_i+1,e_i-1]\) of lengths \(\ell_i-2\). They start with
piles \(h_i-1\), have their left neighbor present throughout
and have three empty ticks between runs. The support two sites
to the right must be present on the first tick of such a run
exactly when its length exceeds one. After the run it is
present exactly when \(h_i>2\), since the pile stays \(h_i-1\)
through the run. This last bit persists until the next run
starts. Thus
\[
                     [h_i=2]=[\ell_{i+1}=3]
\]
on consecutive runs. This works even with an empty exterior
two sites to the right.

**Initial U present.** The next site has a translated copy of
the lengths. Drop the first run from the list. For every
remaining i its new data are
\[
 \tilde g_i=g_i-1,\qquad \tilde\ell_i=\ell_i,\qquad
 \tilde a_i=1,\qquad
 \tilde h_i=h_{i-1}+a_{i-1}-1 .
\]
Indeed that run begins just after the preceding S drop and ends
one tick before the current S drop. Its only tick with an empty
left neighbor is its first one. The hypotheses are preserved.

## Iterating and charging the width

Move to the next site in the second case, retaining the original
indices of surviving runs. Stop in the first case or with a
single run. After d moves the indices are \(d,\ldots,r-1\),
and at index i the sum of initial pile and initial absence
is \(h_{i-d}+a_{i-d}\). This proves (1), with a vacuous
comparison for one remaining run. The stopping site still has
a right neighbor, so \(d\le n-j-2\).

Each of the d sites passed has pile at least three on positive
ticks except possibly the first of a run, where it is at least
two. Each four consecutive ticks of its recorded stretch,
including the preceding empty tick, contain at most one empty
tick and at most one first tick. Their total pile is at least
eight. The four ticks starting at \(g_d-d-1\) work simultaneously
at all d sites. At site \(j+s\) the recorded stretch includes
\([g_s-s-1,e_{r-1}-s]\) and the starts \(g_i-i\) increase.
The mass from j onward is at most \(n-j\) in each row. This
gives \(2d\le n-j\).

There is a stronger charge for long regular stretches. Suppose
the first R runs all have length m and \(h_i+a_i\ge m\).
If \(d\ge R\), the first R passed sites simultaneously show
those regular runs on the \(m+1\) ticks starting at
\(g_{R-1}-(R-1)-1\). At a passed site \(j+s\) use the
translated runs with original indices s through \(R-1\),
including the initial empty tick. This stretch contains the
whole common interval. A window of \(m+1\) ticks in the
stretch has one empty tick, one first tick of pile at least
\(m-1\) and \(m-1\) other ticks of pile at least m.
Its average is at least \(m-1\), so
\[
                              (m-1)R\le n-j .                 \tag{2}
\]

**Smaller arrivals.** Allow \(h_i+a_i\ge2\) in place of three.
The same shift proof applies, since the amount sent in the
present case is still positive. At a stop with initial U absent
each remaining pile must start at two or more, since the right
neighbor is positive one tick later. Thus (1) still holds and
\(h_i+a_i\ge3\) for \(0\le i<r-d-1\). In the four-tick estimate
the minimum total is now five, so use \(5d\le4(n-j)\) in place
of \(2d\le n-j\). Equation (2) still holds on a qualifying
regular stretch.

## Excluding a rare early discharge

At any site i suppose a run of length 13 starts with a single
empty tick before it. In this application use j for its right
neighbor, so \(j=i+1\). Call an i-run ordinary if it has right
support on its first twelve ticks, drops on its last tick and
sends twelve units at that drop. Suppose \(R+1\) successive
ordinary runs are followed by a run where the right support is
present at positive ticks zero and one but absent at tick two.
All i-runs in this pattern have exactly one empty tick between
them. No other hypothesis on the incoming piles at i is needed.

At j keep the R runs starting on the empty ticks before the
last R ordinary runs, then the run starting just before the
exceptional one. The lengths are
\[
                       \underbrace{13,\ldots,13}_{R},3 .
\]
Each starts with pile twelve and has initial absence one.
The only allowable delay is \(d=R\), since a smaller delay
compares the final three to a sum of thirteen. Consequently
\[
                            12R\le n-i-1 .
\]
The same argument works for an ordinary length m greater than
three with transfer \(m-1\), replacing twelve throughout by
\(m-1\).

In the [independent phases construction](rank-single-reflect-obstruction.md)
each sole discharge gives the ordinary case. A double with
\(f=2\) is preceded by \(q-1\) ordinary runs. Such a double
occurs at episode index q since p does not divide q. Thus
realizing just this interval demands
\[
                      n-i-1\ge 12(q-2)=12(2^k+1).
\]
In particular this construction cannot separate the two growth
conditions by embedding that interval in a trajectory of width
polynomial in k. The argument does not exclude other timings.

## What the delay detects directly in one mask

The factor 100 in a right collision mask
[detects a drop](rank-offset-drops.md#two-types-of-drop).
If the word contains
\[
                        (1^{12}00)^{R+1}\,110
\]
then the displayed 100s force successive drops at spacing 14.
There is one intervening zero of S after each such drop
since C is positive on the next tick after the two zeros.
The twelve units sent at a drop, however, cannot be inferred
from C by this test. The bound just proved uses those amounts.

There is a different test using **only the incoming mask** B of
site \(j>0\) on the packed lap. In time order from the root let
\(b_i\) be the lengths of its one runs and \(R_i\) the cyclic
lengths of the preceding zero runs. Write \(\bar i\) for the
reversed index in this full list. Define
\[
                  P_i=[b_i+R_i=4].
\]
Take any r consecutive indices, renumbered locally as before
with the bar still referring to the full list. Require
\[
       R_i\le2,\qquad b_i+R_i\ge4,\qquad b_{\bar i}+R_i\ge3 .
\]
Then for one \(d\le\min(r-1,n-j-2,\lfloor4(n-j)/5\rfloor)\)
we have
\[
              P_{\bar i}=P_{i+d+1}\qquad(0\le i<r-d-1).
\]
The stronger bound \(2d\le n-j\) applies if the third sum is
at least four throughout.

Indeed each occupied run ends in one B run. With \(z_i\) the
preceding empty length, the [reversed distances](rank-gap-odd.md#an-erased-clock)
and [reversed amounts](support-mirror.md#a-record-available-at-the-end-of-a-run)
give
\[
     R_i=z_i+a_i,\qquad R_{\bar i}=z_{i+1}+a_i,\qquad
     h_i=b_{\bar i}.
\]
An empty gap [cannot have length two](gap-transfer.md#restrictions-from-the-preceding-cell).
Thus \(z_i=1,\ a_i=R_i-1,\ \ell_i=b_i+R_i-1\).
Except at the last index \(R_{\bar i}=R_i\), and (1) gives
the claim. In particular a pair of stretches read in opposite
directions cannot place these short runs independently.

For example, consider \(R+1\) copies of \(1^{12}00\) followed
by \(110\) in the **same** mask. Keep the last R long runs
and the final short one. The third inequality is automatic.
If \(5R>4(n-j)\), some long run at most
\(1+\lfloor4(n-j)/5\rfloor\) places before the short one
must have a reversed partner of length two. This deduction
uses the rest of the packed mask but needs no pile values.

## Checks

The [cycle check](rank-column-delay.py) uses the ordinary
sweep in reverse order. From every eligible start it tries
the longest possible stretch, allowing a full cycle plus n
extra runs when there is no interruption. It picks the delay
from the initial support bits along the diagonal. The packed
test extracts the incoming mask separately.

| Sample | Rows | Comparisons in (1) | Both true with positive delay | Largest delay |
|---|---:|---:|---:|---:|
| All 826 cycles through width 10 | 23,713 | 12,410 | 3,803 | 3 |
| Packed laps through width 30 | 46,830 | 204,638 | 116,439 | 4 |

The latter sample also checks 202,477 comparisons of the
reflected marks \(P\).

    python3 rank-column-delay.py
