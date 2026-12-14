# Spacing of the two opposite double discharges

The [second threshold test](rank-section-second-stop.md) can
force double discharges in a layer with three initial ticks of
left absence. On any such layer with isolated vacancies there
is a restriction on how they pair.

Work in the native alternating sectors at site j. Take a
double discharge changing the
[gap state](rank-gap-return.md#a-transition-determined-by-the-common-key)
from one to two, followed by any number of sole discharges
and then a double changing two back to one. Number the
episodes \(0,\ldots,L\). Assume each has three initial ticks
without a left neighbor and exactly one empty tick separates
successive episodes. Write h for entering piles, b for counts
of left collisions. They are positive even numbers.

**Theorem.** The two doubles satisfy
\[
                    [h_0>2]=[b_L>2].                         \tag{1}
\]
If both counts are two, \(L\le2\). For \(L\ge3\),
\[
    \max\left(\sum_{t=1}^{L-2}(b_t+2),
              \sum_{t=1}^{L-2}(h_t+2)\right)\le n-j-1 .       \tag{2}
\]
In particular \(4(L-2)\le n-j-1\).

## The selected runs just to the right

In episode zero the pile discharges immediately, sending
\(h_0-1\) to \(j+1\), then sends two on its drop.
The intervening run at \(j+1\) collides immediately and
sends \(h_0-2\) at its own drop. In the last episode the
first discharge follows two right collisions and the drop
sends nothing. Its intervening run at \(j+1\) collides
immediately for \(b_L-1\) ticks. These are the two
double-discharge cases of the gap-state calculation.

Between those two ordinary runs at \(j+1\) are L runs
with a single initial tick waiting for the left neighbor.
They have isolated vacancies. With m the length and
\(m^*\) the initial wait plus the entering pile,
\[
 \begin{aligned}
   m_t&=b_t+3\quad(1\le t<L),  &m_L&=3,\\
   m^*_{t+1}&=h_t+3\quad(1\le t<L), &m^*_1&=3 .
 \end{aligned}
\]
Indeed a sole discharge at j sends \(h_t+2\), and the
final selected run at \(j+1\) has only two collisions.

The right support on these selected starts passes unchanged
through each run to the next start. This is the
[column comparison](rank-column-delay.md#two-possibilities-on-the-right).
It also passes through the vacancy into the following
ordinary run. At the beginning it is positive exactly when
\(h_0-2>0\). At the end it is positive exactly when that
ordinary run has length greater than one. This proves (1).

If absent, the column comparison forces \(m_2=3\) whenever
there is a second selected run. Thus \(L\le2\).
In general it forces at least \(L-2\) successive moves to
the right when \(L\ge3\). After each successful move the
first remaining starred length is still three, and only the
last unstarred length m is three. An absent-start stop with
three or more runs remaining would again put three in the
second length, a contradiction. Now apply the
[two exact costs](rank-section-current.md#the-two-exact-costs)
to the first \(L-2\) unstarred lengths m and the last
\(L-2\) starred lengths of the original selected list.
This gives (2).

## An all-six example

For the delay-thirteen section program with all gaps six,
\(h_t>2\) at index 12 in each 73-entry section and
\(b_t>2\) at index zero. Thus a pair with either large
count has \(L\equiv61\bmod73\). It needs at least 236
particles beyond the lower bound \(j+1\) on the prefix.
The [check](rank_section_double.py) constructs a native
Catalan start realizing \(L=61\) at site 30, with 60 sole
discharges in between. It also checks the comparison on
packed laps through width 34. The example is a finite
interval and makes no periodic closure claim.
