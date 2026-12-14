# Reading pile transfers from reflected supports

Let \(X(t)=I^t x\) be the inverse sweep on a Catalan row of width
\(n\). Put \(Y(a)=D X(a)=A^a D x\) using
[particle retiming](family-reversal.md#1-retiming-on-arbitrary-mass-shells).
Both times are integers. Write \(s_i,v_i\) for the supports in
\(X,Y\), with zero outside the row. Use the clocks

\[
 z_i(t)=t-\sum_{j=0}^i X_j(t),\qquad z_{-1}(t)=t.
\]

## What one edge sees

At edge \(i\), read the pair \((s_i,s_{i+1})\) at time \(t\).
It emits the following word of reflected pairs
\((v_i,v_{i+1})\) at times \(z_i(t)<a\le z_i(t+1)\).

| Input | Output |
|---|---|
| 00 | 00 |
| 01 | 01 |
| 11 | empty |
| 10 | 10 followed by \(X_i(t)-1\) copies of 11 |

This includes edges \(-1\) and \(n-1\). In particular erasing
11 from each side gives identical event lists. At **01** the
next support \(s_{i+2}(t)\) equals \(v_{i+2}(a)\) at the matching
event. At **10** the number of immediately following reflected
11s is exactly the amount sent to the empty neighbor.

To prove the rule, the [inverse update](local-history.md) gives
clock increments \(1,1,0,X_i(t)\) respectively. By particle
retiming, a positive pile at \(i,t\) contributes exactly the
interval

\[
                  z_i(t)<a\le z_{i-1}(t)                   \tag{1}
\]

to the reflected support at \(i\). Indeed particle \(j\) in
one-based order has reflected time \(a=t-j+1\). A reflected
site is positive on the union of its intervals.

**Interval rule.** For every nonempty (1), the reflected pair
at edge \(i\) is 10 on its first position and 11 on the rest.
First take an input 10. Then \(z_{i+1}(t)=z_i(t)\) and
\(z_{i+1}(t+1)=z_i(t)+1\). By monotonicity no interval at
site \(i+1\) can contain this first position, while its interval
from time \(t+1\) contains all the remaining positions. At
the terminal site the pile is a singleton. For input 11 the
lower endpoint stays fixed and the upper endpoint cannot
decrease, so it suffices to advance until a 10 occurs. The clock
cannot stay fixed forever since \(z_i(t)\ge t-n\).

At \(s_i=0\), the two clocks of (1) coincide and \(z_i\)
advances by one. The new position is absent from the reflected
support at \(i\) by monotonicity. If \(s_{i+1}=0\), its clock
also advances by one and the same absence holds there. Otherwise
its interval at \(t+1\) contains the new position. If the
third input bit is zero this is the first position of that
interval, while for a one it lies strictly after the first.
The interval rule proves the extra bit agreement at 01. The
same argument with the virtual left clock treats edge \(-1\).
The table follows. Its outputs concatenate without gaps or
overlaps since all clocks tend to both infinities.

Two useful consequences concern three sites \((L,S,U)\)
centered on site \(i\).

* Each 11 run of the reflected left pair \((L,S)\) follows
  a 10. On this run \(U\) is zero on the first symbol, one on
  all the others. Indeed this run is (1) at site \(i\) just
  after receiving a transfer.
* On any packed lap the chronological word of amounts sent at
  a given edge's 10 events, omitting all other ticks, has a
  grammar polynomial in \(n\) and the grammar size of that
  edge's support pairs. In fact \(D R_n=1^n=A^{n-1}R_n\)
  by the two ramps, so the reflected word is a cyclic shift
  of the reversal. Align its start at \(z_i(0)+1\) and
  retain the lengths of 11 runs after 10, including zero.
  Their lengths are below \(n\), so a finite scan with
  \(O(n)\) states suffices. Apply the scan to each grammar
  rule from each possible starting state. This statement
  concerns the amounts in order and leaves out their dates.

## Counting from support words

On the inverse packed lap, at each site \(i\) keep the word

\[
                  W_i=(S,U,LS)
\]

at every nonroot time in order, where \((L,S,U)\) are its
left, own and right support bits. Put \(B\) equal to the maximum
of one and the number of different length-\(k\) substrings
divided by \(k\), over all these individual words and all
positive lengths. Use ordinary substrings without cyclic wrap.

**Theorem.** From \(n\) alone the [counter](support_mirror.py)
finds the packed period, midpoint bit and pulse count in
deterministic \(\operatorname{poly}(n,B)\) bit work. For example
use `Mirror().packed(19)`. The sufficient grammar hypothesis
from [individual occupancy histories](local-history.md) implies
the corresponding hypothesis here. Indeed the right support
has [bounded ambiguity](local-history-measure.md), and at
positive sites the current and next occupancies give
\(L=1+X_i U-X_i'\). Dropping an endpoint to apply this rule
and supplying the final letter costs at most one extra substring
per length. The growth of \(B\) is open. Whether small grammars
of just the pairs \((S,U)\) suffice remains open here too.

### A two-direction test

Take any known row \(x\). Suppose separate proposed words are
given at every site for **both** \(X,Y\) at times 0 through
\(T\), including zero. We give an exact test and recover the
last row. Compute \(D x\), check the first letters for both
directions and prepend known reflected columns \(1-n,\ldots,-1\)
by ordinary inverse sweeps from \(D x\).

In both sets check neighboring copies of the support. To check
the third field, select positions where the center is positive
in its word and the same positions via its left neighbor's
right bit. Compare the incoming bit with that neighbor's own
support. Require zero for this field at empty centers, positive
heads and the prescribed exterior zeros.

1. In \(X\), at \(S=1\) require next support \(U\lor\neg L\).
   Two adjacent zeros must leave the right site empty.
2. In \(Y\), every pair 11 following another letter must follow
   a 10 or 11. Check the three-site rule on runs of 11 proved
   above, using the previous symbol whenever present.
3. At each edge project the normal inputs at times \(0,\ldots,T-1\)
   and the reflected pairs starting at \(z_i(0)+1\) through
   \(T\). Erase 11 from both. Label each normal 10 by its
   next right support and each reflected 10 by whether the
   next pair is 11, using zero if missing. The first list
   must be a prefix of the second including the labels.
   Also require prefix agreement of the third bit among the
   01 events. This separate projection uses the word centered
   on the **right** of the edge, including the case of edge
   \(-1\).

Match the lists in order. A matched reflected event consumes
its own letter and all immediately following 11s. Add the total
consumption at edge \(i\) to \(z_i(0)\) to obtain the proposed
\(z_i(T)\). Use \(z_{-1}(T)=T\). The endpoint occupancies are
the differences \(z_{i-1}(T)-z_i(T)\).

**Sufficiency.** At the start of each tick maintain that the
normal supports and all clocks are correct, with the interval
rule (1) on the proposed reflected letters. This holds initially
since the intervals end at or before zero. In particular every
nonempty interval begins with 10. For an empty site the first
reflected event is read at the same clock as its left neighbor.
Initially the next available symbol at each edge is different
from 11 by the edge table on the known columns. This stays
true by consuming whole 11 runs. A last clock could point
past the proposal at time \(T\), when no input remains.

For a normal 10 the run consumed cannot extend beyond (1).
Indeed at \(a=z_{i-1}(t)+1\), if \(L=1\), the interval rule
for the preceding site gives \(v_i(a)=0\). If \(L=0\),
the preceding edge has 01 and the matched third bit gives
\(v_{i+1}(a)=0\). This includes the virtual left edge.
Thus each discharge consumes exactly \(X_i(t)\) positions.
Other clock increments follow immediately from the test.
The labels at 10 and the first check now force all next
supports.

To propagate (1), at a positive site the interval stays if
\(U=1\) and is cleared otherwise. In either case it then
extends by one exactly when \(L=0\). That new position has
pair \((1,U)\) by the 01 check on the preceding edge.
At an empty site the new interval consists of the reflected
11s just consumed on the preceding edge, if any. Their third
bits give the required pattern by check 2. This proves induction.
All needed positions exist since \(a\le t+1\le T\) on
every input tick.

The consumed words agree with the physical reflected supports
through at least \(T-n\) at every edge. Check the remaining
at most \(n\) proposed reflected rows directly by retiming the
recovered endpoint and sweeping backwards. Conversely a true
proposal passes every check by the edge table, so these steps
test the complete prefix exactly.

### Discovery and cost

The [implementation](support_mirror.py) applies the projections
and local tests to concatenation grammars. A rule with one-symbol
lookahead uses only constantly many versions per node. A descent
using event counts locates the first unconsumed symbol. All
prefix equalities use the [deterministic word routines](local_history_words.py).
This makes a test polynomial in \(n\), \(\log(T+2)\) and the
grammar sizes.

Use the [online predictors](local-history.md) on the \(2n\)
separate streams with common elapsed time, supplying both sets
of letters at a literal tick. The second direction traverses
the same packed lap in reverse from a different origin, so
adding the root and cutting at the new origin introduces only
\(O(k)\) extra substrings per length. Binary search gives the
longest correct prefix of proposed copies, capped before the
root. For this cap, the head increments on right support and
resets to one otherwise. Check the initial such run against
the known starting head and every run against \(n-1\), on all
but the last input letter. Prefix, suffix and maximum run
lengths compose at each grammar seam.

The predictor proof applies unchanged. An incomplete accepted
copy followed by a nonroot tick has an incorrect predicted
letter at that tick, and a complete copy reaches a predictor
limit. With \(\log p=O(n)\) the number of rounds and sizes
of history grammars are polynomial in \(n,B\). The terminal
support gives the [parity readout](counting-results.md).
The [tests](test_support_mirror.py) include correct endpoints,
malformed proposals and a power of a width-five lap covering
\(13\cdot 2^{25}\) ticks.

## One extra bit on the transfer list

The [pair counter](support_pairs.py) uses these separate words
on the full inverse packed lap, times \(0,\ldots,p-1\).

* At each edge keep just the support pair \(P_i=(S,U)\)
  at every tick.
* At every positive transfer to a previously empty site, write
  the amount sent and **one bit** indicating whether the
  resulting positive run at the receiving site contains more
  than one discharge. A discharge there means its own pair is
  10, including when it sends zero units. Keep a separate list
  for each receiving site.

The amount list and the bit list separately have small grammars
if the pairs do. The extra hypothesis concerns their **alignment**
on each list. With \(D\) the maximum substring ratio on these
words, including the marked amount lists, the cost from \(n\)
alone is \(\operatorname{poly}(n,1+D)\). The bound on \(D\)
remains open.

### A record available at the end of a run

Consider a positive run of \(S\) away from the head. It is
born with a positive incoming amount \(h\) and ends with
\(L=1,U=0\). Once \(L\) is positive it stays positive
through this run. Write \(a,b\) for the initial number of
ticks with \(L=0\) and the remaining number with \(L=1\).
For \(r\) discharges let \(\chi=[r>1]\).

The counter emits \((b,\chi)\) on completing each run.
This word is exactly the **reversal** of the marked amount
list. Indeed use \(Z(j)=A^j R_n=Y(j+1-n)\) as reflected
columns. At time zero all edge outputs start at column zero.
On the left edge, the transfer emits 10 then \(h\) copies
of 11. These 11s start the corresponding reflected positive
run. The remainder on that edge is \(a\) copies of 01.
On the right edge, the same reflected run has \(r\) occurrences
of 10 by the table. The runs correspond in order since each
ordinary zero at the center gives exactly one reflected zero
on either edge. Now read \(Z\) backwards from the packed
root. The trailing overlap becomes \(h\) and the number of
discharges is preserved. The head has no such records.

### Matching a proposed packed prefix

Propose \(T\) input ticks of the pair words, recording the
next pair as well. This one-step annotation has small grammars
by taking neighboring letters. Also propose the reflected
pair words on \(Y(0),\ldots,Y(T-1)\), equivalent to reversal
and a shift on a complete lap. Prepend the known ramp
\(Z(0),\ldots,Z(n-2)\). Use the available run records
through the last completed run at each site.

Check initial supports, consecutive pairs, neighboring copies
and exterior bits. In ordinary time at a zero the right bit
must persist, and at 11 the first bit stays positive. Thus
each positive run still has the stated left-bit pattern and
its final tick is a discharge. Each 11 stretch has length
less than \(n\), which can be required since it drains one
unit from the right per tick.

Check the matching of non-11 events and the labels at 10
as in the two-direction test above. **Omit the third-bit test
at 01.** Each mirrored 11 must follow a 10 or 11. Consuming
the 11s after each mirrored 10 gives a proposed amount \(q\)
for the corresponding normal discharge. Let \(m_i\) count
all positions consumed on edge \(i\). Require
\(m_{n-1}=T\) and nonnegative endpoint occupancies
\(m_{i-1}-m_i\) with the proposed supports, using
\(m_{-1}=T+n\).

In a completed positive run, index the discharges by
\(j=1,\ldots,r\). Let \(\gamma_j\) be the length of the
11 stretch immediately preceding discharge \(j\) in the
ordinary pair on the right. Then

\[
   \sum_j(1+\gamma_j)=a+b,\qquad
   \sum_j(1+q_j)=h+a.                                    \tag{2}
\]

The second identity follows by matching reflected zeros as
above, now using the proposed \(q\) at the preceding transfer
for \(h\). At a run ending on the last tick, equality of
the two consumed lengths follows from the endpoint zero test.
Check the two fields of each run record separately, using
the normal left edge for \(b\) and the right edge for \(\chi\).
Require

\[
 \gamma_j=q_j\quad(1<j<r),\qquad
 \gamma_r=q_r+(b-1)\quad(r>1).                            \tag{3}
\]

The second test is precisely where the extra bit enters.
Select the last discharges in runs with several discharges
on each of the two right-edge words. On the marked word
select \(b-1\) where the bit is set. The
[additive history test](additive-history.md) compares these
three lists exactly in polynomial time.

To see sufficiency, if \(r=1\) the amount is already
\(h+a-1\) by (2). Otherwise (3) gives
\(\gamma_r\ge b-1\), so all earlier discharges have
\(L=0\). They leave a singleton. The first sends
\(q_1=h+\gamma_1-1\) by subtracting (3) in (2). Every
later discharge starts its preceding 11 stretch with a
singleton and gains once per tick with \(L=0\). This gives
exactly the remaining amounts of (3).

In an unfinished run every discharge must still have
\(L=0\). If any have occurred, check that the trailing
11 stretch on the right is at least as long as that on the
left. This places every discharge before left activation.
Check \(q_1=h+\gamma_1-1\) directly, using the last positive
transfer from the preceding edge for \(h\), and compare
\(q_j=\gamma_j\) for all subsequent discharges in this
run. This includes the head with \(h=n\) and no left
activation. The checks now certify all normal updates by
induction from the packed row, including empty sites via
the transfer bits. Hence consumed lengths give the true
endpoint by the edge table. Check remaining reflected
columns directly from that endpoint as before.

The [online loop](idle_history.py) predicts the two sets of
pair words and the run records separately. It stops before
an interior packed visit by rejecting a head discharge
preceded by \(n-1\) consecutive 11s, with width one handled
directly. The endpoint itself may be packed. A missing run
record fails exactly at its closing tick. Each tick emits
pair records, so after binary search the next literal tick
exposes a failed prediction or an exhausted tape. Counts,
bounded scans and the additive test cost polynomial work.
The [tests](test_support_mirror.py) check all prefixes through
width 12 on packed laps, wrong records, and a compressed
history of \(28\cdot 2^{22}\) ticks.

### Comparing the growth hypotheses

Small grammars of the earlier \((S,U,LS)\) words imply the
pair criterion. The two run fields can be read by a finite
scan with \(O(n)\) states on those words. In the notation
of the [shorter clocks](idle-history.md), the full-time
pairs alone give \(E,K,B\), since the next \(S\) determines
\(L\) at a discharge and the preceding 11 length is visible.
The argument here avoids the gain list \(F\) by using
the marked run list. Conversely, the separate \(V,T\) or
\(E,F,K,B\) clocks omit timing that the present proof uses
in the full pair words. No implication between the complete
growth hypotheses in those two approaches is claimed.

### Why local matching of pairs needs care

Consider the two ordinary rows of width eight

    x = 30120101,       y = 30101210.

Both have period three. At site five, numbered from zero,
both inverse supports and both reflected supports repeat
110. Take the edges strictly before edge five from the
trajectory of \(y\) and the others from \(x\), on both
sides of the reflection. The shared bits agree everywhere.
The initial row \(30101201\) even has the required initial
clocks, since both originals have mass seven through site five.
Thus each individual edge satisfies the emission table with
its own labels. Yet the initial triple at five is 110, so
the site must empty, while the splice keeps it positive.
In this run \(b=2\) from the left and the right gives two
discharges with \(\gamma_2=0\), violating (3).
This example addresses local edge rules on general trajectories.
It leaves open whether the pair words alone suffice for a
packed counter with work polynomial in just n and the individual
pair ratios. The [product test](support-product.md) predicts
only pairs with an additional scale in the work bound.
