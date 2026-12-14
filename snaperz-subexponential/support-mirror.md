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
