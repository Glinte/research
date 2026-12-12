# Periodic intervals expand in compatible towers

Use a [compatible erodible tower](peak-gap-tower.md) from
width one, with at most \(K\) particles added per step.
Suppose the primitive terminal word at **each proper level**
can be partitioned into at most \(R+1\) pieces of periods
at most \(B\). Both the periods and the phases are allowed
to change between pieces and levels.

**Theorem.** With \(C=\operatorname{Catalan}(K+1)\), the
primitive state period \(P\) at the top obeys
\[
 \log P=O\big(C^2 B(R+1)^2\big).
\]
In particular at fixed \(K,B,R\) there is a uniform bound
independent of width and of the number of lifts. A sequence
of exponential periods with fixed \(K,B\) needs at least
\(\Omega(\sqrt n)\) breaks at some proper level.

The [algorithm](peak_gap_tower.py) has a stronger running
time guarantee than literal use of this period bound. For
example it handles polynomial \(R\) at fixed \(K,B\) in
polynomial time. The theorem constrains the primitive
periods themselves, even when intermediate terminal
observations lose a factor of the state period.

## A local periodicity rule

A piece of period \(b\) is a consecutive interval of a
bi-infinite \(b\)-periodic word. Two such words of periods
\(p,q\) agreeing on \(p+q-1\) consecutive letters agree
everywhere. Indeed a shift by \(q\) preserves the letters
of the first word on \(p-1\) consecutive residues modulo
\(p\), by comparison with the second word. The missing
comparison follows as the shift permutes the residues.
Thus both words are \(q\)-periodic and agree on at least
\(q\) consecutive letters.

In a bi-infinite terminal sequence \(w\), mark the starts
of length-\(2B\) intervals **not** of any period at most
\(B\). A consecutive interval \([a,b]\) of unmarked starts
gives a single periodic piece of period at most \(B\)
on \([a,b+2B-1]\). Adjacent windows overlap in \(2B-1\)
letters, so their periodic continuations agree by the
preceding observation. A primitive word of length \(d\)
with the stated partition bound has its marked starts
covered modulo \(d\) by at most \(R+1\) intervals of
length \(2B-1\). These lie just before the breaks, including
the break at the end of the word.

Consider one lift adding \(k\le K\) particles. Suppose
\([a,b]\) consists of unmarked lower starts and has length
at least
\[
 G=(R+2)(C+1)B.
\]
Let \(p\le B\) be the lower period there. The active
state on \(k+1\) places follows a partial injection
for each full \(p\)-letter input block. During \(C\)
successive complete blocks a boundary state must recur.
Injectivity places the initial boundary itself on the
cycle. The active trajectory, and hence the upper
terminal bits, are therefore periodic with period \(pq\)
for some \(q\le C\) throughout \([a,b+2B-1]\).

In fact those same upper bits have this periodic continuation
on the longer interval \([a-k,b+2B-1]\). The active
state just before \(a\) determines the \(k\) most recent
upper bits, by the [endpoint formula](peak-gap-scanner.md).
These bits are therefore the same for the actual past
and the indefinite periodic repetition just constructed.

Suppose also the upper primitive word has length \(d'\ge G\)
and is partitioned as in the theorem. The first \(G\)
ticks starting at \(a\) include at most \(R+1\) breaks,
including a possible wraparound. One subinterval has
length at least \((C+1)B\) with upper period at most \(B\).
Its continuation agrees with the upper \(pq\)-periodic
continuation everywhere, since \(pq+B-1\le(C+1)B\).
Thus the **entire** interval \([a-k,b]\) consists of
unmarked upper starts. This expansion uses no fixed common
period across layers.

## Contraction of the remaining components

Set
\[
 D=(R+1)(G+2B).
\]
Call a partitioned level large if its primitive terminal
length exceeds \(D\). It must have a marked start, since
a completely unmarked sequence has period at most \(B\).
It also has a gap of at least \(G\) consecutive unmarked
starts. Indeed after removing the at most \(R+1\)
covering intervals there are at most \(R+1\) cyclic gaps
and their total remaining length exceeds \((R+1)G\).

Fill the gaps between marked starts having fewer than
\(G\) intervening unmarked starts. The resulting components
on the integer line are finite intervals of length below
\(D\). To see this, one may instead first mark the entirety
of every covering interval, then fill short gaps. This can
only enlarge the set. Within one component there are now
at most \(R+1\) intervals of length \(2B-1\) and at most
\(R\) intervening gaps shorter than \(G\).

Across a lift between large levels, every unfilled gap
of the lower sequence survives upstairs and expands \(k\)
places to its left by the local rule. These expanded gaps
are still too long to be filled. Hence the upper
components lie inside the lower components with \(k\)
places removed at their right ends. A component can
split or disappear. No merging of components across
a surviving gap is possible.

Since a large level needs at least one mark, the sum of
added widths during any consecutive run of large levels
is less than \(D\), counting steps between large levels.
This is the width bound on sustained amplification.

## Returning to the state clock

Let \(d_i,P_i\) be primitive terminal and state periods.
The lift law gives
\[
 d_{i+1}\mid d_i q_i,\qquad
 P_{i+1}=\operatorname{lcm}(P_i,d_i q_i),\qquad
 q_i\le \operatorname{Catalan}(k_i+1)\le4^{k_i}
\]
for the corresponding added width \(k_i\). Also
\(q_i\le C\). At the first large level in a run the
terminal period is at most \(CD\), as the singleton has
period one. The total width inside the run then bounds
every proper \(d_i\) by \(CD4^D\).

All \(d_i q_i\) are thus at most \(M=C^2D4^D\), even
for the last step whose output has no partition promise.
Their prime factors are at most \(C\) by the divisibility
law and \(d_0=1\). Taking the least common multiple can
use at most one maximal prime power per prime, each at
most \(M\). Hence \(P\le M^C\), proving the claim because
\(D=O(CB(R+1)^2)\).

Run `python -m unittest peak_gap_contraction_test`
for checks of the local extension, its direction, and
the overlapping-window rule.
