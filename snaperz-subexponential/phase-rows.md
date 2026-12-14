# Discovering the phase of a state from its possible endings

The [counter](phase_rows.py) constructs a table of the canonical
states with their exact times. It reads a **state** as its input,
one cell after another. It can count without listing the states
or stepping through the times.

Use inverse time. Put \(F(x)=t\) if \(x=I^t R_n\) with
\(0\le t<p_n\), and \(F(x)=\infty\) otherwise. At each cut, for
each prefix \(a\) which occurs on the lap, set

\[
      m(a)=\min_b F(ab),\qquad R_a(b)=F(ab)-m(a).
\]

A row \(R_a\) lists all possible endings with their **relative**
times. Take \(d_i\) to be the number of different rows at prefix
length \(i\) and \(d=\max_i d_i\). In particular
\(d_0=d_n=1\).

**Theorem.** From \(n\) alone one can construct \(F\), find
\(p_n\), count terminal visits and compute the physical pulse
count in deterministic \(\operatorname{poly}(n,d)\) bit work.
The construction needs at most

\[
                 \sum_{i=0}^{n-1} (n+1)d_i d_{i+1}
\]

first-error corrections. The growth of \(d\) remains open.

This allows a different transition table at each depth. Even the
table sizes and the set of possible values of each cell on the lap
are discovered during the computation. A bound on the width of
a supplied deterministic additive representation would suffice
without a separate bound on the cost of finding it.

## Weighted diagrams

A path from the source to the sink reads all cells once, in order.
Each node has at most one outgoing arc per letter. The function
value is the sum of costs on the path, or infinity if the path is
missing. Use a single sink, remove dead nodes and pull the minimum
remaining cost back from each node to its incoming arcs, including
an initial cost at the source. Thus costs on arcs are nonnegative
and the minimum suffix cost at every node is zero.

In this form two prefixes at the same node have the same normalized
row. Conversely the exact rows give a diagram with one node per
row at each level. The arc for \(c\) at \(a\) has cost
\(m(ac)-m(a)\) and points to \(R_{ac}\) if \(ac\) occurs.
Both are determined by \(R_a\). Consequently \(d_i\) counts the
minimum possible number of live nodes at depth \(i\).

For normalized nodes \(u,v\) on the same level define

\[
 D(u,v)=\min_{b:u(b)\ne v(b)}\min(u(b),v(b)).
\]

An empty minimum is infinity. This table is easy to compute from
the sink up. For a letter present at only one node use its arc cost.
When two arc costs differ, take the smaller one. Some ending achieves
that cost and the other side cannot achieve it there. For identical
costs add the cost to the distance of the two destination nodes.
Take the minimum over letters. This also compares whole diagrams
by treating their initial costs as a single extra arc.

## Learning from an initial segment

Suppose a diagram \(G\) agrees with \(F\) below time \(T\). This
means that all entries of cost strictly below \(T\) on **either**
side coincide. They need not be the only finite entries of \(G\).
Call a prefix visible if \(m(a)<T\). Its exact minimum and its row
below \(T-m(a)\) are known from \(G\).

At each depth order visible prefixes by their first times. There
are no ties, since only one state occurs at each time. Keep a prefix
\(a\) as a representative if no earlier prefix agrees with its row
below \(T-m(a)\). Otherwise send it to the **earliest** agreeing
prefix. That prefix is itself kept. If an earlier one agreed with it
at its own longer horizon, transitivity at the shorter horizon
would contradict the choice.

These decisions have three useful properties.

1. Every kept prefix is the earliest of its true row type. It stays
   kept at every later horizon because each earlier prefix already
   has a distinguishing witness.
2. A kept prefix has a kept parent. If \(a\) is sent to \(a'\),
   then for any visible \(ac\) one has
   \(m(a'c)-m(a')=m(ac)-m(a)\). The row at \(a'c\) agrees with
   that at \(ac\) below \(T-m(ac)\), and \(a'c\) is earlier.
3. For any prefix, its destination can only move **later** in the
   order of first times as \(T\) increases. Every earlier rejected
   candidate remains rejected. This applies also to the final
   choice of itself as a representative.

Thus the algorithm needs only one-letter extensions of already
kept parents. From each such parent, using its original node in
\(G\), take all arcs giving first time less than \(T\).
Consider these extensions in order of first times, comparing each
against the previously kept nodes on its level by the table \(D\).
The earliest agreeing prefix is present by properties 1 and 2.
Copy the arc with its original cost and the chosen new destination.

The result \(H\) agrees with \(F\) below \(T\). Prove this from
the sink upwards. At a kept parent each outgoing letter has the
correct minimum if visible and cannot produce an entry below the
threshold otherwise. On a copied arc the destination gives the
correct row below \(T-m(ac)\), by induction at the destination's
own, at least as long, horizon and the comparison accepting the
arc. This proves the claim at the source.

## Getting the next correction without knowing any times

Start from the all-infinite function \(H\). Given the current
prediction form

\[
     G(R_n)=0,\qquad G(x)=1+H(Ax)\quad(x\ne R_n).
\]

The unique solution of \(G=H\) is \(F\). On the canonical orbit
this follows by induction from the packed state. A finite value
on another cycle would have to increase strictly around that cycle.
One may work on all nonnegative length-\(n\) words, since the sweep
is a permutation on each finite mass shell.

Construct \(G\) by composing the diagram with one sweep. For each
node of \(H\), group completions by the incoming value \(c\) at
the next gate. If the required output is \(a\) and the next
incoming value is \(d'\), recover \((c,b)=g^{-1}(a,d')\).
Make an arc for the unread letter \(b\) into the corresponding
child diagram. This is deterministic since \(g(c,b)\) is unique.
At the last cell the carrier itself is the required output.
At the top the initial carrier is the first input letter.
Normalize, add one, and replace the value at the packed state
with zero by copying its path. Every carrier is at most \(n\).
Indeed the predictions have total mass \(n\) on every finite
path. This holds initially and is preserved by the sweep. When
two prefixes are identified in the learning step, their common
first ending proves they have the same mass, preserving the claim.

If \(H=G\), stop. Otherwise let \(t=D(H,G)\), with the initial
costs included. Then **\(G\) agrees with \(F\) up to and including
time \(t\)**. In fact if the first error of \(H\) against \(F\)
is at \(s\), applying the displayed rule makes every error occur
at time at least \(s+1\), since \(F\) satisfies that same rule.
Hence \(s=t\). Use \(G\) at threshold \(t+1\) for the next learning
step. This handles spurious entries, even if several have the same
time or if the first error is later than the entire lap.

## Work and checks

A correction must change a copied arc or insert a new one, since
it corrects an actual error. The initial step inserts the path of
the packed state. Each kept parent and letter has a fixed cost on
first insertion. Its destination moves through at most \(d_{i+1}\)
true representatives by property 3. This proves the correction
bound. Every cost copied is a difference of actual first times,
so even before certification a path costs at most \(np_n\), with
\(O(n)\) bits. Table sizes, comparisons, normalization and the
construction of \(G\) are polynomial in \(n,d\). Finally count
paths in the certified graph and those with final letter one.
The [terminal parity identity](canonical-membership-counting.md)
gives the pulse count.

The [tests](test_phase_rows.py) compare the table with every
Catalan state through width 13 and check the learned widths
against direct minima. In a separate test the binary counter
on 96 bits, with the most significant digit read first, gives
just one row per level. Feeding the learner only through the
first error on each round recovers all \(2^{96}\) times in
97 corrections. Its full table is used as the error oracle in
that test. The Snaperz counter uses the one-sweep equation.

At Snaperz width 16 the period is 466, the largest level has
120 nodes and 440 corrections are used. At width 13 the period
is 129 and the learner makes 135 corrections, including one at
time 214. Small examples do not show a large saving.
