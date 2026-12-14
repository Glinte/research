# Independent sampling intervals for compressed histories

Choose **a different stride for every history**, even when their
common multiple would be enormous. Return detection still recovers
the ordinary period p. No divisibility between p and a stride is
required. The counter can choose the strides itself.

Take all history words of either [individual gaps and ties](carry-return-ties.md)
or [prefix parities](carry-return-patterns.md#two-parity-bits-per-gate)
on one lap, including intermediate gap words C in the first version.
For each full word X choose a positive integer m. Use its m lanes

    X[a], X[a+m], X[a+2m], ...            0≤a<m.

Let M be the largest chosen stride and Z the largest, over all
individual lanes and positive k, of the number of different length-k
factors divided by k. Use finite words and bound Z below by one.

**Theorem.** [Strides().packed(n)](carry_return_strides.py) counts p,
the terminal bit and the physical period deterministically in
poly(n,M,Z) bit work for **any** such choice, with no supplied strides.
The implementation uses the gaps by default. `Strides(circuit=Parities)`
uses the second criterion. A fixed stride can optionally be supplied
for any subset of keys, in which case the theorem uses choices agreeing
with those fixed values. Neither the construction nor the estimate
uses the least common multiple of all the strides.

The criterion can separate histories of interleaved independent
clocks. For example alternate two binary pulse trains of coprime
periods q,q+1 for two full joint periods. Each lane at stride two has
constant substring ratio, since a k-window of a pulse train has at
most k+1 possibilities until it spans the period, and thereafter has
at most as many possibilities as phases. Yet the full word has at
least q(q+1) factors of length 2(q+1), recording both phases at all
even starting indices in the first joint period. This example makes
no claim about the packed trajectory.

## Local verification

A frame is the collection of all observations in one sweep. For each
history maintain a separate [phrase predictor](local-history.md) per
lane. At certified prefix length t, lane a of stride m next occurs
after delta=(a−t) mod m ticks. If it offers d further letters, the
next block can take up to delta+md ticks without exhausting that
offer. For a literal request take d=0. Use the shortest such limit
across all lanes and histories, clipped at the current horizon.

A block of ticks is represented by strided words of their actual
lengths, rotating the lane indices so that offset zero corresponds to
the block start. Its first frame must equal one literal step from the
last certified state. Every other test in the two counters is a sum
of at most six letter maps, applied to the current or preceding frame,
required to vanish either exactly or modulo four. For one test take
the least common multiple q of **just its operand strides**, so q≤M⁶.
For each starting tick 1,...,q in the block check the test every q
ticks, offsetting terms using the preceding frame by −1. Each term
now samples a single lane at stride q/m. Take the earliest failed
tick over tests and residues using the [sum verifier](carry-return-linear.md).
The first failure is precisely the first incorrect frame, by the
original inductive proofs. This works unchanged with any uniformly
bounded number of operands and polynomial-bit moduli.

Given a grammar for Y, build Y[a::s] with s variants per rule. On
concatenation shift the right residue by minus the left length modulo
s. Restricting to any arithmetic subinterval then needs one ordinary
substring. This proves polynomial work for all the sampled comparisons.
The same operation compares a single grammar against any subsequence
of a stride-m word at stride b. Split the comparison into m/gcd(m,b)
residues so each involves exactly one original lane. The earliest
mismatch uses the [ordinary common-prefix procedure](local_history_words.py).

Accept the verified prefix and take a literal frame at the failure,
including at a zero limit. Each global round consumes a whole offered
copy somewhere, supplies a requested literal somewhere, forces a
mistake somewhere, reaches the horizon, or ends just before a
requested literal. In the last case that literal is due immediately
unless its predictor model changes, an event we also charge. Growth
of a prefix caused only by another predictor's failure requires no
charge on a successful but interrupted prediction.

## Full return test

At each [doubling horizon](carry-return-patterns.md#discovery-and-termination)
2h, test positive starts 1≤s≤h matching the length-h prefix. An
ordinary word's matching starts in such a short range form one
arithmetic progression, possibly empty. Here the ordinary word is
available only through its lanes.

For one history write s=a+mq for a fixed 0≤a<m and an unknown integer
q. For each i from 0 to min(m,h)−1 take the length of the prefix in
lane i. This length is at least the diameter of the allowed q range.
The matching copy in lane (i+a) mod m must start at

    q + floor((i+a)/m).

Use the [short-window search](local_history_words.py) on that lane.
Shift back by the displayed constant and intersect the progressions
for q. Convert to s and combine over a. These sets are disjoint and
their union is one progression by the ordinary-word property, so
its endpoints and number of elements suffice to obtain its step.
Intersect only these final progressions for the histories giving the
full post-sweep state. Equality of that state to the first one forces
a return by invertibility. Conversely p passes whenever p≤h. Stop at
the least common positive shift at the first successful horizon.
Read the terminal bit directly at index p/2−1 for even p.

## Automatic choice by reparsing

In one model of a history, count the following charges on its lanes.

* A lane consumes a whole proposed copy.
* A lane receives a literal it requested, or its prediction fails.

The [median and phrase bounds](local-history.md#3-finding-the-sources-without-the-words-in-advance)
apply to each lane separately. The authority for a literal is always
the true next frame or the already verified prefix. No charge is made
for a partial correct copy. Up to the last horizon, which is less
than 4p, a lane is the concatenation of at most four factors of the
one-lap lanes, **possibly of different residues**. Its ratio is at
most 4Z+3 by counting factors within pieces and across seams. Thus
for a good choice m the charges are bounded by poly(n,m,Z), even
with arbitrary interruptions. The O(n)-bit horizon bound uses p≤4ⁿ.

Try budgets B doubling from a fixed constant. At a budget, try
strides 1 through floor(√B) in order, independently for each
history. On exceeding B total charges in the current model, switch
only that history. For a new stride parse its lanes from the entire
already certified prefix of this history. A lane can propose copies
using its own earlier positions and compare them to the previous
model by the two-stride comparison above. Use the matching prefix,
take the correct literal at a disagreement, and reject this model
early if it exceeds B charges. The parser needs at most one final
truncation per lane during this reparse. Keep the matching model if
the prefix is exhausted. **All copies in the new model are of its
own earlier pieces.** Thus it has no dependency on a growing chain
of old grammar conversions. The previous grammar is used only for
comparisons and single-letter reads.

For each history at a budget at least M² and the good model's charge
bound, the schedule includes a model which cannot be discarded. This
bounds the number of attempts, charges and global rounds by
poly(n,M,Z). A fixed supplied stride can simply be kept without a
budget test. Grammar additions by literal, copy or slice have the
same polynomial bound, using balanced ropes. The sizes of all local
comparisons and arithmetic progressions therefore stay polynomial as
well. This proves the claimed bit cost including discovery. The
[tests](test_carry_return_strides.py) cover independent strides,
model changes, differences at prescribed ticks, and a long history of
period five represented with stride seven.

## Different strides on different intervals

**Stronger theorem.** Each history may be partitioned independently
into at most H contiguous blocks. Use a separate stride at most M on
each block, measured from its own beginning. Let Z be the maximum of
one and the substring ratios of the individual lanes **within** the
blocks. [Piecewise().packed(n)](carry_return_piecewise.py) computes the
same answer in deterministic poly(n,H,M,Z) bit work. Neither block
boundaries nor strides are supplied. The choice of gap or prefix
parity criteria works as before.

This also allows different sorts of clocks on two sides of a long
transient. The two sides need never share a common sampling interval.
There is no bound here showing that subexponentially many such blocks
with subexponential strides and ratios suffice on packed laps.

### Discovery by closing blocks

In the previous algorithm replace reparsing by the following rule,
independently in each history. In an epoch with budget B, make B
passes through the choices 1,...,floor(√B), then double B. Give each
choice B individual predictor charges on its lanes. As soon as this
number is exceeded at the end of a round, freeze that block as it
stands and try the next choice on a **fresh** block starting at the
next tick. All equations during any round apply to just the active
blocks. Checking their first frame literally already enforces the
transition across any boundary.

For the proof repeat the optimal one-lap partition up to the
last horizon, using at most 4H pieces. Within any one such piece,
starting a fresh block anywhere and using its correct stride gives
lanes which are factors of its lanes up to a change of residues. Thus
there is a uniform poly(n,M,Z) bound on the charges before leaving
that optimal piece. At a budget at least this large and at least M²,
**every failed pass** must cross an optimal boundary. Indeed the
stride for the piece containing the first tick of the pass occurs
in that pass. If still within the piece then, it cannot spend its
budget until the piece has ended. Distinct failed passes use disjoint
intervals of ticks. Therefore an epoch with B≥4H at such a budget
cannot end before the computation does. This bounds all attempts,
charges and frozen blocks by a polynomial in the indicated parameters.
The round bound still holds because reaching a new block at any
history is itself a charged event.

### Matching across block boundaries

Suppose a single word T of length 2h has J strided blocks, as can
happen after this discovery procedure. The goal is to find all
shifts s from 1 to h with T[s:s+h]=P, where P=T[0:h]. Here and below
slices omit their upper endpoints.

Equality of two arbitrary slices is inexpensive. Overlay their
boundaries and within each common piece compare every residue modulo
the least common multiple of the two relevant strides. This uses the
sampled grammars from the earlier proof. Binary search gives common
extensions to the right or left. No interleaving is materialized.

Split the proposed shifts into O(J) consecutive groups, each of size
at most max(1,floor(h/(4J))). A singleton requires just equality. In
a group with shifts s₀,...,s₀+w, overlay the boundaries in P and in
T[s₀:s₀+h]. Choose a longest common piece and trim w letters from
its right. The remaining interval [u,v) has length at least w since
there are at most 2J−1 original pieces. For all shifts in this group
P[u:v] is in one block and T[s+u:s+v] stays in one block.

Find all shifts matching this anchor. With q the least common
multiple of the two strides, split the offset s−s₀ by residue modulo
q and compare the q lane projections using the short-window search.
Just as for one stride the diameter of the quotient range is at most
every nonempty lane length. Combine the results into one progression.
If there is only one possible shift, test equality on the full word.

Otherwise let the first and last surviving shifts be a and b with
step d≤w. The anchor in P and the whole interval [u+a,v+b) in T
are d-periodic. Compute the maximum extensions of these periodic
intervals on each side inside their respective words. A right
extension is the common prefix length starting at the right endpoint
and d positions earlier, capped at the word end. Use the analogous
common suffix at the left endpoint and d positions later. Call the
right extension lengths p and t respectively.

* If p<h−v, there is a first break of the period within P to the
  right. A full match must align that break with the first break in
  T, forcing s=b+t−p. Retain at most that shift.
* Otherwise T must extend far enough to cover the matched length.
  Keep only s≤b+t−p.

With left extension lengths p' and t', a break within P similarly
forces s=a+p'−t'. In the absence of that break require s≥a+p'−t'.
Check any lone candidate by full equality. If several still survive,
P is d-periodic throughout and each corresponding portion of T is
d-periodic throughout. Their common anchor contains a full period,
so every surviving shift is correct. Finally combine the disjoint
results over the groups into one progression. The tests in
[test_carry_return_piecewise.py](test_carry_return_piecewise.py)
include intermediate breaks on either side, changing strides during
packed discovery, and a 31,457,280-tick compressed word with two
strides and period five.
