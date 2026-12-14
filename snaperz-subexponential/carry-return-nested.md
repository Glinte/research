# Concatenation grammars with interleaved terminals

The [independent strides](carry-return-strides.md) allow a history
word to be split across several arithmetic progressions. Here we also
allow **reuse** of such an interleaved word inside larger concatenation
grammars, including repeated uses at different alignments.

Besides integer letters and binary concatenation rules, permit a rule
`interleave(Y_0,...,Y_(m−1))` of length N equal to the sum of the lane
lengths. The lane lengths are required to be the counts of indices
0≤i<N in the corresponding residues modulo m. The resulting word X
satisfies X[a+mt]=Y_a[t]. Count all lane references towards grammar
size and bound the maximum number of interleaving rules along any
root-to-letter path by a constant D. Call this the depth, counting
only interleavings. Ordinary grammars have depth zero.

## Operations at fixed depth

[NestedWords](carry_return_nested_words.py) supports the following
operations in deterministic polynomial bit work for fixed D. Include
letter bit sizes and the logarithm of word length in the cost.

* Concatenation, slicing, random access and length-preserving letter
  maps work as for [ordinary grammars](local_history_words.py), treating
  interleavings as terminals of the outer concatenation tree. On
  entering such a terminal, a slice rotates its lanes and takes
  contiguous subintervals of them.
* Sampling at stride s is polynomial also in s. Use one variant per
  residue of each concatenation rule. Sampling an interleaving of m
  lanes visits a cycle of m/gcd(m,s) lanes. In each, take the indicated
  subinterval sampled at stride s/gcd(m,s), then interleave the
  results in that cyclic order. This needs one recursive sampling
  within each lane, at one lower depth, with stride at most s.
  Crucially, if the sampling stride is m, the result comes from a
  **single lower-level lane**.
* Short-window pattern matching and the first nonzero sum of a
  bounded number of words work as proved next. Neither operation
  requires constructing the ordinary grammar of an interleaving.

### Matching

Search for a nonempty pattern P in T at starts in [lo,hi], with
hi−lo≤|P|. Use the [ordinary crossing algorithm](local_history_words.py)
on outer concatenations, with one extra case. If the pattern is an
interleaved terminal, use the case immediately. Otherwise when the
ordinary search descends the text and reaches an interleaved terminal,
use the case for the starts wholly contained in this terminal. Matches
strictly crossing an outer seam are still covered by the ordinary
crossing table.

In the extra case at least one operand is an interleaved terminal of
stride m. Split the allowed starts by residue modulo m. In one residue
write them as a+mt, 0≤t≤q. For each nonempty lane P[i::m] match it at
starts 0,...,q in T[a+i::m], trimming T to the needed length. The
lane length is at least q by the initial width bound. These are
short-window searches with the sum of the two operands' depths
strictly smaller, since the terminal operand became one lane. Intersect
the progressions for t and combine over a using the ordinary-word
progression property. Within one level the outer crossing table has at
most one entry per pair of nodes. Each entry needs only constantly
many shorter pattern searches and each search visits polynomially
many outer text nodes. The new cases make polynomially many calls on
smaller depth, with polynomial-size inputs for each. This proves the
bound by induction.

### Sums

Use the [dyadic sum scan](carry-return-linear.md) with its margins
and group certificates. At a candidate interval each operand normally
gives a template crossing an outer concatenation seam. If one operand
instead has its enlarged interval inside an interleaved terminal, use
that terminal's stride m. Split the current interval into residues
modulo m. Sample **all** the operands at each such residue within this
interval and find the first nonzero sum recursively, converting each
answer back to its original position. Again one operand reduces in
depth and the others do not increase. This case completely decides
the interval, so it causes no further descents in the outer dyadic
scan. The bound on outer visits is unchanged. This works over the
integers or modulo any supplied integer M≥2.

The [operation tests](test_carry_return_nested_words.py) use literal
comparisons at depths up to three, late sum failures, and two pulse
trains with coprime periods interleaved and repeated. The tests also
exercise the interleaved terminal cases of both base algorithms.

## Learning a depth-one grammar

**Theorem.** Suppose every history over one lap in either of the two
[strided counters](carry-return-strides.md) has a depth-one grammar
of size at most g. The [learner](carry_return_nested.py) computes p,
epsilon and the physical period from n in deterministic poly(n,g)
bit work. The grammars, their sizes and all choices of interleaving
strides can be unknown. It also constructs a separate depth-one
grammar for each history within this bound.

This criterion includes the piecewise stride criterion, by simply
concatenating the separately interleaved blocks. Here a small grammar
may expand into exponentially many blocks. There is no proof of the
needed growth bound on packed histories.

### A decomposition used only for the proof

Read one target grammar from left to right, descending each outer
concatenation rule only on its first encounter. On each later
encounter its whole expansion has a copy ending before the current
position. This gives O(g) consecutive pieces of three possible kinds.

1. A copy lying wholly before the piece begins.
2. An interleaving with stride m≤g, each of whose lanes has an
   ordinary grammar of size at most g.
3. A literal letter.

Using the same decomposition over the first four laps costs O(g)
pieces. Every contiguous factor of a piece of type 2 has lanes which
are factors of its original lanes up to a change of residues. These
lane factors have substring ratio at most g, by the ordinary grammar
seam bound. A factor of a copy still has an occurrence wholly before
that piece. The learner needs only the bounds implicit in this
analysis.

### The two kinds of anchors

Learn the histories separately, subject to the same simultaneous
verification as in [the stride algorithm](carry-return-strides.md).
Within one history keep a list of committed pieces, with an anchor
on the last letter of **every** piece. These pieces may differ from
the decomposition above. A committed piece is either

* a literal or a copy except possibly for its last letter, with that
  copy lying wholly before the piece, or
* an interleaved block whose complete lanes have been added to the
  dictionary for its stride.

A dictionary is a single ordinary word, the concatenation of all
lanes deposited in it, in order of deposit. Its own anchors split it
into phrases, each having a copy wholly before its start except
possibly for its last letter. Hence every nonempty dictionary factor
has an occurrence containing an anchor. Otherwise its first occurrence
could be moved earlier. For a factor of the committed outer word the
same argument shows its earliest occurrence either hits an outer
anchor or lies entirely in one deposited block. In the latter case
each of its lanes is a factor of the corresponding dictionary. No
agreement between the source locations of those lanes is required.

### One phrase, one scale at a time

Use a common budget B, restarting from scratch with B doubled when any
history would need more than B outer phrases. An outer phrase starts
with one literal, committed separately. At each power of two s, extend
the phrase from length s to 2s. Try the following modes in order,
always starting the next attempt where the preceding one stopped.
Each nonempty attempt contributes a **single** new committed piece.

* **Earlier copy.** Let b be the starting index of the phrase. Use
  the [ordinary median predictor](local-history.md#3-finding-the-sources-without-the-words-in-advance)
  for the whole current phrase against the prefix before b, using its
  outer anchors. At each anchor a it searches starts in the two
  windows [a−s+1,a] and [a−2s+1,a−s], requiring room for one more
  letter before b. Stop this attempt when no possible extension is
  found in these windows. Any extension of the phrase through length
  at most 2s having a previous occurrence containing an anchor would
  have been found. The emitted portion except possibly its last
  letter has an earlier copy. Indeed every successful copy extends a
  match for the entire phrase prefix, and only the last new literal
  can lack such a match. Thus this attempt needs one outer anchor.
* **Dictionary reuse.** Try each nonempty dictionary at an allowed
  stride m. Learn the remaining chunk with one ordinary predictor per
  lane using that dictionary as the fixed earlier prefix and its
  anchors for the median search. The first letter of each lane is a
  literal. Allow only a single phrase per lane. When a nonempty lane
  cannot extend from the dictionary, stop the attempt just before the
  next letter of that lane is needed. A lane which will not be used
  again this scale cannot force an early rejection. On stopping, or
  reaching the scale end, append each emitted nonempty lane to the
  dictionary with just its final position as a new anchor. The same
  previous-copy property holds in this dictionary.
* **Fresh lanes.** Try each m from 1 through floor(√B), the allowed
  strides. Start m ordinary predictors with empty histories, as in
  [the piecewise algorithm](carry-return-strides.md#different-strides-on-different-intervals).
  Stop when their total charges exceed B, or at the scale end.
  Deposit their lane words with anchors at every completed ordinary
  phrase end and at the end of each nonempty lane. These anchors
  satisfy the stated dictionary property.

A return to the first mode occurs at the next scale. If all modes
run out before reaching 2s, start a new outer phrase. At a horizon
inside an attempt, the current verified history is still a grammar,
by appending its current copy-mode suffix or interleaved partial
lanes. All search windows and sum tests therefore use only the
operations proved above.

### Charging outer phrases

Take B large enough to include all strides of the decomposition and
all ordinary lane charges of any factor of a type 2 piece. Such a B
is polynomial in n,g by the [ordinary predictor bound](local-history.md).
Consider a phrase ending after all modes failed at a scale. Include
the next requested letter when testing whether its prefix could fit
in a single decomposition piece. It cannot fit in a literal. For a
copy, its earliest occurrence before b either hits an outer anchor,
contradicting failure of the first mode, or lies in one previously
deposited interleaving. The corresponding dictionary attempt would
then have found continuations for all its lanes, even starting at a
later offset of the attempted extension. This contradicts its
failure. In a type 2 piece the fresh attempt for its stride could
not have exhausted its budget. Thus each completed phrase charges a
boundary of the decomposition after the phrase start and at or before
the next phrase start. These charges are disjoint, bounding the
number of phrases by O(g). Once B also covers that bound, the learner
succeeds without further restarts.

### Accounting for the construction

There are O(n) scales per phrase and O(1+√B) attempts per scale.
Each attempt adds at most one outer anchor. Reuse adds at most m
dictionary anchors, regardless of the number already present. A
fresh attempt adds O(B+m) such anchors by its stopping rule. Thus the
anchor counts are polynomial before estimating the running time of
any median searches. Each individual copy or reuse predictor uses
only one phrase, so the median bound on its charges is polynomial
in these anchor counts and the bit lengths of the indices. Those
lengths are O(n+log(B+1)) since dictionaries receive at most the
number of emitted letters. Attempts ending in a partial copy can
charge their own termination. Every global round charges a predictor,
an attempt, or a doubling horizon, as in the stride proof.

The persistent grammars gain only polynomially many rules in each
round. The words being stored use just copies, concatenations, lane
slices and interleaving. Sampled and mapped grammars created for
verification are temporary, with no need to take them as new input
for later proposals. At most four laps are used by the same prefix
match return test, now on the outer grammar. This proves the claimed
cost, including all restarts.

Run `python3 -m unittest test_carry_return_nested test_carry_return_nested_words`
for the [learner tests](test_carry_return_nested.py) and grammar
operations. The former also check the earlier-copy property of the
actual dictionary anchors by literal searches and exercise all three
modes on interleaved pulses of periods 17 and 18.
