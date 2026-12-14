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
write them as a+mt, 0≤t≤q. For each nonempty lane P[i::m], put
j=floor((a+i)/m) and b=(a+i) mod m. Match that lane in **all** of
T[b::m] at starts j,...,j+q. Subtract j from the results to recover
the values of t. These remain short-window searches since every
nonempty lane has length at least q by the initial width bound.
Intersect the progressions for t and combine over a using the
ordinary-word progression property.

The terminal operand becomes one lane, reducing the sum of depths.
At fixed depth this already gives a polynomial bound by induction,
since one outer crossing table has a polynomial number of calls.
Keeping complete text lanes will also give the stronger uniform bound
below.

### Sums

Use a single [dyadic sum scan](carry-return-linear.md) with its
margin certificates for integer or modular sums. The following
modification handles all terminal reductions inside the same scan.
It is implemented by `_lane_nonzero` in the [word operations](carry_return_nested_words.py).

A node asks about b positions starting at x with step d, initially
the whole interval with step one. Keep the smallest bad index found
so far, initially the exclusive end. Skip nodes starting at or beyond
that index. At a singleton evaluate the sum directly and update this
bound on failure.

For longer nodes let k be the least power of two ≥b, let a=x mod d,
and let u=floor(x/d). Work inside the lanes X_j[a::d]. If the
enlarged interval [u−k,u+2k) is available within the query, try to
obtain the ordinary template crossing a seam for each lane.

* If the enlarged interval in a lane lies inside an interleaved
  terminal of stride m, split the current b positions into residues
  modulo m. Each nonempty child starts at x+id for 0≤i<m and uses
  step dm. Visit the children by depth-first search.
* With all seam templates, use the usual rule and bin groups and
  the usual field or modular update with scale k. Include (a,d) in
  the group key, and replace the old parity by floor(2u/k) mod 6.
  A successful certificate skips the whole node.

In the absence of margins or after an unsuccessful certificate,
bisect the b positions into lengths floor(b/2) and ceil(b/2).
Visit the first half first, again by depth-first search.

**Why the certificates remain valid.** On visiting a node at x
which has not been pruned, every earlier position in its own lane
within the query has already passed. Indeed any such position and
x agree modulo every step on the way to this node. Their paths
cannot first separate at a residue split. They separate at a
bisection, where the earlier half was processed first. No earlier
position in this lane could have been pruned, since the current
smallest bad index only decreases and is still greater than x.
The claim follows inductively with each successful certificate.

For fixed (a,d,k), nodes are disjoint in their lane. Bisections
decrease the scale strictly and residue splits increase d strictly.
Their lengths exceed k/2, so starts in the same phase modulo six
as above differ by at least 2k. Thus a prior basis row in the same
group has its entire enlarged window before the current start.
All its positions have passed by the lane property. The ordinary
determinant argument applies, certifying even the k positions
beginning at u, which include all b requested positions. This proves
the induction and shows that the final smallest failure is exact,
even when the first failure visited comes from a later position.

The [operation tests](test_carry_return_nested_words.py) include
literal comparisons, out-of-order failures at different residues,
checks on clipped intervals with composite moduli, and two pulse
trains with coprime periods interleaved and repeated.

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

## Arbitrary fixed depth

**Theorem.** For every fixed D≥1 the same conclusion holds when
each history has a grammar of interleaving depth at most D and size
at most g. Use `Nested(depth=D).packed(n)`. The exponent of the
polynomial bound may depend on D. The proof does not give a uniform
polynomial bound when the depth grows with n.

### Recursive dictionaries

At each level store a dictionary consisting of a word, its outer
anchors, and a dictionary one level lower for each stride used. Its
invariant is that each piece ending at an anchor either

* has a strictly earlier copy of all but its last letter before the
  piece begins, or
* is an interleaving whose separate lanes occur in the dictionary
  immediately below for its stride.

The second alternative is absent at depth zero. Any factor of a
dictionary either has an occurrence containing an anchor or its
**first** occurrence is internal to one piece of the second kind.
In that case all the lower-level factors are present. This invariant
also describes a fresh learner's committed prefix at any moment.

Two different tasks occur recursively. A **fresh** parser learns a
word assuming a small grammar. A **reuse** parser has a frozen source
dictionary and must be able to read a word if it occurs anywhere in
that source. The reuse parser can read other words too. The needed
property is one-sided. Whenever it has read a prefix and refuses to
take the next letter, no extension by even one letter can occur in
its source. Both parsers deliver the consumed word as a dictionary
with its own outer anchors and lower dictionaries for eventual
insertion. They may be stopped even within an attempt.

At positive depth the fresh parser runs the previous procedure.
At a reuse attempt with stride m give each of the m lanes a reuse
parser one level lower, with a frozen copy of the dictionary for m.
At a fresh attempt give each lane a fresh parser one level lower
starting from scratch. Stop the attempt when the next **required**
lane can no longer continue, or on reaching the scale end. At the
bottom use ordinary predictors as before, with their total charge
budget in a fresh attempt. In a reuse attempt each bottom predictor
is limited to one unfinished phrase over its given source.

A positive-depth reuse parser learns only **one** outer phrase.
It uses the same scales and first-letter convention. Its copy mode
always uses the frozen source word and anchors as the earlier prefix.
Its dictionary attempts always use the source's frozen lower
dictionaries. There are no fresh attempts. Once all available modes
at a scale have failed it refuses to extend the word. The parameters
of a frozen dictionary guarantee all its used strides are tried.

Prove the stated reuse property by induction. At the bottom a
possible extension in the source would have been found by the ordinary
anchor search. At positive depth, suppose a prefix with its next
letter occurs in the source but the parser refuses that letter. Its
length lies within the present scale. If an occurrence touches a
source anchor, the copy attempt could not have stopped strictly
before that length. Otherwise the earliest occurrence is internal to
an interleaving. For its stride the attempt, even if it starts partway
through that prefix, has all lane continuations through the needed
letter available in the lower source. Induction excludes its failure.

### Appending the results safely

In a reuse call keep all additions separate from the frozen source,
including at lower levels. The outer copy references of its result
use the frozen word, and all lower reuse calls read only **frozen**
subdictionaries. Thus one may append its result to a dictionary which
still has the original frozen prefix at every level. The earlier-copy
invariant survives even when several results are appended in another
order. The lower lanes are also present after appending their results
recursively. No reference in a reuse result depends on the source
remaining adjacent to the new data. In contrast, a fresh result is
self-contained at every level and can be appended as a whole to any
dictionary. Its internal relative order is preserved at every level.
A partial attempt is sealed by treating the letters already consumed
as its entire deliverable. This uses exactly the same earlier-copy
property except for a possible new final letter of a copied piece.

The ordinary first position of a phrase and any unsuccessful last
literal needed to test an offer both come from a verified frame.
A parser which has run out in advance on an unused lane cannot force
a stop until the next time that lane is due. These details ensure
that the one-sided reuse property and all the dictionary invariants
apply to the simultaneous online process.

### Fresh calls and the work bound

A factor of the expansion of a size-g, depth-d grammar has the same
O(g)-piece decomposition used above, intersecting the pieces with the
factor where appropriate. There is one subtlety. A copy in the
original decomposition might point **outside** the factor. Instead
first take the grammatical slice, retaining full outer subtrees
interior to the factor and at most two partial endpoint paths. This
uses O(g) outer nodes. A partial endpoint interleaving restricts its
lanes to contiguous lower-level factors and rotates their order.
Now traverse the sliced grammar by first encounters. This makes every
copy internal to the new factor. The fresh lower tasks are factors of
lanes in the original grammar at one smaller depth. Empty lanes need
no parser beyond the trivial empty prefix.

Inductively there is a polynomial budget sufficient for all fresh
lower tasks. At depth zero this is the ordinary phrase and median
bound. At positive depth each completed phrase of a fresh call
charges a decomposition boundary as before. If the boundary were
absent, a repeated piece would survive the frozen-source tests by
the reuse property, and a material piece would survive its correct
fresh stride by the induction hypothesis. This proves a polynomial
budget for fresh calls of the required depth.

For fixed D, the **number of deposits** is polynomial independently
of how many anchors are already stored. There are at most B phrases
per fresh call and one per reuse call, O(n) scales per phrase,
O(√B) attempts per scale, and at most √B direct subcalls per attempt.
The ordinary bottom level adds O(B+√B) anchors per attempt. Induction
through D levels bounds all deposited pieces and anchors, including
the partial attempts. Now apply the ordinary median charge bound
separately at each copy search, with this polynomial bound on the
available anchors. End-of-attempt truncations charge the attempt.
Every accepted global round still either charges such an event or
reaches a horizon. This bounds all rounds and dictionary sizes, and
the fixed-depth operations above complete the polynomial bit bound.

The [learner tests](test_carry_return_nested.py) check depths two and
three under both packed criteria. They also parse multiple factors
against a frozen source, append the results in reverse order, check
the recursive invariant by literal searches and then parse a factor
crossing the old and new portions.

## Uniform dependence on depth

There is a quantitative version for D growing with width. With g≥1
bounding separate grammar sizes and D≥1 bounding interleaving depths,
the bit work can be bounded by

    (2+n g)^{O(D)}.                                          (1)

In particular, **D log(2+n g)=o(n)** would suffice for the desired
subexponential counter. This includes logarithmic depth at polynomial
grammar size. It remains a conditional result. If usable depths are
unknown, interleave the computations for D from 1 to 2n+1 with
polynomial overhead. To see the cutoff, remove one-lane interleavings
and represent interleavings with no more letters than lanes by
ordinary concatenations of their nonempty single letters. Other
interleavings reduce the maximum length encountered on descending
into one lane to at most half rounded up. Since p≤4ⁿ, depth 2n+1
suffices without increasing the order of the grammar size.

### Size of the learned words

Write X=2+ng. A sufficient common budget B is X^{O(1)}, with the
constant **independent of D**. Indeed each recursive fresh task
needed by the sufficiency proof is a contiguous factor of the
expansion of some original rule, possibly after descending several
lanes. A partial endpoint interleaving only rotates and trims its
lanes. Thus each fresh call has O(g) outer decomposition pieces, all
strides are bounded by g, and its bottom factors have substring
ratios O(g). The largest of the bounds on required phrases, stride
squares and ordinary bottom charges therefore works simultaneously
at all levels. This argument bounds the *required* budgets. A
failed attempt on a different stride does not need such a favorable
input since it already stops at a budget limit.

At this budget, count calls with multiplicity. There are X^{O(1)}
direct subcalls of a parser, by the scale and attempt counts. The
whole tree of calls, including all histories, has X^{O(D)} members.
The same bound holds for all anchors before accounting for median
searches. Deposits may be sent up through several enclosing parsers,
with at most D+1 copies of their lists along one path. Dictionary
lengths have O(n+log B) bits. A copy search's charge count is
polynomial in the number of its anchors and the bit lengths. The
global rounds and the number of requests, including unused proposals
on later residues, are consequently X^{O(D)}.

The stored grammar uses strides at most M=floor(√B), omitting any
optional fixed-stride overrides. Within a single concatenation tree
balanced joins and slices cost polynomial in n+log B. Slicing can
reach at most two partial interleaved terminals besides the full
subtrees retained. It makes at most 2M immediate lane slices, each at
one lower depth. Thus any one new materialized slice adds X^{O(D)}
rules. Multiplying by the preceding round and parser bounds gives
S=X^{O(D)} stored rules. The operand graphs for a single verification
have the same bound, since length-preserving letter maps need only
one variant of each reachable node. This also covers the proposal
blocks. The sampled grammars of recursive searches **must not be
charged as a fresh polynomial expansion in the current size at every
level**. The following construction avoids that problem.

### Views for all the recursive searches

[UniformWords and ViewTable](carry_return_nested_words.py) represent a
requested operand by a view (x,a,s,l) of the original rule x, using
positions a,a+s,...,a+(l−1)s. Its children are the parts on either
side of an original concatenation seam, passing directly through the
rule if only one child participates. At an original interleaving of
stride m, if m divides s follow a single lane, dividing s by m and
replacing a by floor(a/m). Otherwise stop with an opaque terminal of
residual stride m/gcd(m,s). Taking a sample at that stride will then
follow just one original lane. A singleton is represented directly
by its letter.

For one such view with initial step at most Q there are O(S Q²+S)
reachable outer nodes. Indeed a complete sampled occurrence in an
original rule is keyed just by that rule, a step at most Q, and a
residue smaller than its step. Restricting to either child preserves
completeness except at an already clipped endpoint. Going into a
single lane likewise preserves completeness. In taking a slice of a
complete sampled word only the two endpoint paths can have partial
nodes, with at most S original rules along each path. The table uses
these views also for the recursively generated operands. Sampling an
existing view by another step q composes the indices in its original
rule, multiplying its present step by q. No intermediate grammar
needs to become a new original grammar.

### A uniform operation bound by path product

Suppose each input grammar has path products at most q. For a fixed
number r of operands, the bit work of either matching or sum testing
is polynomial in S, q and the bit lengths of lengths, letters and
moduli, with **no depth dependence** in the polynomial. Here r=2 for
matching.

Follow any chain of terminal reductions, tracking the common sampling
stride d, initially one. For an operand whose path has already passed
interleavings of product P, the local step in its current view is
d/P and P divides d. Restriction to a concatenation child preserves
the step. Traversing an original interleaving of stride h when h
divides this local step divides the step by h, as required. Otherwise
using its residual stride m=h/gcd(h,d/P) changes d to

    d m = lcm(d,P h).

For sums, the node positions lie in the terminal just used. Along a
branch they remain a subset of those positions. For matching, each
operand of a subcall is a complete sample of the current rule or
one of its descendants. Following a branch therefore fixes a
consistent path in each original grammar. In either operation the
final d divides the lcm of products along r paths, so d≤Q=q^r.

**Matching.** Only complete samples of input rules occur in the
crossing table. Taking a further complete residue class of a complete
sample preserves this property, including in the text because the
start offset j is handled in the search range. Thus there are
O(S Q²+S) possible nodes and polynomially many pairs. Compute each
crossing entry once. Its ordinary longer-child procedure starts O(1)
short-window searches. To bound all the work outside crossing
entries, charge each initial search and each search initiated within
a new entry separately. Ignore the cost of computing any further
crossing entries it encounters, since those will have their own
charges.

One ordinary text traversal visits O(S) nodes, since at each tree
level at most two disjoint text intervals can each contain a whole
candidate match in the short window. At most two disjoint terminal
occurrences can likewise give rise to terminal calls, or the
pattern itself can give one immediately. A terminal call of stride
m makes at most m² subsearches. Between crossing entries this gives
at most Q³ leaves per starting search. To see it, with remaining
stride budget R use at most two terminal calls, each with at most
m² children having remaining budget R/m. Their combined leaf bound
is at most R³ because every m≥2. The depth of these calls is at
most log₂ Q. This proves the matching bound.

**Sums.** For each of the O(Q²) lanes, each scale has polynomially
many groups since the operands are complete samples with polynomially
many reachable nodes, and r is fixed. Each group charges only the
ordinary bounded number of basis updates. There are also O(1) nodes
at each scale without full margins in a fixed lane, by disjointness.
Thus there are polynomially many bisections. Between bisections the
residue splits alone have at most Q leaves. Assign weight 1/d to a
node. The nonempty children have total weight at most that of their
parent, and each leaf has weight at least 1/Q. This bounds all visits
by a polynomial, including the direct singleton tests.

Apply these operation bounds to the packed learner with q=M^D.
Both S and q are X^{O(D)}, and r≤6. Multiplication by the earlier
round and request bounds proves (1). All bit indices have polynomial
length in n,D,log X. Explicit work stacks can replace recursion for
large instances.

The packed learner uses this view table. The [operation tests](test_carry_return_nested_words.py)
check the ordinary and view-based implementations against the same
literal references, including compositions of arithmetic slices four
levels deep without growing the stored input grammar.

## Reducing depth by a common sampling stride

A **polynomial bound on path products** suffices to remove the
depth penalty from the subexponential criterion. In detail, suppose
each history in one of the circuits has a grammar of size at most
g=exp(o(n)). Let P range over products of interleaving strides along
root-to-letter paths. If every P is at most q=n^O(1), the packed
counter takes exp(o(n)) deterministic bit work. The grammars, bounds
and products need not be given to the counter. This is a sufficient
condition on the true histories, with no bound of this kind yet
established for them.

For the proof use any integer M≥1. Replace X by a single interleaving
of the M words X[a::M], using the sampling operation above. If M≥|X|
just take a literal word. Each sampled lane needs only variants
(rule,d,b) with 1≤d≤M, 0≤b<d, meaning the complete residue class b of
this rule at stride d. For a concatenation the second child shifts b
by the first length modulo d. At an interleaving of m lanes write

    c = m/gcd(m,d),     e = d/gcd(m,d).

The output uses a cycle of c lanes. For lane i of the cycle the
original lane and starting index are the remainder and quotient of
(b+id) divided by m. The quotient is less than e because b+id<cd.
Advancing by c samples advances the original lane by e positions.
The original interleaving length condition ensures that this visits
the **entire** indicated residue class in that lane. Reassemble by
an interleaving of stride c, omitting it if c=1 and using only
ordinary letters for a shorter output of at most c positions.
The result has size polynomial in g and M by summing the O(M²)
variants per rule, counting the original arities towards g.

After a path prefix of product P the current step is M/gcd(M,P).
This follows inductively from the update d→e. The product of
interleaving strides retained below the new outer split along this
prefix therefore divides

    P/gcd(M,P).

Indeed without omitting trivial outputs the retained product is
exactly this ratio, by multiplying c=m e/d at each step. Let D_M
bound the number of steps with c>1 on any path. It is at most
the largest number of prime factors with multiplicity of the displayed
ratio. Applying (1) at depth 1+D_M gives a sufficient criterion

    (1+D_M) log(2+n g M) = o(n).                              (2)

M may be chosen separately per history with common upper bounds for
M and D_M. This is a grammar transformation used to bound the work
of the learner. The learner can use its existing budget and depth
search without knowing how to transform the unknown histories.

For the polynomial path product claim, take h=floor(√n) and let M
be the product over primes l≤h of the largest power of l at most q.
One has log M≤h log q. Every retained nonunit stride now has all
prime factors greater than h, so D_M≤log q/log(h+1). For polynomial
q this is bounded and log M=o(n), proving the claim by (2).
More generally any h≥1 gives the criterion

    (1+log q/log(h+1)) (log(2+n g) + h log q) = o(n).

The [word operations](carry_return_nested_words.py) include
`small_prime_stride(q,h)` and `flatten(x,M)`. The first uses the lcm
of the largest powers of all integers from 2 through min(q,h).
The primes already contribute every required factor, and composite
bases add none. The [tests](test_carry_return_nested_words.py) check
random literal words, complete cancellation of nine levels of binary
interleaving, and partial cancellation on a mixed-stride grammar with
more than two billion letters.

## Which arithmetic progressions can share a rule?

Bound the product of interleaving strides on each derivation path by q.
For instance q=M^D suffices with the bounds above. For a history X of
length p, a length-k occurrence (x,s) means the letters X[x+js] for
0≤j<k. Its hull is the closed interval [x,x+(k−1)s]. We use 2≤k≤p
and 1≤s≤q.

**Pair criterion.** Two distinct occurrences (x,s),(y,t) of an equal
word can be generated by a common rule in some grammar of path product
at most q exactly when

* their hulls are disjoint, or
* x and y differ modulo gcd(s,t).

Depth two suffices. At depth one the second option requires s=t.
At depth zero both strides must be one and the hulls disjoint.

To prove necessity, consider two copies of a rule in the unfolded
derivation tree. Each follows an arithmetic progression in X whose
stride is the product along its path. Their lowest common ancestor
is a concatenation or an interleaving. In the first case every point
of one occurrence is earlier than every point of the other. In the
second case they occupy distinct residues modulo the product through
that ancestor, a divisor of both strides. At depth one there are no
further interleavings on either path. For sufficiency, use literal
fillers for all unconstrained positions. With disjoint hulls, treat
each hull separately, putting a reference to the common word in
lane zero of a stride-s or stride-t interleaving as appropriate.
With overlapping hulls, first split X into lanes modulo gcd(s,t).
The two occurrences are in different lanes. Inside their respective
lanes use the disjoint-hull construction for one occurrence apiece,
dividing its stride by the common divisor. Omit stride-one operations.
For an unrestricted number of fillers this realizes the required
pair in X. The construction gives no simultaneous guarantee for
different pairs.

**Lower bound.** Call a position isolated if it lies on no length-k
occurrence in a compatible pair with strides at most q. If U positions
are isolated, every such grammar has at least U/(k−1) child references.
Use the appropriate pair criterion if also restricting depth. Follow
a given isolated letter upward in the derivation to the first node
of length at least k. This node's rule occurs only once, since two
occurrences would give compatible copies of a length-k subword of
that rule covering this position. Charge the position to the child
reference just used. The child has length at most k−1 and the parent
occurs only once, so each reference receives at most k−1 charges.

**Simultaneous construction.** For a fixed s, order the lanes
X[a::s] by increasing a, then each lane by increasing position.
A target (x,s) may use a source (y,s) with the same word if
y mod s < x mod s, or if the residues agree and y+ks≤x. Thus the
earliest copy in lane order suffices as a candidate source. Within
each lane, greedily take the first eligible target, skip its k
positions, and repeat. This maximizes the number of disjoint targets
under the given source condition by the interval scheduling exchange
argument. Sources can overlap previous targets. All selected copies
work at once, since each reads a substring of the dictionary already
built. With V covered positions this gives a depth-one grammar of
size O((p−V+V/k+s) log(2p)). Append the uncovered letters and copies
to a persistent balanced concatenation tree for the lane dictionary.
Each copy takes a substring by splitting at its endpoints, and each
split or join uses O(log(2p)) new nodes by ordinary AVL path copying.
Take s final lane slices and interleave them. Empty trailing lanes can
be dropped by taking s=1 instead when s>p.

### Literal measurements

The [scanner](carry_return_progression_measure.cpp) measures given
histories. It generates one lap explicitly, so it is only a diagnostic.
Modes A and R select the [gap and tie](carry-return-ties.md) histories.
V and P select the prefix and auxiliary words of the
[parity circuit](carry-return-patterns.md), respectively. P names the
latter here to distinguish it from the tie bit. For example, run

    g++ -std=c++17 -O3 carry_return_progression_measure.cpp -o /tmp/progressions
    /tmp/progressions R 69 31 64 16

The arguments after the mode give n, site, k, q≤64, and an optional
period cap (default 2000000). Use `--word digits k q` for direct
input. The fields are p, k, q, five uncovered counts, the best fixed
stride, and V for that stride. The five tests for covering a position
by an occurrence are, in order, existence of any other equal word,
a compatible copy, a depth-one compatible copy, a copy ending before
the occurrence starts, and a depth-zero compatible copy. We bucket by
rolling fingerprints, comparing letters exactly for noninjective
hashes. Within a group of equal words we test the modular option for
each divisor d by checking if starts among strides divisible by d have
multiple residues modulo d. [Tests](test_carry_return_progression_measure.py)
enumerate literal pairs independently.

Here k=64 and q=16 throughout, at the individual peak sites from the
gap and parity measurements. The best simultaneous stride was one in
all sixteen runs.

| n | word | p | any | compatible | depth one | earlier | depth zero | V |
|---|---|---|---|---|---|---|---|---|
| 31 | A25 | 115318 | 14220 | 14257 | 14281 | 35183 | 15772 | 73920 |
| 31 | R23 | 115318 | 13648 | 13654 | 13656 | 35029 | 16535 | 70848 |
| 31 | V48 | 115318 | 12549 | 12554 | 12555 | 32263 | 14654 | 76608 |
| 31 | P47 | 115318 | 13539 | 13553 | 13565 | 34643 | 16054 | 73216 |
| 35 | A26 | 201661 | 43679 | 43688 | 43691 | 71924 | 45530 | 121024 |
| 35 | R25 | 201661 | 42196 | 42201 | 42202 | 69922 | 45556 | 120128 |
| 35 | V49 | 201661 | 37296 | 37328 | 37336 | 62924 | 42398 | 126080 |
| 35 | P48 | 201661 | 39794 | 39825 | 39837 | 67337 | 44422 | 122112 |
| 50 | A33 | 439822 | 92220 | 92263 | 92267 | 172646 | 94748 | 249280 |
| 50 | R31 | 439822 | 84093 | 84123 | 84129 | 158819 | 94982 | 249344 |
| 50 | V57 | 439822 | 66309 | 66690 | 66694 | 137559 | 76326 | 268608 |
| 50 | P57 | 439822 | 79332 | 79579 | 79583 | 155570 | 87053 | 256128 |
| 69 | A33 | 1125011 | 130665 | 130684 | 130691 | 336857 | 132880 | 759104 |
| 69 | R31 | 1125011 | 123443 | 123619 | 123625 | 313099 | 132430 | 759616 |
| 69 | V58 | 1125011 | 104710 | 104826 | 104830 | 272882 | 116438 | 793856 |
| 69 | P58 | 1125011 | 122015 | 122044 | 122046 | 310376 | 129397 | 768512 |

For R31 at n=69 the lower bound is 1963 references, even allowing
arbitrary depth with path products ≤16. The gain from larger strides
under these restrictions is modest. This leaves both growing path
products and the asymptotic size of the best grammars open.

### Requiring an earlier use

There is a stronger lower bound which distinguishes the first use
of each rule. Traverse a derivation tree left to right at concatenations.
At an interleaving with path product d **including** this node, visit
its children by increasing absolute residue modulo d in X. Each child
occupies a different residue. Expand an internal rule the first time
it is visited, and treat later visits as leaves. Each repeated leaf
(x,s) has an earlier source (y,t) of equal length and word satisfying
at least one of the following conditions.

1. The source ends before x.
2. There is a d>1 dividing gcd(s,t) such that y mod d < x mod d.

Indeed the first visit and this leaf have a lowest common ancestor
of one of the two kinds just considered. In the depth-one version
the second option requires d=s=t. In the ordinary version only the
first option is available and both strides are one. These conditions
pass to any two corresponding subintervals of the common word.

For each position i let h_i be the largest length of any target
covering i with such an earlier source, or one if there is none. For
a leaf of length b, h_i≥b at each of its b positions. Thus the number
L of leaves in the pruned tree is at least the sum of 1/h_i. This
also holds with any upper estimates for the h_i. If U(k) positions
lack a qualifying length-k target, exactly U(k) of the h_i are below
k by restriction. At measured lengths k_1<...<k_z, putting U(k_0)=0
gives

    L ≥ Σ_j (U(k_j)−U(k_(j−1)))/(k_j−1) + (p−U(k_z))/p.

Each expanded internal rule contributes its child references only
once. The tree has at least ceil((L−1)/(m−1)) internal nodes where
m=max(q,2), or m=2 at depth zero. Adding L−1 gives a lower bound on
the total number of child references.

The scanner option `--prior` preceding the mode prints p, k, q and
U(k) for the ordinary, depth-one and unrestricted-depth conditions.
For example, the following lengths give the bounds below with q=16.

    for k in 8 12 16 20 24 28 32 40 48 64 96 128 192 256 384 512
    do
        /tmp/progressions --prior R 69 31 "$k" 16
    done

| n | word | ordinary L | depth-one L | general L | ordinary refs | depth-one refs | general refs |
|---|---|---|---|---|---|---|---|
| 31 | R23 | 1905 | 863 | 856 | 3808 | 920 | 912 |
| 35 | R25 | 3469 | 1904 | 1884 | 6936 | 2030 | 2009 |
| 50 | R31 | 6286 | 3338 | 3304 | 12570 | 3560 | 3524 |
| 69 | R31 | 11832 | 4257 | 4246 | 23662 | 4540 | 4528 |

### Allowing different strides in adjacent blocks

With `--blocks B` preceding the mode, split X into consecutive blocks
of B letters, shortening the last. Within each block try all strides
s≤q, visiting lanes by increasing absolute residues modulo s. Use
greedy disjoint length-k targets as in the simultaneous construction.
Any k consecutive letters of a previously selected lane are now also
available, even when the earlier block used a different stride. We
retain one global dictionary concatenating the lanes as processed,
and require each source to lie within a lane. Thus the same balanced
tree construction applies, with grammar size

    O((p−V+V/k+ceil(p/B)+Σ_(blocks with s>1) s) log(2p)).

Choose the stride maximizing (k−1) times the number of copies less s
for a nontrivial interleaving, breaking ties towards smaller strides.
Only windows in the chosen lanes enter the permanent dictionary. The
scanner reports p, k, q, B, V, number of blocks using s>1, and the sum
of their strides. This optimizes a local score, and the choices can
affect which words are available later.

For R31 at n=69 and k=64, testing B=1024 gave

    /tmp/progressions --blocks 1024 R 69 31 64 16
    1125011 64 16 1024 737920 27 54
    /tmp/progressions --blocks 1024 R 69 31 64 1
    1125011 64 1 1024 738560 0 0

Allowing different strides lost ten copies in this run. At n=50
and B=256 the same R31 test gained two copies (218496 versus 218368
covered letters). Neither beat the unblocked stride-one construction
above. The [scanner tests](test_carry_return_progression_measure.py)
also exercise a constructed example with a strict gain from reading
one block as two lanes whose source words were contiguous in another.

### Requiring a common outer stride

A position-by-position count can mix incompatible choices. In the
pruned tree above, stop at each *expanded* outermost interleaving.
The part above these blocks is an ordinary binary concatenation tree.
Each of its leaves is either an entire block of outer stride r>1 or
an ordinary leaf with stride one. Block letters must all use strides
divisible by r. Omit empty lanes and unary operations first, since
this never increases any path product or the reference count.

For each i, use separate upper estimates for h_i as follows.

* At r=1 use the ordinary first-use condition.
* At r>1 require target stride s divisible by r. If the source does
  not end before x, require a witness d to the modular test divisible
  by r as well. Indeed the common ancestor is then an interleaving
  inside this outer block or its root. With depth one we must have
  s=r and a modular witness requires d=s=t.

For each case use the smaller of p and k−1 for the first measured k
lacking a target. If every test succeeds use p. Write w(i,r) for
the reciprocal of this estimate rounded **down** to a multiple of
2^−20. For an interval [a,b) write W_r(a,b) for the corresponding
weight sum. In any actual block of stride r the number of pruned
leaves is at least

    C = max(r, W_r(a,b)).

All strict descendants have arity at most m_r=max(2,floor(q/r)),
or m_r=2 at depth one. The r child trees with at least C total leaves
therefore have at least (C−r)/(m_r−1) internal nodes among them.
The block has at least C+(C−r)/(m_r−1) internal references, including
the r references at the interleaving itself.

Minimize the following costs over partitions of [0,p), then subtract
two. Each ordinary letter costs 2w(i,1). A block [a,b) of stride
r>1 costs

    2 + C + (C−r)/(m_r−1).

This is a lower bound on grammar references. The binary tree above
the blocks uses twice its number of leaves less two references.
Each ordinary leaf contributes at most two to the letter costs,
and each block has its corresponding two in its cost.

The minimization takes O(pq) operations once weights are available.
Let F[b] be the minimum cost of a partition up to b, before subtracting
two. It is nondecreasing by shortening or deleting the last interval.
For each r, consider all last intervals [a,b). For W_r(a,b)<r the
earliest such a minimizes F[a] plus the constant cost. All other
starts a form an initial segment, growing as b grows. In this segment
the expression to minimize is

    F[a] − m_r W_r(0,a)/(m_r−1)

plus terms independent of a. A moving pointer and running minimum
suffice for each r. This also allows intervals shorter than r, a
relaxation which preserves the lower bound. At q≤16 the denominators
m_r−1 divide 420, so the recurrence uses exact scaled integers.

The scanner option `--lower` takes an increasing comma-separated
list of lengths in place of k. Output is p, q, number of lengths,
and three reference lower bounds. The ordinary bound rounds up its
leaf estimate before conversion to references. The other two use
the partition recurrence. The [reference test](test_carry_return_progression_measure.py)
uses explicit pairs and tries every final cut. Using the same sixteen
lengths as above gives the following results.

    /tmp/progressions --lower R 69 31 8,12,16,20,24,28,32,40,48,64,96,128,192,256,384,512 16

| n | word | ordinary | depth one | unrestricted depth |
|---|---|---|---|---|
| 31 | R23 | 3808 | 1948 | 1326 |
| 35 | R25 | 6936 | 3497 | 2675 |
| 50 | R31 | 12570 | 6699 | 5040 |
| 69 | R31 | 23660 | 9871 | 6157 |

The width-69 ordinary bound loses two references to fixed-point
rounding compared to the rational calculation above. The stronger
restrictions on the interleaved blocks increase their lower bounds
at all four widths. The bounds still concern a finite stride cap.
