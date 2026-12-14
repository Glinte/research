# Sharing earlier fragments across recursive stride attempts

Let g bound the size of each [interleaving grammar](carry-return-nested.md)
for one lap in the gap or prefix-parity circuit. Count every child
reference, and include the letters. Let D bound the number of
interleavings on a derivation path, and q bound the product of their
strides. Omit unary operations and interleavings of single letters.

**Theorem.** The [pooled learner](carry_return_pooled.py) at depth D
counts the packed period, epsilon and the physical pulse count in
deterministic bit work

    poly(n,g,q) (n+1)^O(D).                                     (1)

The degree of the polynomial is independent of D. The learner needs
neither g nor q, nor the grammars. With unknown D one may interleave
the computations for depths 0 through 2n+1 at polynomial overhead,
as in the [depth bound](carry-return-nested.md#uniform-dependence-on-depth).
Thus separate grammars with

    log(2+g) + log(2+q) + D log(n+1) = o(n)

suffice for subexponential counting. This growth condition remains
unproved for the packed histories.

## Parser

We use the [same circuits, horizon tests and verification](carry-return-strides.md)
as the nested learner. At each horizon a proposed extension is
certified only up to the first erroneous frame, which is then consumed
literally. No success of a predictor is assumed. The only possible
effect of exhausting the top budget is a restart with larger bounds.
The horizons stop before more than four laps of any history are needed.

Let B be the common guess for the top phrase budget and path product.
Start at four and double on exhaustion. A parser reached through
strides of product t can use m≥2 with tm≤B if depth remains. Each
direct child in a fresh stride-m attempt is allowed **H m** phrases,
where

    H = 128(n+1).

There is no other limit on the amount it can read before its parent
ends that attempt. At depth zero the only available mode is the
ordinary [anchored copy](local_history.py).

The parser retains the [nested phrase procedure](carry-return-nested.md).
Each phrase starts with one literal. At each scale the goal is to
double its current length. Try a direct anchored copy, then a reuse
attempt for each available stride with nonempty earlier data, then
a fresh attempt for each allowed stride. Each attempt starts where
the preceding one left off, keeping the prefix already read. On
reaching the goal start the next scale of the same phrase. When all
modes fail before the goal, close the phrase. The next letter needs
a new phrase or signals budget exhaustion. A reuse-only call is
limited to one phrase, omitting all fresh attempts.

Each parser keeps a word with marked positions called anchors, and
a dictionary of the same kind for each stride. A finished stride-m
attempt appends its m lane packages to that stride's dictionary in
lane order. A package includes recursively the additions made to
all lower dictionaries, and appending merges them at their respective
strides. All the packages of a simultaneous attempt are sealed before
any are appended. Ending an attempt early just seals the portions
consumed so far.

The main change is that **a fresh child also receives all earlier
data at its stride**. Thus a repeated underlying grammar rule can
benefit many different tasks. A reuse-only child consults the frozen
data as before. A fresh child may read both the frozen data and its
own committed prefix before the current phrase. Its lower dictionaries
combine the corresponding frozen dictionaries and its own committed
additions. Keep a separate record of just the additions for sealing.
No sibling can consume another sibling's uncommitted output.

### Preserving prior copies on append

An anchor ends each committed piece. In a valid dictionary every
piece either has a copy of all but its last letter entirely before
the piece, or is an interleaving whose lanes occur as substrings in
the corresponding lower dictionary. A single literal satisfies the
first condition. The condition holds recursively in the lower books.

There is one subtlety with the new fresh calls. If the frozen source
is A and a child's private extension is X, a direct copy from AX
may cross their join. When a sibling Y is committed first, the final
word is AYX. The reference spanning that join need no longer exist.
This issue can also appear in a lower dictionary of an actively
extended source.

Whenever a private extension starts, record the end of the frozen
word as an insertion cut, also in each lower dictionary where that
frozen prefix is nonempty. Retain the cuts of the active ancestors.
In a direct copy attempt the final trial witnesses the piece so far
up to a possible last literal. Indeed it matched the phrase prefix
at the time of the trial and the verified part of its prediction.
At every insertion cut strictly inside this witness add an anchor
just before the corresponding target position. There are at most
D+1 such cuts per copy. If the attempt consumed no letters no
witness is needed.

After any pending insertions every resulting subpiece still copies
from a contiguous earlier interval up to its possible final literal.
This proves the copy condition. Each interleaving lane lies in one
sealed package, so it remains contiguous. Induction over sealing and
appending now gives the dictionary condition in both the working
copies and the eventual combined dictionaries. In particular a whole
package appends contiguously at its level, regardless of earlier
insertions.

### Earlier extensions cannot be refused

If a phrase prefix together with the next letter occurs in the
permitted earlier word, the phrase cannot close before that letter.
Use the earliest such occurrence. If it contains an anchor, the
ordinary median copy search cannot have failed at this scale. The
extension length is at most the scale goal and the search windows
cover every such start touching that anchor. If it misses all anchors,
it lies inside one piece excluding its last letter. A copy piece
would give a strictly earlier occurrence. Therefore the piece is
an interleaving. Its stride is tried for reuse, and each required
lane continuation has a source in the frozen lower dictionary.
Induction on depth rules out exhaustion of the reuse-only children
before the required letter. The base case uses only copied pieces.

This reasoning also covers a mode starting partway through the scale.
In a fresh call the permitted earlier word consists of its frozen
prefix and its own material preceding the phrase. In a reuse-only
call it is exactly the frozen word. The claim is one-sided and does
not need an exact test of whether a substring occurs.

## Bounding the necessary top budget

Assume B≥q. The following accounting selects only certain genuine
tasks, whose contents can be located in the original grammar. The
algorithm makes no such selections. Later we count **all** attempts,
including those at unhelpful strides.

Balance the original binary concatenations as AVL trees, treating
interleavings as terminals at each level, and join four copies of
the original root. This costs G=O(g(n+1)) rules. Each original
binary rule uses one balanced join of height O(n+1). The maximum
height within a concatenation tree is at most 4n+5 since all lengths
are at most 4·4ⁿ. No interleaving or path product needs to increase.

### Selecting tasks and counting pieces

Start with the actual portion read by one top parser, possibly ending
at exhaustion or at the last horizon. This is a fragment of the
four-copy root. Every selected task below will be a fresh call
reading a contiguous fragment of an original rule. Label a task by
the sequence of strides used to reach it, together with the index
of the lane chosen at each step. The top has empty label.

For a fixed label, earlier selected task words are present as whole
substrings of the earlier data for later selected tasks. At the first
point where two such task paths diverge, they use the same stride
and lane index, so they must come from distinct attempts in the same
parent call. Those attempts are ordered. The first is sealed and
committed before the second starts. The recursive deposits along the
rest of that common label make the earlier word available through
the later task's frozen prefix. Here it matters that all selected
calls are fresh and inherit their earlier data.

Decompose each selected fragment by its outer binary concatenations.
First take the maximal complete subtrees plus up to two clipped
terminal pieces at the endpoints. This gives at most 8n+12 pieces
by the height bound. Within a label, visit the tasks in the order
above and their pieces from left to right. At the first visit to a
complete rule expand it if binary, otherwise retain its terminal or
letter. Treat each later complete visit as a copy of that entire
rule in the permitted earlier data or earlier in this task. There
are at most G binary expansions per label. In particular, if T_i is
the number of selected tasks at depth i, then their total number of
pieces is at most

    (8n+12) T_i + G q³.

Indeed the number of ordered sequences of factors ≥2 with product
at most q, including the empty sequence, is at most q². For q≥2
use induction with 1+Σ_(m=2)^q floor(q/m)² ≤ 1+3q²/4, bounding
the sum of reciprocal squares from m=3 by the telescoping sum
of 1/(m(m−1)). The lane choices for a sequence number at most q.

### Charging a failed phrase

Count all started phrases P_i in the selected tasks at depth i.
Charge the last phrase of each task directly. A nonfinal phrase
whose letters together with the next letter cross a piece boundary
is charged to that boundary, at most once. If this whole extension
lies in a copy piece, its source ends before the phrase starts, so
the earlier-extension property excludes failure. It cannot fit in
a single letter either.

The only remaining case is a phrase closing inside a genuine
interleaving, possibly a clipped terminal. Let its true stride be m.
The fresh attempt at this m in the failed scale must have exhausted
the budget of at least one of its children. The stride is allowed
since the selected ancestors also used true strides. Select the m
child tasks of this single attempt, including any empty ones. Their
contents are contiguous fragments of true lanes, in a possibly
rotated order because the attempt need not start with the piece.
At least one child started H m phrases. This completes the inductive
definition of the selected tasks. Since selections for distinct
phrases are disjoint, we have

    P_i ≤ 16(n+1) T_i + G q³ + T_(i+1)/2,
    P_i ≥ H T_i                           for i≥1.

At the last depth there are no selected children. For i≥1 the term
16(n+1) T_i is at most P_i/8. Moving it to the left and using the
second inequality at the next depth bounds P_i by 2G q³ plus
P_(i+1)/H. With T_0=1 we get P_0=O(G q³+n+1). The same proof
applies if a parser runs out of budget before the horizon. Thus
some B polynomial in n,g,q suffices simultaneously for all histories.

## Counting all attempts

Now allow the guessed product B throughout. Fix a stride sequence
m_1,...,m_j of product t≤B. There are at most B top phrases. Per
parent phrase and specified stride m, O(n+1) scale attempts of
either kind each initiate m child parsers. Each starts at most H m
phrases, also bounding the reuse-only calls. Consequently the total
number of parser calls and phrase starts along this sequence is

    B (O((n+1) H))^j t².

The bound includes unprocessed siblings. There are at most B² stride
sequences by the same ordered-product estimate. All attempts, anchors
and deposits therefore fit within poly(n,B) (n+1)^O(D). Each private
copy of a dictionary has only the anchors of earlier deposits, and
only newly added packages are passed up the tree. Each package can
occur once in the new additions of each ancestor and once in its
working data. Even copying the earlier dictionaries in full on every
call has polynomial cost in the displayed bound.

Apply the [ordinary median charges](local-history.md) to each direct
search. Its number of charges is polynomial in the number of available
anchors and the bit lengths. Each accepted global round charges a
literal seed, a failed or completed prediction, an attempt boundary
or a horizon as in the
[nested analysis](carry-return-nested.md#size-of-the-learned-words).
Thus total rounds and proposals, including unused proposals, obey
the same form of bound. Dictionary lengths have polynomial bit length
since the deposits are portions of the consumed words.

Every materialized grammar in a context reached through product t
has remaining path products at most B/t. This is preserved by a copy
in that context and by assembling the lanes of any allowed stride.
Slice operations are polynomial in B and the bit lengths. At each
concatenation level at most two partly sliced terminals give recursive
calls, each at most m calls with remaining bound divided by its
stride m. The resulting tree has at most B² leaves by induction
since m≥2. Balanced joins and slices outside the terminals need
polynomial work in the bit lengths. The grammar size, including
temporary operands, is therefore bounded by poly(n,B) (n+1)^O(D).

Finally apply the [uniform operation bound](carry-return-nested.md#a-uniform-operation-bound-by-path-product)
for short searches and sums with a bounded number of operands.
These costs are polynomial in the materialized grammar sizes, B
and the bit lengths, independently of the nesting depth. Substituting
the sufficient B above, including the smaller restarted guesses,
proves (1).

## Combining with sampling

One may first apply the [common sampling transformation](carry-return-nested.md#reducing-depth-by-a-common-sampling-stride)
in the proof. With a cutoff h≥1 it gives depth at most
1+log q/log(h+1), size polynomial in g and M, and path products at
most M q, where log M≤h log q. Thus a sufficient condition is

    log(2+g) + (1+h+log(n+1)/log(h+1)) log(2+q) = o(n).

For example take h of order √log(n+1). This works for g=exp(o(n))
and log q=o(n log log n / log n), regardless of the initial depth.
The transformation need not be known or applied by the learner.

## Checks

    python3 -m unittest test_carry_return_pooled
    python3 -c 'from carry_return_pooled import Pooled; print(Pooled(depth=2).packed(11))'

The [tests](test_carry_return_pooled.py) exercise both circuits,
check dictionary pieces against literal earlier substrings and lanes,
merge private packages in reverse order, and force copies across
multiple insertion cuts. The small-width checks verify exact answers.
The large phrase allowance can still produce nearly literal simulation
on such inputs.
