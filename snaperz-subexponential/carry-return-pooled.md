# Sharing earlier fragments across recursive stride attempts

Let g bound the size of each [interleaving grammar](carry-return-nested.md)
for one lap in the gap or prefix-parity circuit. Count every child
reference, and include the letters. Let D bound the number of
interleavings on a derivation path, and q bound the product of their
strides. Omit unary operations and interleavings of single letters.

**Theorem.** If g=exp(o(n)) and q=exp(o(n)), the [pooled learner](carry_return_pooled.py)
computes the packed period, epsilon and the physical pulse count in
exp(o(n)) deterministic bit work from n alone. In particular there
is **no additional depth assumption** and no advice about the
grammars or their sizes. The [exceptional substring criterion](carry-return-exceptional.md)
gives an equivalent condition in terms of factor counts, including
a sufficient fractional assignment. The growth bounds remain
unproved for the packed histories.

More precisely, put K=2n+2 and let J=O(log(2+ngq)) with a suitable
absolute constant. A bit work bound is

    poly(n,g,q) binomial(K+2J, 2J)^O(1).                         (1)

With a specified valid depth bound D, J can also be capped by D.
The polynomial degree and the exponent of the binomial coefficient
are independent of D. The proof uses two kinds of sharing. Earlier
fragments can be used across recursive calls, and all calls at a
given depth can charge first visits to a common set of grammar rules.

## Parser

We use the [same circuits, horizon tests and verification](carry-return-strides.md)
as the nested learner. At each horizon a proposed extension is
certified only up to the first erroneous frame, which is then consumed
literally. No success of a predictor is assumed. The only possible
effect of exhausting the top budget is a restart with larger bounds.
The horizons stop before more than four laps of any history are needed.

Let B be the common guess for the top phrase budget and path product.
Start at four and double on exhaustion. A parser reached through
strides of product t can use m≥2 with tm≤B. Thus at most floor(log₂ B)
stride choices occur on any path. An optional specified depth bound
can further restrict them. At depth zero the only available mode
is the ordinary [anchored copy](local_history.py).

Each fresh child uses the following **local limit** instead of B.
When about to start a new phrase, let L be the number of letters
already read by this child. Group the previous phrase starts x by

* which of x+1 and L−x is smaller, breaking ties towards x+1, and
* the largest power of two k at most min(x+1,L−x).

Each group corresponds to a contiguous band in [0,L). If any band
contains four or more starts, refuse the new phrase. Recompute the
bands at each test. A long phrase can change which earlier starts
share a band. At L=0 there are no starts so the first phrase is
always allowed. The top parser still uses just the budget B.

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

Join four copies of the original grammar root, giving G=O(g) rules.
No balancing is needed in this argument. Each rule has length at
most 4·4ⁿ. No interleaving or path product needs to increase.

### Selecting tasks

Start with the actual portion read by one top parser, possibly ending
at exhaustion or at the last horizon. This is a fragment of the
four-copy root. Every selected task below will be a fresh call
reading a contiguous fragment of an original rule. Within each
such task except the top, we will only count phrase starts inside
one overloaded band.

Suppose a counted phrase and the next letter lie entirely within
an interleaving of true stride m. Since the phrase closed, the
fresh attempt at m in the failed scale must have exhausted at least
one child. This stride is allowed because all selected ancestors
also used true strides. Select **one** exhausted child, with the
band causing its refusal. Its contents are a contiguous fragment of
one true lane. Which lane it is depends on the starting offset of the
attempt. An exhausted child receives no more letters before this
attempt closes. This is the only selection of a lower task made
by that phrase. The decomposition below specifies when to apply
this selection.

Label each selected task by the sequence of strides used to reach
it together with the actual child index in each attempt. The top
has empty label. There are at most q³ labels. Indeed the number of
ordered sequences of factors ≥2 with product at most q is at most
q² including the empty sequence. For q≥2 use induction with
1+Σ_(m=2)^q floor(q/m)² ≤ 1+3q²/4, bounding the sum of reciprocal
squares from m=3 by the telescoping sum of 1/(m(m−1)). The child
indices have at most q choices per sequence.

For a fixed label, earlier selected task words are present as whole
substrings of the earlier data for later selected tasks. At the first
point where two such task paths diverge, they use the same stride
and lane index, so they must come from distinct attempts in the same
parent call. Those attempts are ordered. The first is sealed and
committed before the second starts. The recursive deposits along the
rest of that common label make the earlier word available through
the later task's frozen prefix. Here it matters that all selected
calls are fresh and inherit their earlier data.

### Covering an overloaded band

First note that any one fragment of a rule has a decomposition
into O(G) pieces of the following kinds.

1. A copy before the piece in the same fragment.
2. A letter, or a full or clipped interleaving.

Descend through the outer binary concatenations to cover the
fragment by complete subtrees and at most two clipped terminals.
The two endpoint paths have length at most G. Process the resulting
list from left to right, expanding each complete binary rule only
on its first visit. A subsequent visit has the earlier copy, and
there were at most G expansions.

Use this decomposition directly on the top task. For the other
selected tasks we need to use it only a bounded number of times
per label. Write [a,b) for the chosen band. Its length is at most
k, and both endpoints have at least k−1 letters of margin inside
the task on their respective sides. Since at least four starts fit,
k≥4. Enlarge [a,b) by h=k/2 at each end. In the original grammar
descend binary concatenations until this enlarged window lies
inside an interleaved terminal, or crosses a binary seam.

In the first case the band itself is a single interleaved piece.
In the second case group the task by its label, k, the binary rule
and the two bins of the band endpoints relative to the seam inside
that rule. Take bins of width h. There are constantly many bins
since the enlarged window has length at most 2k and contains the
seam. If any earlier task belongs to the group, the entire current
band lies in the earlier **enlarged** window in the common rule,
since each endpoint moves by less than h. Thus the whole band
is one copy available in the earlier data.

Only the first task in a group still needs the O(G) decomposition.
There are O((n+1)G q³) groups. This counts arbitrary fragment offsets
without charging the height of the grammar once per task.

### Charging the failures

At depth i≥1 let T_i be the number of selected tasks and P_i the
number of starts in their chosen bands. Count all starts P_0 at
the top. At most one counted phrase per band can have its extension
by the next letter reach past the band, including a final unfinished
phrase. Otherwise if its extension crosses a piece boundary charge
that boundary, at most once per boundary. An extension wholly within
a copy piece is impossible by the earlier-extension property, since
its source ends before the phrase starts. It also cannot fit within
one letter. In a true interleaved piece apply the selection above.

By the group count, for some A=O((n+1)G² q³) the result is

    4 T_i ≤ P_i ≤ 2 T_i + A + T_(i+1)       for i≥1,
            P_0 ≤ O(G) + T_1.

There are no selections below the last allowed depth. Starting
there and using 2 T_i ≤ A + T_(i+1) gives T_i≤A at each depth.
Consequently O((n+1)G² q³) top phrases suffice. This proof includes
prefixes stopped on exhaustion. Thus some B polynomial in n,g,q
suffices simultaneously for all histories.

## Counting all attempts

Now allow the guessed product B throughout. We first bound how many
times a child parser can try extensions at a given scale s, from a
phrase length 2^s towards 2^(s+1). If the task length is at most
2^u, with s≤u, there are O(1+u−s) phrases reaching this scale.

Indeed consider the check just before starting the **last** phrase.
If there were no phrases there is nothing to show. The previous
starts then have at most three in each band. Among previous phrases
of length at least 2^s, at most one start can be within distance
less than 2^s of the left endpoint by disjointness. None are that
near the right endpoint, because they end before the last phrase
starts. All other such starts lie in O(1+u−s) bands. Add one for the
last phrase itself. This also covers a task stopped on refusal or
mid-phrase. A reuse-only call has just one phrase. At the top, which
has no band limit, simply multiply the bound by B.

Fix a stride sequence m_1,...,m_j of product t≤B. A phrase tries
at most two attempts per scale and specified stride m, each
initiating m child parsers. At scale s the extension has length at
most 2^s, so this is also a bound on each child's task length.
The scales along successive attempts are nonincreasing. Including
unprocessed siblings, the number of calls along this sequence is
therefore at most

    B C^j t Σ_(K=s_0≥s_1≥...≥s_j≥0) ∏_(i=1)^j (1+s_(i−1)−s_i)
        = B C^j t binomial(K+2j, 2j)

for a constant C. Each factor in the product counts ways to split
the corresponding nonnegative difference in two parts. Including
the remaining s_j gives 2j+1 nonnegative parts summing to K.

There are at most B² stride sequences, and C^j is polynomial in B.
Thus if J bounds the permitted depth, all starts, calls, attempts,
anchors and deposits fit within poly(n,B) binomial(K+2J, 2J)^O(1).
Each private copy of a dictionary has only the anchors of earlier
deposits, and only newly added packages are passed up the tree.
Each package can occur once in the new additions of each ancestor
and once in its working data. Even copying the earlier dictionaries
in full on every call has polynomial cost in the displayed bound.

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
temporary operands, is therefore at most
poly(n,B) binomial(K+2J, 2J)^O(1).

Finally apply the [uniform operation bound](carry-return-nested.md#a-uniform-operation-bound-by-path-product)
for short searches and sums with a bounded number of operands.
These costs are polynomial in the materialized grammar sizes, B
and the bit lengths, independently of the nesting depth. Substituting
the sufficient B above, including the smaller restarted guesses,
proves (1).

With B polynomial in n,g,q, we can take J=O(log(2+ngq)). Under
the two growth assumptions J=o(n). For positive J the logarithm of
the binomial factor is O(J log(2+n/J))=o(n). This proves the claimed
subexponential criterion.

## Checks

    python3 -m unittest test_carry_return_pooled
    python3 -c 'from carry_return_pooled import Pooled; print(Pooled().packed(11))'

The [tests](test_carry_return_pooled.py) exercise both circuits,
check dictionary pieces against literal earlier substrings and lanes,
merge private packages in reverse order, and force copies across
multiple insertion cuts. They also test the band limit, automatic
depth choice and budget restarts. These small-width checks verify
exact answers. Near-literal simulation can still occur on such inputs.
