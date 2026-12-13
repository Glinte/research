# Constructing a lap from the complexity of individual site histories

The [counter](local_history.py) starts with just n. It discovers
reusable past intervals independently at different sites, checks how
long their predictions agree and computes the exact period and pulse
count. It is deterministic, including the compressed string searches.

Use the inverse sweep I from the packed root R. For each physical
site i let X_i be its occupancy word in

    I R, I² R, ..., I^(p-1) R.

Here p is the ordinary period. Omit the root and do not wrap substrings
around the end. Write d_i(k) for the number of different contiguous
length-k substrings of X_i and put

    D = max(1, max_{i,k>=1} d_i(k)/k).

**Theorem.** From n alone one can compute the exact period, epsilon
and retraction pulse count in **poly(n,D)** bit work, including
construction. The algorithm also outputs a separate binary concatenation
grammar for each X_i within this bound.

Consequently either of these equivalent conditions would suffice for
an exp(o(n)) counter.

* D is exp(o(n)).
* Each individual occupancy word has an ordinary straight-line grammar
  of size exp(o(n)), uniformly in i. Separate grammars can be used.

Indeed in a binary grammar with g rules, every length-k substring for
k>1 occurs across the seam of a rule by descending until the first
split inside it. The rule and split length give at most g(k-1)
possibilities. Single letters use at most g rules. The reverse bound
follows from the construction below. Reversing the words gives the
forward histories and adding the root takes one more letter per site.

This solves the construction issue for the individual grammars in
the [coordinate certificate approach](coordinate-lap-certificates.md)
on genuine packed dynamics. It gives no growth bound on D. The
[large flow grammar example](flow-grammar-obstruction.md) for arbitrary
sequences of Catalan rows does not obey consecutive sweep equations.

## 1. Enough local information

Let s_i indicate positive occupancy and set s_n=0. At an inverse tick
of row x define

    f_i = x_i (1-s_(i+1)) - s_i,
    (I x)_i = x_i + f_(i-1) - f_i.

Use zero outside the row. The displayed f_(n-1) vanishes by the terminal
bound. The [inverse rule](support-history.md) follows by undoing the
gates from right to left. At a gate its left argument is still x_i,
and positivity of the right argument is preserved by undoing the
neighboring gate.

The program stores a word W_i of pairs (x_i,s_(i+1)) at each site.
A letter gives its own support, the right support and f_i by three
letter maps. **At most four pair words lie over any fixed substring
of X_i**, independently of its length. Here is a direct proof.

* While x_i=0 the right support persists. A positive right neighbor
  cannot lose its last unit and a zero receives nothing.
* While x_i>0 the next x_i equals x_i s_(i+1) + 1 - s_(i-1).
  Take s_(-1)=0. At x_i>=2 this identifies the right support from
  whether the next value is at least two. At x_i=1 only a transition
  to one is ambiguous.
* A positive entry becoming zero had a zero right neighbor. The next
  right support is then [x_i>=2]. A drop from at least two to one
  likewise leaves positive right support.
* On three consecutive ones the right supports at the first two
  times agree. The first transition requires equal neighbor supports.
  If both are zero the right remains zero. If both are positive the
  left remains positive, forcing the second right support to be one.

Thus one initial bit resolves an initial zero run or an ambiguous
plateau of ones. Later such runs are initialized by the preceding
transitions. One further bit covers the final letter. This proves
the claim, including the left and right boundaries with the fixed
outside values. Hence the substring ratio on every W_i is at most 4D.
The [measurement and decoding note](local-history-measure.md)
improves this to 3D in general and 2D for even packed widths.

## 2. Checking differently aligned copies

Maintain all true histories through the same time. Compute the next
actual row by one inverse sweep. Each site suggests copying a block
from its own earlier history, starting at an independently chosen
offset a_i. Truncate to the shortest offered length. If the proposed
first letters disagree with the actual next row's pairs, the first
position fails. Otherwise apply two comparisons for each edge i,i+1.

1. Compare the right support of W_i at a_i with the own support of
   W_(i+1) at a_(i+1), throughout the proposed length.
2. Compare the flow word f_i at a_i with **that same word** at
   a_(i+1), through all but the final letter.

Use the first discrepancy in test 1 or the position immediately
following the first discrepancy in test 2, whichever comes first.
All earlier predictions are correct. To see this, the proposed
occupancy at i+1 previously evolved under the incoming flow f_i
at a_(i+1), while its proposed new driver supplies f_i at a_i.
Its own outgoing flow comes from its own copied pair. The two
comparisons therefore imply the inverse equations and the correct
support tags by induction. At the left boundary the incoming flow
is always zero.

The first failed position includes an incorrect pair. A support
disagreement directly contradicts its definition. A flow disagreement
changes the next occupancy by a nonzero amount if all pairs through
that transition's input are correct. Compute the failed position
literally from the last correct row. This gives the predictor its
true letter. No error probability is involved.

Every successful copy avoids R because its site-zero history avoids
head n. Stop at the first literal return to R. The stored length plus
one is p. For n>=2 the parity of the support of the last site gives
epsilon since reversal preserves the count, and R contributes zero.
An exclusive or over the grammar computes the parity. At n=1 there
are no stored letters and epsilon is zero. Apply the
[pulse formula](counting-results.md).

## 3. Finding the sources without the words in advance

Work independently in one history, using zero-based indices. Partition
the known word into finished phrases and a possibly empty unfinished
one. Save the last index of each finished phrase as an anchor. Write
b for the start of the unfinished phrase, H for the fixed prefix of
length b, and P for the unfinished phrase. The predictor maintains
the following two properties.

* Each phrase except possibly its last letter has a copy wholly before
  its start.
* No finished phrase can be extended one more letter while still
  having a copy wholly before its start.

The first property means every nonempty substring of H has an
occurrence containing an anchor. Otherwise its first occurrence
would lie strictly before the last letter in one phrase and have
an earlier copy.

At an empty phrase ask for one literal letter. Otherwise let l=|P|
and choose the power of two m with m<=l<2m. This stage ends at length
2m. Try to find occurrences of P in H with at least one source letter
left. Search only these starts for each anchor a, in the indicated
two windows, intersected with [0,b-l-1].

    [a-m+1,a],   [a-2m+1,a-m]

Any possible extension through length 2m has a first occurrence in H
containing some anchor, hence starting in one of the windows. Within
a stage the windows stay in fixed order. Once a window has no match
it remains empty as P grows.

In the first nonempty window take the **median start** among all
matching starts. Predict its continuation up to the end of H or the
end of the stage, whichever is earlier. With no available window,
finish the phrase and request a new literal. This proves the second
property, since even a one-letter extension would have been found.
Every matched prefix including each verified copy has a source in H.
Only one literal at the end can have failed to match, proving the
first property by induction.

### Why the median limits the number of mistakes

Occurrences of a length-l word in a window of starts of diameter
at most l form one arithmetic progression. For three consecutive
starts 0,u,u+v with u+v<=l, the word has periods u and v. There is
also a copy at v. Its first l-v letters agree by period v and its
last v letters agree using the copy at u+v and period u. This forces
u=v. Translate the argument as needed.

Among the progression of starts, those still agreeing with an
extended P form a contiguous sublist. Indeed, between two surviving
starts the original copies give a periodic segment with period the
progression spacing. The two longer equal copies extend that segment
by their displacement, a multiple of the spacing. The entire union
therefore retains the smaller period, including the intermediate
copies. Requiring room for another letter can only trim the end.

If a prediction fails, the surviving starts within this window are
on just one side of the median, so at most half remain. If the source
ends first, that median and all later starts are exhausted. A truncation
due to another site needs no charge. Every global round does at least
one of the following somewhere.

* It starts a phrase or reaches a stage boundary.
* It eliminates at least half the current matches in one window.
* It terminates the computation.

This includes a joint mismatch by the two comparison tests. There are
at most two windows per earlier phrase, O(log(p+1)) stages per phrase
and O(log(p+1)) eliminations per stage and window.

## 4. Bounding the number of phrases

For comparison parse the completed W_i greedily, allowing overlaps
with previous occurrences. At each step take the shortest nonempty
prefix of the remaining word that has no occurrence starting earlier.
If there is none take the entire suffix and stop. Each phrase except
its final letter can be copied from an earlier start.

Group these phrases by lengths in [k,2k) for powers of two k. Except
for the last phrase and a constant number near the word boundaries,
each contributes k distinct length-3k substrings. Take the k windows
starting from k-1 positions before its start through the start itself.
Each contains the whole phrase, so has no earlier occurrence. All
these window starts are distinct as the phrase starts in this group
are at least k apart. At most one phrase start is too close to the
left end and at most three are too close to the right. The group thus
has O(1+D) phrases, using the bound on W_i.

Replace each overlapping copy by O(log(p+1)) nonoverlapping copies.
First copy at most the source displacement. The copied part now
repeats with this period, so the available amount can double at each
step. Keep any last literal separately. This gives a partition into
O((1+D) log²(p+1)) literal or wholly previous pieces.

The online parser uses no more phrases than this partition. Whenever
it begins inside one of these pieces it reaches at least the end of
that piece, since the remaining suffix of a copied piece has a source
wholly before the new start. A literal needs only one position. Apply
the second phrase property also when the first failed letter is
itself included at the end of the phrase. This proves the claimed
bound for the online construction.

## 5. Compressed operations and total work

The [string implementation](local_history_words.py) represents every
past history and letter map by an immutable balanced binary tree with
shared subtrees. Each leaf holds one symbol, each internal rule joins
two words. The AVL height condition implies height O(log(p+1)) since
the minimum number of leaves at height h is at least twice the minimum
at h-2. Concatenation descends a taller spine, rebuilding and rotating
along it. A substring needs only the two boundary paths and joins of
the exposed whole subtrees. These operations create polynomially many
rules in log(p+1) per call. Sharing takes place by exact rule identity.

To find a progression in a window, the implementation uses the crossing
table of [Lifshits, Section III](https://arxiv.org/pdf/cs/0604058).
For a pattern rule and text rule cache the progression of occurrences
strictly straddling the text seam. A short-window search visits the
text tree, querying the seam and descending only to children capable
of containing a match in the window. At any depth only constantly
many disjoint intervals of at least the pattern length can intersect
that window of possible starts and contain a match.

To fill a table entry, find matches for the longer pattern child in
at most two short windows. For each resulting progression test the
other child. When its whole proposed position lies in the periodic
union of the longer copies, one test works throughout that part.
The remaining positions are within the shorter child's length of
the edge. Use a short-window search there and intersect progressions
by the Euclidean algorithm. All recursive searches use strictly
smaller pattern rules. Distinct table entries cost polynomial work
in the number of rules and log(p+1). The same procedure tests exact
equality. Binary search on substring lengths gives the first
disagreement without expanding either word.

The phrase count and median argument give polynomially many rounds
in n,D since p<4^n. Each round creates only polynomially many rules
in n, including the substring comparisons and literal updates. The
crossing table itself creates no further grammar rules. Its size is
at most the square of the number of rules. All lengths, displacements
and arithmetic progression parameters have polynomial bit length.
This proves the bit bound including construction.

### Relation to the rank bound

The [rank merge counter](rank-merge.md) can retain separate forward
occupancy grammars for all sites at polynomial cost in n and J. Use
one letter per literal output, concatenate across time, and take a
substring to clip a known trajectory. Between frame times each part
is read from its birth, so retain just the suffix since the latest
frame. At a free rank split the right head stays at a fixed site q,
and the left part stays strictly below q-1. Thus each physical site
reads a single part, with zeros allowed. There is no need to zip
compressed histories across that split. Reverse and drop the root
for X_i. In particular J=exp(o(n)) implies D=exp(o(n)). A converse
on the packed family is unknown.

## Checks

    from local_history import Local
    table = Local()
    print(table.packed(21))
    print(table.work)

    python3 -m unittest test_local_history test_local_history_words

The tests cover shifted words of length 3 times 2^70, exact search on
short binary strings, independently selected source offsets, inverse
gates and complete computed histories. Direct comparisons with the
scalar period and midpoint also passed through width 24. A copied
position below is a verified joint output. A round may combine a copy
with one literal disagreement.

| n | Period | Rounds | Copied positions | Longest copy |
|---:|---:|---:|---:|---:|
| 16 | 466 | 456 | 52 | 3 |
| 20 | 470 | 464 | 47 | 2 |
| 21 | 1874 | 862 | 1315 | 173 |
| 22 | 940 | 604 | 471 | 164 |
| 23 | 1875 | 915 | 1266 | 166 |
| 24 | 942 | 616 | 461 | 142 |

These are checks of the construction. At these widths the searches
cost more in practice than direct simulation.
