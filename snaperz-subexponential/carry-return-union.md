# Learning unions of translated phase rows

The [phase row method](phase-rows.md) identifies two prefixes when
their sets of endings with relative times agree. Here a set may also
be a **disjoint union** of several earlier sets, each with its own
time shift. A branch can use several edges with the same letter. Its
continuation determines which one was used.

The [algorithm](carry_return_union.py) takes the width alone. Let
\(D\) be the number of nodes of its **final** diagram with the
default choice of keys. It computes the packed period, the terminal
visits and the physical pulse count in deterministic
\(\operatorname{poly}(n,D)\) bit work. This includes failed attempts
at reusing sets of endings. The number \(D\) is not known to be
subexponential. The criterion below also supplies a sufficient
condition on the true rows, without running the algorithm.

## First error with nondeterministic edges

Use forward time, writing \(F(x)=t\) for the phase of
\(x=A^t R_n\) in the first lap, and infinity off that lap. The
diagram for a prediction \(G\) reads one cell per level. It has a
single source and sink and nonnegative integer edge costs. Every
node lies on some accepting path. A word has at most one accepting
path, whose cost is the sum of its edge costs. The root always
has cost zero.

Compare \(G\) with the prediction obtained by keeping the root at
zero and advancing all other outputs,
\[
                 H(y)=1+G(A^{-1}y)\qquad(y\ne R_n).
\]
The first error is the smallest cost on either side at a mismatch.
Through all smaller costs \(G\) agrees with \(F\), by induction on
time. At the error cost \(t\), entries of \(H\) are the true
entries of that cost, since they use only cost \(t-1\). With no
error this proves equality everywhere, including absence of extra
words. Here and below a finite cost is smaller than infinity.

The [comparison](carry_return_basis.py) uses two searches. The
first follows paths for \(x\) and minimizes \(1+G(x)\) when
\(y=A x\ne R_n\) has a missing or wrongly priced path. The other
follows paths for \(y\ne R_n\) and minimizes \(G(y)\) when
\(x=A^{-1}y\) has a missing or wrongly priced path. Scan both
diagrams backwards in the second search. The sweep or inverse
sweep needs only a one-cell carrier, emitting the first output
on seeing the second letter, with a final flush. Track whether
\(y\) differs from the root by a single bit.

In either search, at the end of each partial path of the first
diagram carry a vector for the second diagram. Keep a constant one
and, at each node, the path count and the sum over its paths of
\[
            \text{second cost}-\text{first cost}+\delta,
       \qquad \delta=-1\text{ forward},\quad +1\text{ backward}.
\]
Initially the second diagram has one path of cost zero. For each
step of the first diagram of price \(e\), subtract \(e\) times
each count from the corresponding sum. On emitting a letter use
each matching second edge of price \(d\) to forward the count and
the sum increased by \(d\) times the count. These are linear
operations. At the end an error occurs if the count differs from
the constant one or the sum differs from zero. The test uses
unambiguity of the second diagram.

Group paths by first node, carrier and root bit. Process the paths
of each group in increasing first cost, retaining an actual path
and vector whenever it enlarges the rational span of the retained
vectors. Every rejected vector is a combination of cheaper or
equally cheap retained ones. Any fixed further path gives the
same linear operations, so a failed final test on the rejected
path also fails on some retained path with the same continuation.
This proves by layers that the least failure is preserved.

The number kept per group is at most twice the second layer width
plus one. Integer elimination with division by the common content
after each pivot suffices. For example, each reduced row after
clearing the earlier pivots is proportional to a row of minors of
the original vectors on those pivot columns with one additional
column. Dividing by content bounds its bit size by the minor bound.
The original counts at individual nodes are at most one by
unambiguity and reachability in both directions. The original sums
use costs of paths of length at most \(n\). Thus the comparison is
polynomial in the diagram size and the bit sizes of its entries.

## Growing a prediction

A trial has a prefix-closed set of **forced** proper prefixes,
initially empty. Apart from the sink, each node has a canonical
prefix \(p\) and a birth time \(m(p)\). The source is empty at
time zero. Each other node has a canonical incoming edge from
its prefix parent. All other incoming edges are called aliases.
When a canonical child on a letter exists it is the only edge on
that letter. A branch without a canonical child can instead have
several aliases. The key of a node is the remaining suffix of
the word at its birth.

Begin by inserting the root at cost zero. To insert a missing
true word \(x\) at cost \(t\), start at the source. When reading
letter \(a\) at canonical prefix \(p\), use the following rules.

* If the canonical child \(pa\) exists, follow it.
* At the final letter, add an edge to the sink.
* Otherwise, if \(pa\) is not forced and its remaining suffix in
  \(x\) is an existing key, add an alias to the earliest node
  with that key and stop.
* If neither choice is available and the branch already has an
  alias, request a split at \(pa\). Otherwise create a canonical
  child \(pa\) with birth time \(t\) and that suffix as its key.
  Continue from the child.

Every new edge out of \(p\) gets cost \(t-m(p)\). The least
suffix cost from every node is zero, attained on its key. This
holds at creation by following the rest of the insertion. The
minimum is unique because each fresh node has only its creation
edge, and later edges from that node have strictly positive cost.
Thus the inserted word
has exactly the proposed cost on its new path. A canonical edge
has price equal to the difference of the births. An alias has
price **strictly larger** than that difference, since it is
created by copying a key born earlier. Therefore every path to
\(p\) has price at least \(m(p)\). No insertion changes predictions
at costs less than its own. In a trial that continues with no
ambiguity the correction times strictly increase, since the newly
created path at its own cost can only be the inserted one.

After an insertion check for two accepting paths of the same word.
At a first divergence they use two edges with the same letter out
of one node. Intersecting the suffix languages by pairs of nodes
tests for this in polynomial time. On a conflict at \(p,a\)
request a split at \(pa\). This test can split a speculative
overlap even before reaching either of the corresponding times.

Otherwise use the first-error comparison. Stop on equality. If
there is an error at word \(x\) and no current path for it, the
entry is a true missing word, so insert it. If the word already
has a path, that path has a false cost. Indeed either the
prediction supplies the first error, or it gives a later time
for the true word supplied by \(H\). There must be an alias,
since an all-canonical path uses a final edge installed at that
very word's true time. Split at the prefix through its first
alias.

In the special case where the current prediction itself supplies
the first error at \(t\), the continuation after the first alias
is known to be real at the destination's canonical prefix. The
strict price difference there makes that occurrence cheaper than
\(t\). Hence the alias would still fail on the complete true row
at its destination. Other splits only enforce a sufficient way
to resolve the conflict.

On any split, force the named prefix and all its ancestors, then
start a new trial. All the named prefixes are proper, since the
last letter can lead only to the unique sink. None was previously
forced at the split itself. Indeed a forced branch cannot use an
alias. Each split names a prefix of a true word, since even an
alias is added while inserting an actual occurrence.

## Resources

In a successful trial every forced prefix must have a canonical
node. Its true occurrences require a path, and forcing all
ancestors precludes reaching it by an alias. There are finitely
many prefixes and each trial adds edges until a split or equality.
The number of trials is at most one plus the number of forced
prefixes in the final trial.

Every canonical prefix, including in an unsuccessful trial,
was born at its **first true occurrence**. In fact no earlier
word with this prefix could have been accepted. All ancestors
have unique canonical edges on its letters and a new canonical
child cannot follow a preexisting alias on that letter. All
earlier true words were already accounted for at insertion.

At each cut consider all suffixes at the first true occurrences
of prefixes there. Every such suffix must be a key in the final
diagram. The path for that occurrence reaches some node at the
cut. A cheaper suffix from this node would contradict minimality.
The minimum suffix is unique since the full trajectory has only
one word at each time. This also applies when that path used an
alias at an earlier cut.

Consequently any trial has at most \(D\) unforced states, since
their keys are distinct at a cut, and at most \(D\) forced
states. Each insertion adds an edge or causes a split. There
are only polynomially many edges in \(n,D\), since a second
edge on the same letter to the same destination would duplicate
an already accepted key. Each price fits in \(O(n)\) bits by
the Catalan bound on true phases. This proves the claimed bit
bound, including the two comparisons and all restarts.
Finally sum paths and paths with last letter one by ordinary
acyclic counting. Unambiguity gives the two
[static cardinalities](canonical-membership-counting.md).

The optional tag augments the key by an arbitrary computable
feature of the inserted word, its phase and the cut. For a
polynomial-time tag with at most \(K\) values per suffix the
same proof gives polynomial cost in \(n,K,D\). More generally
one can charge tag computation and the largest number of nodes
in any trial.

## A sufficient condition without splits

Suppose there is a prefix-closed collection of representatives
including the empty prefix. Their first-occurrence suffixes are
distinct at each cut. For every representative \(p\) and letter
\(a\) giving a proper occurring prefix \(pa\) outside that
collection, suppose the true timed endings at \(pa\) are a
disjoint union of translated complete rows of representatives at
that cut. Here the sets of suffix words are disjoint, and the
translation of each row increases all its **absolute** times by
a strictly positive constant.

These data specify an unambiguous diagram. For a canonical
extension use the birth difference, for a translated row use its
translated first time minus the parent birth, and for a final
letter use the time of the full word minus the parent birth.
The trial with no forced prefixes recovers this diagram. Induct
on insertions. Existing edges form a subgraph, so all predictions
are true. At the first missing word of time \(t\), follow its
canonical path until the first absent edge. The required suffix
at that edge is its destination's minimum suffix, since otherwise
a cheaper word would also have been missing by unambiguity of the
full diagram. A canonical destination is new and has a fresh
key. An alias destination has already been created since its
first occurrence is strictly earlier. Thus the key rule chooses
the specified edge and the same argument applies to each new
canonical node. This proves recovery and rules out any split.

As a separation for this representation, take binary words \(x\)
of length \(k\) with a marked position \(j\) satisfying \(x_j=1\).
First list the words \((j+1,x,j)\) by increasing zero-based \(j\),
then lexicographically in \(x\). Repeat the list replacing its
first letter by zero. The time is the index in this list. After
\((0,x)\) there are \(2^k-1\) different nonempty rows, already
distinguished by the sets of possible marks.

For each nonzero initial letter the bit at \(j\) is prescribed
and every other bit is free. The first prefix of each length
with that letter sets all free bits to zero. A free bit one
reuses the zero child with a binary place-value time shift.
The final mark distinguishes the minimum suffixes for different
\(j\). The initial zero branch is the disjoint union of the
other initial branches translated by \(k2^{k-1}\). The trial
therefore needs just \(k(k+1)+1\) nonsink nodes and \(k(k+1)\)
insertions. This example separates the two representations on
general word lists. Whether such a separation holds on Snaperz
remains open.

Run the checks with
`python3 -m unittest test_carry_return_basis test_carry_return_union`.
They include the marked family, direct discrepancy tests with
90-bit costs and physical counts through width twelve. At width
eleven the default trial sequence uses five trials, with 53
insertions in the last one for a period of 64. No asymptotic
growth conclusion follows from those sizes.
