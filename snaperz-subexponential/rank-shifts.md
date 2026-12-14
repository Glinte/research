# Computing the forbidden shifts of two masks

For neighboring position histories, a long repetition of the middle
particle can make the [separation scale](rank-separation.md) as large
as the [whole period](rank-alignment-orbits.md). The
[new counter](rank_shifts.py) allows conflicts between different
copies of that repetition. It computes exactly which shifts of the
copies would cause a conflict.

Use three consecutive ranks X, Y, Z on the packed lap and ticks
\(1\le t<p\). Write

\[
 \begin{split}
 S(t)&=(Y(t-1),Y(t)),\\
 A(t)&=[X(t)=Y(t-1)=Y(t)],\\
 B(t)&=[Y(t)=Y(t-1)<Z(t-1)] .
 \end{split}
\]

Let W be the maximum substring ratio of adjacent position paths as
in the [position counter](rank-separation.md). At even widths it
suffices to use individual even ranks. The following sufficient
condition for the new counter concerns each mask separately.

**Condition on repetitions.** Whenever a factor of S has period d,
on this factor each mask can be divided into at most K intervals
with a common period \(qd\), for some \(1\le q\le K\). The two
masks can use different q, and both q and the cuts can change with
the factor and d. Take \(K\ge1\). This only restricts factors
longer than \(Kd\), since a period at least the word length is
automatic.

**Theorem.** Under this condition the packed period, midpoint bit
and physical pulse count take deterministic \(\operatorname{poly}(n,W,K)\)
bit work from n alone. The masks, cuts and periods are all unknown
to the counter. The growth rates of W and K on packed laps are open.

    from rank_shifts import ShiftRanks
    table = ShiftRanks()
    print(table.packed(19))
    print(table.verify.scale, table.verify.groups)

The proof first gives a more general bound using the actual
forbidden shifts, including when a mask has no short period.

## The table for compressed words

Suppose two binary concatenation grammars spell \((S,A)\) and
\((S,B)\) of equal length N. Check equality of the two S projections
first. Number letters from zero. Outside the word use a symbol
absent from S. Start with the two roots in their actual occurrences.
A subproblem uses a node x on the left starting at i and a node y
on the right starting at j. Put \(a=|x|,\ b=|y|,\ k=\max(a,b)\).
Map offset t of x to offset \(t+\delta\) of y. Keep the shifts
\(\delta\) satisfying both

* \(1-a\le\delta\le b-1\), so the nodes overlap.
* The S blocks starting at \(i-k\) and \(j+\delta-k\) of length
  \(a+2k\) agree.

The shifts form one arithmetic progression H, possibly empty.
The range of candidate starts has span \(a+b-2<a+2k\), so the
[short search](local_history_words.py) applies. If the first
block reaches outside the word, the end marker forces
\(\delta=i-j\). Otherwise only fully contained matches qualify.

In order along H compute a bit word F. Its bit for a shift is one
exactly when a marked position of x maps to a marked position of y
within the overlap. At the root only shift zero survives. Its bit
is the desired answer to the overlap test. A pair with disjoint
sets of marked S symbols can always be skipped. At \(k=1\) the
answer follows from the two letters.

Split **every** node of length k into its two children, keeping
the other node unchanged if shorter. For a child pair with offsets
s and t in the parent nodes, its shift is \(\delta+s-t\).
Restrict H to shifts where the children overlap. This retains
an interval of parent ordinals, possibly empty. Throughout that
interval the translated shifts belong to the child progression,
since the smaller left block with its margins lies inside the
parent block with margins. Hence the child ordinals are themselves
an arithmetic progression. For two or more retained shifts the
parent step is divisible by the child step.

Read the child bit word along this progression, using zero outside
the retained interval. Take the Boolean union of the at most four
results. Every overlapping pair of marks lies in exactly one child
pair for that shift, proving the recurrence.

## Small tables and their cost

Take R to bound both the number of pieces and the individual
periods in a partition of every F above. A piece records its end
and a binary pattern in absolute ordinal phase. The periods of
different pieces can be different. All-zero words can be omitted.

Sampling a piece on a progression preserves a period no larger than
its old one. Overlay the cuts of the at most four sampled words.
Their union on each resulting interval has period at most \(R^4\)
by taking the least common multiple. To restore the bound R,
greedily take the longest prefix with a period at most R and repeat.
Moving the first cut of any optimal partition to the right as far
as possible only shortens or removes later pieces. This proves
optimality. For each trial period read the initial pattern and test
against each successive piece for at most a common period, stopping
at the first mismatch. Thus even a failed attempt with a given
budget R costs polynomial time if stopped before piece \(R+1\).

Here is why caching takes polynomial space. The key uses x and y,
the S projection surrounding x with margins k, and that surrounding
y with margins \(2k\). Clip at each end and remember the offset
inside each clipped word. This determines all the comparisons, since
\(1-a\le\delta\le b-1\). The implementation uses interned slices of
the original S projection on each side.

For a fixed k, cut each original derivation tree at the first
nodes of length at most k. Both nodes in the current pair are on
these cuts. Indeed k decreases strictly on descent, and every node
just split was larger than the new k. For a context on either side
take the lowest rule containing the clipped context. If internal,
its seam is within \(3k\) of the start of the cut node. Only
\(O(g)\) possible cut nodes start that close inside one rule of
a grammar with g nodes. At any one depth the possible parents
have length greater than k and intersect an interval of length
\(O(k)\), so only constantly many qualify there. The depth is at
most g. A root on the cut or a leaf context contributes at most
one extra possibility per rule. Clipping is determined within
that rule, since a missing margin has to reach the corresponding
rule edge.

The projection preserves the original tree shape. Slicing within
a containing rule also gives the same interned node at every
occurrence. Thus there are \(O(g^2)\) context choices on a side
per k, and k is itself one of the original node lengths. This
bounds all calls by a polynomial even on highly unbalanced trees.
Using the grammar operations of [local history](local-history.md)
gives bit cost polynomial in the input grammar sizes, R and
\(\log(2+N)\). The construction works with constant S as well.

## A bound independent of the grammar

To define R without any proposed grammar, allow x and y to be
**arbitrary factors** of the two words. Take the least R satisfying
the piece bound for all their shift words F. This R cannot increase
on restriction to a common interval. A left margin cut by the new
end marker permits at most one shift. Otherwise the new right
boundary conditions only clip a consecutive part of H.

Under the condition on repetitions,
\[
                         R\le 2K^4+1 .
\]
Indeed suppose H has at least two shifts and let d be its step.
Two successive matches show the entire left S block with margins
has period d. Each such match covers the whole y node too, by
the overlap condition and margins, so both x and y have period
d in S. Apply the hypothesis on these two occurrences separately.
Let Q be the least common multiple of the two multipliers used for
A in x and B in y. Thus \(Q\le K^2\), and all their pieces have
period \(D=Qd\).

Fix a pair of pieces and a residue of the shift ordinal modulo Q.
Before clipping to H the shifts in this class have one residue
modulo D. For any fixed residue of the left marked position modulo
D the right residue is forced. The marked positions in either
piece at its chosen residue form either an empty set or a full
truncated progression of step D. Their differences form a single
progression of step D when nonempty. If the pieces occupy offsets
\([u,v]\) and \([w,z]\) respectively, the first such difference
lies between \(w-v\) and \(w-v+2D-2\). All nonempty progressions
for this shift residue therefore begin at the same or consecutive
points of the same lattice. Their union has no holes. Clipping to
H preserves this fact.

There are at most \(K^2Q\) resulting progressions of bad ordinals,
each with step Q. Cutting at each first ordinal and just after
each last one gives at most \(2K^2Q+1\) pieces with period Q.
This proves the bound, without enumerating the D residues.

## Discovery from the width

Use the [adjacent pair predictors](rank-separation.md) and their
continuity and shared-particle checks. The only remaining error
would be simultaneous A and B. Use the shift table on every triple.
A budget overflow counts as a failed check. Split failed intervals
in time order and double the entry budget after the two children
succeed, retaining any larger budget. A singleton is exact.

Use the maximum R over the triples of the genuine first lap.
By restriction, any failed parent that passes both halves was
entered with budget below R. The budget thus stays below \(2R\).
Failures containing the first wrong tick lie on one path. All
other failures span a budget increase, hence there are at most
\(\lceil\log_2 R\rceil\) of them per depth. This is the same
[refinement bound](rank-separation.md#a-conservative-check-inside-an-exact-one)
as for separation. In particular erroneous proposals need no
regularity. The predictor costs and grammar sizes are polynomial
in n and W. This proves the more general
\(\operatorname{poly}(n,W,R)\) bound and then the theorem.

## A long repetition and a limitation

The [native period-18 prefix](rank-alignment-orbits.md) has S of
period six on rank 23 with both marks on the same phase of
different copies. Separation requires a scale linear in the lap
length when a suffix extends the lap. Here the two masks have
period 18 forever. More generally on the exponential-period
[silent products](rank-alignment-orbits.md#choosing-the-suffix)
each triple lies in at most three blocks of polynomial period.
Their product supplies a polynomial multiplier for **every** d,
even across a block boundary. W and K are therefore polynomial
on those examples. This concerns the verification criterion on
those inputs. The packed counter's return test uses the packed
root specifically.

A small grammar for each mask alone does not force a small R for
arbitrary words. With S constant take one isolated A and a train
of B marks spaced q apart, for \(q\ge 4\). Use \(q^3\) letters
and choose disjoint marks. Take both nodes to be the same central
interval of length \(q^2\), with A inside. Every overlapping shift
is allowed and the bad shifts consist of q isolated ones spaced q
apart. A piece of period below q containing one of these ones
cannot contain a second one. Hence \(R\ge q\), while doubling
builds the original words in \(O(\log q)\) rules. These masks
need not come from particles.

The [tests](test_rank_shifts.py) compare with literal overlap,
optimal partitions and packed counts. They also check \(2^{48}\)
copies of the native prefix with budget three, and a single
corruption near the end.

    python3 -m unittest test_rank_shifts
