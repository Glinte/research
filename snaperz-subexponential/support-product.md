# Counting with adjacent supports and a test for a product

The [counter](support_unmarked.py) predicts just two streams per
site, the adjacent supports in the two directions of time. It
can test the transfer relation even when no prediction is made
for the joint list of transfer marks.

    from support_unmarked import Unmarked
    counter = Unmarked()
    print(counter.packed(15))
    print(counter.verify.scale)

Let D be the largest factor ratio of the individual adjacent
support words \((s_i,s_{i+1})\) on the full inverse packed lap,
including its initial root. As usual take the maximum of one
and the number of different length-k substrings divided by k
over all positive k, with no wrap.

At each receiving site \(i\ge1\) use the
[positive runs](support-repeat.md#what-the-two-pairs-know)
of \(S=s_i\). A record has key \(C=(z,m)\), where m is the run
length and z the length of the immediately preceding zero run.
Let b count ticks of this positive run with a positive left
neighbor. Let \(\chi\) indicate two or more discharges, meaning
ticks with zero right neighbor. Index records from zero.

**Condition at scale L.** At each site choose any \(1\le q\le L\).
Extend the key by the record index modulo q. Join distinct
positions j and k if their key neighborhoods of radius
\(L|j-k|\) are present in full and equal, including both ends.
On **each connected component** require either constant b or
constant \(\chi\). The choice can differ between components,
including between phases of a single repeated pattern.

**Theorem.** From n alone the period, midpoint bit and pulse
count take deterministic \(\operatorname{poly}(n,D,L)\) bit
work. The counter needs neither the component choices nor L.
See the [census](support-product-census.md) for measurements.
A general subexponential bound on D and L is open.

## Turning the discharge check into a product

Use the [pair verification](support-mirror.md#matching-a-proposed-packed-prefix),
including the ordinary and reflected pair words, event comparisons,
endpoint tests and direct check on an unfinished run. On a
completed run with r discharges, write \(\gamma_j\) for the
preceding 11 length on the ordinary right pair and \(q_j\) for
the amount from the matched reflected right pair. These subscripts
distinguish the amounts from the phase modulus q.

The event lists agree after erasing 11s. Every zero of S survives
on both lists, so they split the discharges into the same groups,
including the last one by the endpoint test. Check the interior
equalities \(\gamma_j=q_j\) for \(1<j<r\) as before. The remaining
test on **all** completed runs is

\[
             (b-1)\chi + [r>1]q_r - [r>1]\gamma_r=0.          \tag{1}
\]

The four operands come from separate words.

* The left pair gives \((C,b-1)\).
* The right pair gives \((C,\chi)\) and the last term.
* Its reflected counterpart gives the second term. It need
  not know C.

In particular both terms using the final discharge are zero
on single-discharge runs. On those runs the amount is already
forced by matching the total lengths, as in the pair proof.
The left support stays positive once present until the run ends,
and it is present at the final tick by the adjacent support
checks. Thus computing b by counting overlaps is sufficient.

For each of the first two operands a grammar node keeps the
counts of zeros, positive ticks and relevant hits in its first
fragment through a run end, its interior list of complete
records, and the same counts after the last end. If no end
occurs there is just one fragment. At a join at most one new
interior record is formed. This costs polynomial work even
for unbounded run lengths. The index modulo q needs at most
q versions of each rule. The other two operands use bounded
scans of the respective right pairs as in the marked counter.

## Checking a product on separate grammars

Here is the arithmetic statement used for (1). Give equal-length
concatenation grammars for
\[
           (C,A),\quad (C,B),\quad T_3,\ldots,T_r
\]
where C is a common key and the other letters are integers.
Allow the phase in C. For fixed r the
[procedure](support_product.py) takes polynomial work in the
grammar sizes, letter bit lengths and L. It checks equality
of the keys and can certify
\[
                   AB+\sum_{j=3}^r T_j=0                       \tag{2}
\]
pointwise. Success always proves the identity. True inputs
satisfying the component condition for A and B always pass.
A rejection can be inconclusive. The proof uses local sums.
No joint grammar of A and B is assumed.

For example, on alternating keys let A be a pulse train of
period h on the first key and constant two on the second.
Let B be constant three on the first and a pulse train of
period \(h+1\) on the second. The two negative contributions
are separate pulse trains. The condition holds at scale one
and all four grammars have size \(O(\log h)\) over two joint
periods. Yet length \(2(h+1)\) factors at even starts in the
first period of the joint word give \(h(h+1)\) possibilities,
since both phases are visible. This example concerns the
arithmetic test only.

### Sum certificates

Use the [dyadic sum scan](carry-return-linear.md#a-scan-with-margins)
from left to right with the r separate grammar roots. At a
singleton test (2) directly. For a block \([u,u+k)\) with
k a power of two try to use a group. Require a margin on
both sides of every word. Use first \(2k\), then \(512Lk\)
if needed. If no usable group is available, bisect.

For each root find the smallest grammar node containing the
block and margins. Group by k, the chosen margin, the parity
of \(u/k\), and the r nodes with their respective starts rounded
down to multiples of \(w=\lceil k/r\rceil\) in node coordinates.
Store the residual offsets \(a_i\in[0,w)\). Use the same
linear independence test on rows
\((X^{a_1},\ldots,X^{a_r})\) over \(\mathbb Q(X)\) as for sums.
Descend on independent rows and skip on dependent ones.

To justify this it suffices to show that for every used row
of a group there are **the same two templates** F and G with
\[
 A(u+t)B(u+t)=F(t+\alpha)+G(t+\beta),\qquad -k\le t<2k,       \tag{3}
\]
where \(\alpha,\beta\) are the changes in the first two offsets
from the group's first occurrence at v. Indeed translating
the templates by the original offsets restores the monomial
convention of the sum scan. All earlier independent rows in the
group passed on their enlarged windows of margin k because
the starts differ by at least \(2k\). The determinant identity
of the sum scan now applies. Its exponents have spread at most
\(r(w-1)<k\). Starting at the first new letter, solve for the
term of highest exponent using the verified earlier letters
and the old windows. This proves each skipped letter in order.

### Why there are two templates

Within this group the two input letters at \(u+t\) read from
the first occurrence at positions \(v+t+\alpha\) and
\(v+t+\beta\) respectively. This follows from the node and
bin matches, including the margin. If all rows have
\(\alpha=\beta\), take F to be the original product and G zero.

Otherwise, for the short margin try the following sufficient
test on \([v-2k,v+3k)\). For each key require at least one
operand constant on all its occurrences there. This is a
summary by key of a grammar slice. The two positions above
have equal keys because both operands read the same key at
\(u+t\). Assign their key to F when B is constant, and to G
otherwise. At assigned positions put the original product in
the assigned template and zero in the other. This gives (3).
If the short test fails, rows with unequal translations try
the large margin in their own groups. The equal translations
can keep using the short group.

For the large margin use the interval \(I=[v-2k,v+6k)\).
Classify positions in I by their entire C neighborhoods of
radius \(300Lk\). Both positions in (3) have equal neighborhoods
of this radius, by the node matches with margin \(512Lk\) and
the global key equality. Certify that at least one operand
is constant in each class. The same assignment to F or G
proves (3), now using these classes. A failed certification
rejects the proposal. The assignment itself is only for the
proof. The scan never has to produce F or G.

### Certifying the classes

For bounded k compare the neighborhoods and values directly.
For general k search for four positions of the same class,
the first two with different A and the other two with different B.
Use the [alignment bins](rank-alignment.md#intervals-and-bins)
with four windows, two in each grammar. Start all four at I
with width \(d=8k\). At each step round each width-d window
down in its smallest rule with margins \(40Ld\). The resulting
bin has length \(2d\), or one for \(d=1\).

* Prune if no single key allows two different A values across
  the first two bins and two different B values across the last
  two. A summary per bin retains the sole value per key or an
  indication of multiple values.
* Search for the first bin start's C neighborhood of radius
  \(32Ld\) in each other rule, allowing its center to differ
  from that bin's start by at most the bin length minus one.
  Prune if any search has no match.
* Reject at surviving singletons. Otherwise split every bin
  into four windows of width \(d/2\) and visit every combination.
  Cache by d and the four rounded rule positions.

A real quadruple survives on some path. Its equal neighborhoods
cover the searches since \(32Ld+2d\le300Lk\), and its members
are always in the bins. A cached successful call covers every
occurrence of its rounded windows.

Conversely, for any failed path use the original word coordinates.
Compare each of the last three bins to the first. Let \(\delta_d\)
be the displacement from the first bin start to a chosen matching
center in this other rule. At width one it equals the difference
of the two leaf indices. The leaf of a bin is within \(3d\) of
its start including later rounding, so \(\delta_d\) differs
from the leaf displacement by at most \(6d\) using the bounds
\([-d,3d]\) on the two leaf offsets. The neighborhood at the
first leaf agrees with its translate by \(\delta_d\) to radius
at least \(32Ld-3d\). Consecutive displacements differ by at
most \(18d\) between d and \(2d\). Hence the translated leaf
positions are identical or joined at scale L. At the top the
four windows start together, so the first displacement has
magnitude at most \(4d\) and connects to the original leaf.
All four leaves are therefore in one component, violating the
condition. This also proves completeness of the direct small-k
test, since the width of I is only \(8k\).

For each scale there are polynomially many groups. Each rule
admits \(O(rL)\) rounded starts since the enlarged window
straddles its seam. There are at most r independent rows per
group. At most \(O(L)\) windows per scale meet the ends without
large margins. Each class test has polynomially many cached
entries by the same seam argument, and each generates at most
\(4^4\) children. The neighborhood comparison uses the
[short compressed search](local_history_words.py). This
bounds even inconclusive trials. The implementation also tries
a direct sum first when the key itself or its immediate
neighbors suffice on the entire input.

## Discovering the scale and the lap

[Unmarked](support_unmarked.py) starts at scale one and tries
all moduli through the current scale independently at each
site. It uses the [ordinary copy proposals](idle_history.py)
for the adjacent pairs and the retimed pairs. The former have
one letter of lookahead, and the latter read a rotated reversal
on a complete packed lap. Thus D controls all predictor sizes.
No run list is a predictor input.

Apply binary search for an accepted extension, treating an
inconclusive check as a rejection. Each accepted prefix is exact.
If a copy is exhausted, charge the usual predictor stage. Otherwise
take one literal tick. If a tape lacked or mispredicted a letter,
charge the usual phrase or source elimination. If every tape
predicted it correctly and the root has not been reached, the
search rejected this very extension of the last accepted prefix.
Indeed the upper endpoint could only have fallen to the accepted
length by rejecting the next length. This argument needs no
monotonicity of inconclusive outcomes.

In that case double the scale. This can only happen below L,
since prefixes of genuine run lists preserve the chosen phase
and can only lose neighborhood edges. There are at most
\(\lceil\log_2 L\rceil\) such extra steps and all trials use
scale at most \(2L\). The [predictor bound](local-history.md)
and the pair verification therefore give the theorem.

For an extension of at most n ticks the implementation compares
the proposed letters directly from the last certified endpoint.
Both tapes at every site are indexed by the same elapsed time,
so the shortest offer also bounds the search horizon.
The direct check also rejects any internal return to the root.
It adds polynomial work per probe and avoids repeated scans of
the already certified prefix. Longer extensions use the product
test on the proposed prefix.

The [arithmetic tests](test_support_product.py) include
independent periods, late corruption and possible or conflicting
values inside alignment bins. The [counter tests](test_support_unmarked.py)
check the two record projections, prefix endpoints, altered
letters, scale refinement and a compressed history of
\(28\cdot2^{22}\) ticks.
