# Finding groups of wires that determine each other

The [observer construction](carry-return-observers.md) can search for
its own observation family. At each tick name the \(2n\) inputs and
the two new bits written by each Fredkin gate, in order. There are
\(6n-4\) wires. A **bag** is any set of wire numbers, with label the
assignment to those wires. Its histories are separate binary words,
one per observed label. Use ordinary length-\(k\) factors within one
packed lap and let \(Z_i\) be the largest ratio of factor count to
length in any of bag \(i\)'s histories.

Fix a constant \(C\ge8\). Suppose there is some family of bags, each
of size at most \(k\), passing the test below when given its true sets
of observed labels. Let \(Z\) bound the \(Z_i\) for this family.
The [automatic counter](carry_return_sensor_count.py) takes polynomial
bit work in
\[
           n,\quad Z,\quad \sum_{j=0}^k {6n-4\choose j}.
\]
It needs no \(k\), bag choice, list of observed labels or \(Z\) as
input. Thus the existence of a passing family with \(k=o(n)\) and
\(Z=\exp(o(n))\) suffices for subexponential counting. This existence
is open. The construction also works for a supplied list of \(B\)
candidate bags of size at most \(k\), replacing the binomial sum by
\(B+2^k\). Then the cap may be smaller than eight if a passing family
exists.

## Information common to two bags

Write \(\ell_i(X)\) for bag \(i\)'s label on a legal Dyck input \(X\).
Use the following two relations, one for each pair of bags and lag
\(s=0,1\), omitting duplicate comparisons.
\[
    R_{ij}^s=\{(\ell_i(X),\ell_j(A^sX)): X\text{ is Dyck}\}.
\]
Here \(A\) is the Fredkin sweep. The [implementation](carry_return_sensors.py)
computes a relation in \(\operatorname{poly}(n,2^k)\) work. Stream
the initial tape from the left, testing prefix balance and total ones.
Carry the last two pending bits in each sweep. Each new bit enables
a gate, producing one final bit and a new pending pair. Stream the
final bits of the first sweep straight into the second, flushing the
last two at the end. Store only the input count, pending bits and
already assigned observation bits, merging identical states at each
position. There are \(O(n4^k)\) states per position. This takes no
traversal of the packed orbit.

Use each relation as a bipartite graph on legal labels. Give both
ends the colors of their connected components. Write \(p(x)\) for
the color on the left and \(q(y)\) for the one on the right, with
the link understood. Every genuine pair satisfies \(p(x)=q(y)\).
This is the finest comparison by equality possible for these two
labels on all legal inputs. Any common deterministic function is
constant along each edge, hence on each component.

For example, the pre-gate triples at adjacent gates have disjoint
wire numbers. The left triple determines the first two bits of the
right triple by its controlled swap. The component comparison
therefore retains this pair despite the empty intersection of wire
sets. A comparison can also transport a shared input or output bit
or a function of many wires.

Let \(O_i\) be the observed label set at bag \(i\). A link is
**available** if at both ends every color has at most \(C\) labels
in the corresponding \(O_i\). Use all available links within the
chosen family. For every color check
\[
       \sum_{x\in O_i:p(x)=c} I_{i,x}(t)
          =\sum_{y\in O_j:q(y)=c} I_{j,y}(t+s),                \tag{1}
\]
where \(I\) denotes the proposed binary indicators. On an offered
block check the first frame literally. For lag one use just pairs of
ticks inside the block. The [sum test](carry-return-linear.md) uses
at most \(2C\) terms per equation. This bound may hold even when
the bag itself has many more possible labels. The relation used for
the colors must include **all legal pairs**. Only the cost of the
projection and the range of proposed labels use the observations so far.

## Certifying that the checks force the labels

Test one new tick under the hypothesis that all labels were correct
at the preceding tick.

1. Mark the destination of every available temporal link. Propagate
   marks in both directions along available same-tick links. A marked
   bag has exactly one active proposed label, by summing (1) over
   the colors. The counts are nonnegative.
2. At each marked bag \(i\), start with a domain \(D_i\) of pairs
   \((u,v)\). Here \(u\) is **any legal actual** label and \(v\)
   is an offered label in \(O_i\). For each temporal link into this
   bag keep only pairs with \(q(u)=q(v)\), by the correct preceding
   tick.
3. Enforce arc consistency. For each same-tick link between marked
   bags \(i,j\), retain a pair \((u,v)\in D_i\) only if some
   \((u',v')\in D_j\) satisfies
   \[
             (u,u')\in R_{ij}^0,\qquad p(v)=q(v').
   \]
   Apply the reverse test too. Repeat until no pair is removed.

Any true and proposed labels passing (1) survive these deletions.
The proposed labels need only satisfy the color comparison. It would
be unsound to impose the whole relation on them. If all bags are
marked and all surviving pairs are diagonal, the proposed tick is
forced. This proves chronological induction for an arbitrary block.
It also proves that the first failed equation, charging lag one at
the receiving tick, locates the first wrong tick. An empty domain
means no candidate passing the checks could have existed at that
tick. Finally require that every input bit is in at least one bag,
so a correct tick identifies the tape.

These three steps can recover a greatest passing family. Begin with
all allowed bags. Discard every unmarked bag and every bag with a
surviving off-diagonal pair. Run the test again on the remaining
bags until stable, then check input coverage. To see maximality, a
bag marked in a subfamily is marked in the larger family as well.
The constraints in the subfamily are still present, so domains in
the larger family can only shrink. Thus no passing subfamily loses
any bag. Shrinking observed sets also preserves success, since then
more links are available and fewer proposed values are admitted.
All iterations are polynomial in the table sizes.

The triples read immediately before each gate give a passing family
at cap eight. They cover every input. Each input bit in these records
is a final bit determined by some previous gate triple, including the
two trailing bits at the last gate. Every such common bit is forced
by a temporal link. The initial gate triple is then forced. Once a
triple is forced the next one has its first two bits forced by the
common pair, and its final bit already fixed by a temporal link.
This proves the claim without any hypothesis on the orbit size.

## Learning the supports and the family

At a doubling budget \(B\), try all the basic triples and every
nonempty set of at most \(h\) wires for the largest \(h\) with
\(\sum_{j=1}^h {6n-4\choose j}\le B\). With a supplied universe use
that same list at every budget. Initially all candidates are allowed
and every \(O_i\) is empty. Compute the greatest passing family and
start the [sparse learner](carry-return-patterns.md#discovery-and-termination)
on it. Only literal frames can supply previously unseen labels. Add
them to the observed sets and recompute the test before any further
copy. If the current family ceases to pass, restart from the root with
the new greatest family. Retain the observed sets through the restarts
within a budget. A proposal after a restart still uses only earlier
literal labels, hence lies within these sets.

Exclude an individual bag for the budget if its number of observed
labels or any predictor's number of phrase anchors exceeds \(B\).
Then restart from the root after recomputing the family. Double the
budget if no family remains. There are only polynomially many
restarts per budget. Each consumes a new bag exclusion or a fresh
label. The [anchor analysis](local-history.md) bounds work within
one attempt polynomially in \(n,B\) and the table sizes. Termination
uses prefix matches in the initial active indicators, which together
recognize the root by input coverage. As usual the final horizon is
less than four laps. The true answer follows from the first return
and the midpoint bit.

For a favorable family, the number of labels per bag is at most
\(2^k\) and all its predictors use polynomially many anchors in
\(n,Z\), including on initial segments truncated by other bags.
Once all its bags are present and these bounds fit, none can be
excluded. They pass even at the smaller sets observed during the
search. The maximality proof therefore keeps them throughout,
guaranteeing success at a budget polynomial in the stated parameters.
This argument gives a uniform search even if the successful family
is unknown at every width.

~~~python
from carry_return_sensor_count import Sensors
from carry_return_sensors import gate_bags

print(Sensors(initial_budget=1).packed(5))
print(Sensors(cap=4).packed(6, list(gate_bags(6))+[(1, 3, 6, 7, 9)]))
~~~

The [pair tests](test_carry_return_sensors.py) compare the streaming
tables to explicit Catalan rows and test the monotonicity rules.
The [counter tests](test_carry_return_sensor_count.py) include a
restart when a projection becomes too large, and a substitution of
a whole wrong but internally consistent tick. Constructing all
pair tables is expensive in practice even for moderate families.
