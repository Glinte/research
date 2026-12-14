# A joint history from one locally periodic mask

Consider the [two masks](rank-shifts.md) on any internal rank of a
packed lap. For the positions X, Y, Z of three consecutive ranks,
use ticks \(1\le t<p\) and set

\[
 \begin{split}
 S(t)&=(Y(t-1),Y(t)),\\
 A(t)&=[X(t)=Y(t-1)=Y(t)],\\
 B(t)&=[Y(t)=Y(t-1)<Z(t-1)],\\
 C(t)&=1-A(t)-B(t).
 \end{split}
\]

Here A means a blocked stay and B means a stay with a split. They
are disjoint by the rank rule. Let W be the maximum factor ratio
of adjacent position paths, using [individual even
ranks](rank-peak-bits.md#recovering-the-next-particle-from-a-tie-test)
if desired at even widths.

**Condition.** Fix \(K\ge1\). On each rank take any maximal
interval on which S has least period d and length at least \(2d\).
Ignore the first and last \(Kd\) letters of this interval. If
anything remains, partition it into at most K pieces. Each piece
must admit **one** of A, B or C with period \(qd\) for some
\(1\le q\le K\). Both the choice of mask and q can change at
every cut. Periods at least the piece length are automatic.

**Theorem.** Under this condition the *joint* word \((S,A,B)\)
on each rank has factor ratio polynomial in \(n,W,K\). The packed
period, midpoint bit and pulse count consequently take deterministic
\(\operatorname{poly}(n,W,K)\) bit work from n alone. The bound also
holds with just A and B available for the choice in the condition.

This is another way to exploit repetitions of S. It suffices to
control one mask at a time, and the proof builds a bound on the joint
word. The [forbidden shift table](rank-shifts.md) also has a criterion
on the table entries themselves that can apply without constructing
that word. The growth of W and the new K on packed laps is open.

## A bound for arbitrary words

Use any two equal-length words \((S,A)\) and \((S,B)\) with common
projection S, bit masks A and B, and \(C=1-A-B\). For a word let
its factor ratio be the maximum of one and the number of distinct
length-k substrings divided by k over positive k. Suppose each input
has ratio at most D and a binary concatenation grammar of at most
g rules. With the condition above,
\[
           d_{(S,A,B)}(k)=O(g^3 K^2 D k).
\]
Here d with a word subscript denotes the factor count. The proof
will use only \(O(g)\) possible periods for each k, even when k
is much larger than the grammars.

### Fixing the possible periods

Fix \(k\ge2\). Charge at most \(2k\) starts near the ends directly.
Every other length-k factor has a margin of k on each side.
In the first grammar descend to the lowest occurrence of a rule
containing these \(3k\) letters. The rule seam lies strictly inside
the enlarged interval. In rule coordinates the start u of the
central factor therefore has only \(3k\) possible offsets relative
to the seam. Group the starts by rule and by a bin of
\(\lfloor k/2\rfloor\) consecutive such offsets. There are \(O(g)\)
groups. Within a group u varies by strictly less than \(k/2\).

Refine each group by the same data in the second grammar, writing v
for the start there. If \(v-u\) is fixed in a refined group,
there are at most k different joint factors in it. Indeed the
first start specifies both factors. All such refined groups cost
\(O(g^2 k)\) together.

Now consider one **original** group with at least one refined group
admitting two different shifts \(e=v-u\) and \(f=v'-u'\). In the
first rule intersect all enlarged intervals of the original group
to obtain
\[
             I=[\max u-k,\ \min u+2k).
\]
It has length greater than \(2k\) and contains every central
window of the group. On I the S projection in the first rule
agrees both with the second rule shifted by e and with that same
rule shifted by f. Thus I has period \(|e-f|\), strictly between
zero and k. Take d to be its least period. This choice uses only
the original group, so at most \(O(g)\) values of d occur.

Every central factor in this group lies in an occurrence of I.
Extend it in the common input S to a maximal interval of period d,
which still has least period d since it contains I. Thus all
remaining joint factors come from maximal runs at the listed
periods. Length one can instead be bounded by \(2D\), by taking
a first input symbol and a bit.

### Recording whole runs on one side at a time

For a fixed d consider all maximal d-periodic intervals of S
of length at least \(2d\). There are at most \(2g+2\) distinct
restrictions of the first **marked** word to these intervals.

Indeed, at most two such intervals touch an end. For any other,
include one extra letter on each side and descend to the lowest
grammar rule containing this enlarged occurrence. Both failures
of extension are inside this rule, so the interval is maximal
within the rule as well. If the run is \([l,r)\) in rule coordinates,
the seam s satisfies \(l\le s\le r\).

Two distinct maximal d-periodic intervals overlap in fewer than
d positions, since d consecutive common positions would make the
union d-periodic. At most two of length at least \(2d\) can cover
a given seam even with the inclusive convention above. Otherwise
the middle interval in start order would have at least d letters
on one side of the seam. The earlier or later interval on that
side would overlap it by at least d. This proves the claimed bound
per grammar. Repeated occurrences of the same rule have exactly the
same marked substring on each of its two possible runs.

Apply the same argument to the second grammar. For fixed d there
are only \(O(g^2)\) different joint runs, since the two restrictions
to the **whole** maximal interval have exactly aligned endpoints.

### Inside one joint run

It remains to count length-k factors for \(d\le k\). Starts
meeting a discarded margin or crossing a partition boundary cost
\(O(Kk)\) per run. In a piece with A periodic of period \(qd\),
take a length-k factor of \((S,B)\). Its S part fixes the starting
residue modulo d within this run. Indeed equal S factors contain
equal length-d rotations of the repeated block. If the rotations
start in different residues, translation by their difference
preserves the block cyclically, contradicting least period d.

There are at most q possible residues modulo \(qd\) above the
determined residue. Each gives a single A factor in this piece.
The cost is at most \(qDk\). If B is periodic, exchange the two
roles. If C is periodic, take \((S,B)\) and recover A from B and
the chosen C phase. Summing over the pieces costs \(O(K^2 Dk)\)
per run. The bounds on joint runs and periods prove the result.

## From joint factors to counting

The left pair of position paths supplies \((S,A)\), and the right
pair supplies \((S,B)\), each with only one extra position needed
per factor. Thus D and the grammar sizes g in the argument above
are polynomial in n and W by the [factor to grammar
bound](local-history.md#4-bounding-the-number-of-phrases). The
joint word gives Y's motion with stays tagged as J or F by A.
At a stay B gives its input tie status to Z. A D is untied and
a U preserves tie status. Consequently the first non-U step at
or after any given input recovers that tie, within n ticks.

From Y's positions and these ties reconstruct Z from its initial
position. When the old Z exceeds the new Y by one it moves left,
and at a larger gap it stays. When they agree, choose between a
stay and a right move by the output tie. This also distinguishes
Z's stay types. Thus a length-k adjacent motion factor costs
at most n choices of starting Z and a joint factor extended by
n ticks, plus at most n starts too close to the right endpoint.
For the first pair the first motion is fixed and the second
uses the constant predecessor to determine its stay type. Widths
one and two are direct.

Hence all adjacent four-letter motion pairs have ratios polynomial
in \(n,W,K\). Their small grammars suffice for the [rank history
counter](rank-history.md#compressed-evaluation-and-discovery)
including discovery. They also imply the bound for the
[split excursion counter](rank-factor.md). None of the grammars,
runs or partitions used in this argument is an input to counting.
