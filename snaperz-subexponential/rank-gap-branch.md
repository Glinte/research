# Arbitrary phase choices along a chain of long nested gaps

On a class of erodible inputs one cannot force the
[ordered samples](rank-gap-exposure.md) to be sparse by predicting
from the exposed prefix and the geometry of the next gap. The
example uses one small isolated cycle which also occurs on an
actual packed lap.

Fix an even \(c\ge44\), a positive m and \(n=c+12m\). There are
\(2^m\) Catalan inputs, each with a packed prefix of width c, in
the alternating even sectors and the [sixteen-cell suspension](section-prefix-recognizer.md).
Every input is erodible. Write
\[
             a_i=c+12i,\qquad t_i=c-1+2i \quad(0\le i\le m).
\]
In each trajectory follow the path of the cut-one leaf at output
zero, using periodic time. Its initial width is c. Its successive
parents have cuts \(a_i\), widths \(a_{i+1}\) and event times
\(t_i\), for \(0\le i<m\). Every one of these cuts has been free
for at least \(2c-3\) ticks before its event. The gaps are strictly
nested at both ends. The same chain above width c works for
any leaf on outputs \(0,\ldots,c-2\).

At each step the block on the next twelve ranks can be in either
of **two phases of the same autonomous cycle** just before the
event, independently of all earlier choices. The two resulting
exposed strings differ at their third position. This ambiguity
persists even if one supplies

* the motion of the entire prefix through rank \(a_i\) throughout
  its gap including the preceding and closing contacts,
* the stationary right position \(a_i\), all the forward closing
  times and all the widths in the chain,
* the common orbit of each right block.

For uniform independent choices any common predictor of the ordered
strings with this information misses at least \(m/2\) symbols in
expectation. In fact for a deterministic predictor the number missed
at the designated positions alone stochastically dominates a
binomial variable with parameters m and \(1/2\). Conditional on
the earlier bits, either one prediction is wrong on both choices
or the next fair bit chooses a wrong prediction with probability
one half.

Taking \(c=12m\) for \(m\ge4\) gives a linear number of mistakes
on linear-length or longer gaps with constant rank increments.
The choices here are **pooled across inputs**. A predictor with
the graph of one specified trajectory may know which parents
actually occur in it. The example gives no lower bound for such
a predictor on a single graph, for exponentially long waits, or
for counting the packed period.

## The twelve ranks

Use the [ordinary rank sweep](rank-cover.md) A. With origin at
the fixed first particle of a block, take
\[
\begin{aligned}
 z_0&=(0,0,0,0,4,4,5,6,7,8,8,8),\\
 z_1&=(0,0,1,2,4,4,5,6,7,8,8,8).
\end{aligned}
\]
The following finite identities are checked by the
[tests](rank_gap_branch_tests.py). The orbit of \(z_0\) has
period 42, contains \(z_1=A^{16}z_0\), reaches maximum last
position ten and meets all eleven internal cuts over a lap.
Both displayed rows are native with even head.

Write \(F_d\) for one update of the block with external, already
updated left neighbor d below the old first position. Use a free
right exterior. This means prepending that one neighbor, sweeping
and removing it. Only \(d=0,1,2\) need be considered, since all
larger distances give the same rule as two. Then
\[
\begin{aligned}
 F_1 z_0 &=(-1,-1,-1,-1,4,5,6,7,8,8,8,9),\\
 F_1 z_1 &=(-1,-1, 1, 1,4,5,6,7,8,8,8,9).
\end{aligned}
\]
For either z the last positions after
\(F_1,\ F_d F_1,\ F_e F_d F_1\) are respectively 9, 10 and 11,
for all nine pairs d,e. These short computations ensure that
nothing later on the left can change the next closing time.
In a real sweep the exterior on the right can first interfere
only at contact. On that tick the last particle advances from
ten to eleven toward a neighbor at twelve, so it is unblocked.

For a separate check on the packed trajectory, at width 50
cut 28 is free on outputs 47926 through 47978 with a contact
on each flank. Cut 40 stays free throughout those 53 outputs.
Subtracting site 26, ranks 29 through 40 start at \(A^8 z_0\)
and run through the whole cycle. Both phases used above are
therefore realized during this actual gap. This check concerns
the isolated orbit, without requiring either chosen phase to
occur just before the actual close.

## Constructing the chain

Start with c particles at zero. Append, for each bit \(b_i\),
the following list of twelve positions
\[
                     a_i+A^{1-t_i}z_{b_i}.
\]
Each block is Catalan on its own twelve sites, so the concatenation
is Catalan. The exponents are even. Each block thus starts in the
even-head sector and has an empty final cell. In occupancy notation
the boundary pair is zero followed by an even pile, including at the
packed prefix. All remaining pairs pass the [sector test](defect-front.md).
The initial state is directly on the section with a large head
and sixteen zeros.

On the [packed ramp](canonical-root-extension.md#1-the-root-and-its-two-terminal-ramps)
the first c particles reach site \(c-1\) for the first time at
\(t_0\). Until then every added block follows its autonomous
cycle. Every block has last position at most ten above its origin
and the following head is twelve above it, so there is no contact
between blocks. When the prefix reaches \(c-1\), block zero is
at \(z_{b_0}\) on the input. It undergoes \(F_1\). The three
last-position identities above give the next contact exactly two
ticks later, when the next block in turn undergoes \(F_1\).
Induction gives all claimed times and the first terminal visit
at \(t_m\). Every internal cut of every block has already met by
output 41. The preceding sites of the heads become positive at
their respective closes. Thus every site has been positive by
\(t_m\), proving [erodibility](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row).

For the unclipped path rule, let \(r_i<0\) be the preceding
contact at \(a_i\). It exists by periodicity and the forward
contact just proved. The inverse ramp gives
\(r_0=-(c-1)\) since at a free output the prefix inverse agrees
with the isolated one through the preceding contact and the
right head stays fixed.

For \(i+1<m\), suppose \(r_{i+1}\ge r_i\). Invert block i from
time zero down through \(r_{i+1}\). At every output used in this
inversion both exterior cuts are free, so its autonomous history
is recovered even on that last input, by the
[free-output inverse](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap).
The block's last site is therefore at most \(a_i+10\) and its
right neighbor is still at \(a_i+12\), contradicting that contact.
This proves strict nesting. The lower bound \(2c-3\) follows
from the first gap.

At \(t_i\) the union of contacts since \(r_i\) includes all
internal cuts up to \(a_{i+1}\), by the packed prefix at zero,
the internal contacts through output 41 and the closes already
listed. Cut \(a_{i+1}\), if present, stays free throughout.
The [parent rule](rank-gap-root.md#keep-the-cut-which-supplied-a-letter)
now gives the stated path. The prefix through \(a_i\) follows
its isolated dynamics up to and including the closing advance
and back through \(r_i\). Its row at zero uses only earlier
bits, so all the prefix information allowed to the predictor
is independent of the current bit.

The [constructor](rank_gap_branch.py) uses the displayed phase
formula. Tests compare all 32 five-bit words at c equal to 44
against the physical occupancy gates, the finite event paths,
the section and the parity test on every output.

    python3 -m unittest rank_gap_branch_tests
