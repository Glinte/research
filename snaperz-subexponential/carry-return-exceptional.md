# Counting only the substrings that cannot be split into lanes

The [pooled learner](carry-return-pooled.md) has a criterion in
terms of substring counts alone. We do not have to specify any
grammar, decide where interleavings start or end, or choose the
same strides at different occurrences of a word.

## The criterion

For a nonempty history word X and an integer q≥1 use families
L_1,...,L_q closed under taking contiguous factors, including the
empty word. Require X in L_1. A word U in L_d **splits** if some
integer m≥2 with dm≤q satisfies

    U[a::m] belongs to L_(dm) for every 0≤a<m.

Empty lanes are allowed. Every factor of a splitting word also
splits, since its lanes are factors of the same lanes after rotation.
Call all other words exceptional. For each d and tested length l let
E(d,l) count distinct exceptional words in L_d at that length.
The only tested lengths are

    5, 7, 10, 14, 20, 28, ... ,       l in {5·2^j, 7·2^j}, j≥0.

Write Z_q(X) for the minimum of max E(d,l)/l over the families.
An empty maximum is zero. In taking this minimum we may restrict
L_d to factors occurring in some X[a::d]. Indeed every candidate
split of such a word uses only these factors in the corresponding
higher-indexed families, so restricting to them loses no split.
This also makes the minimum finite and attained.

**Theorem.** For either circuit of the [pooled counter](carry_return_pooled.py),
take X separately for each history over the first lap. If some
q=exp(o(n)) has 1+max_X Z_q(X)=exp(o(n)) over all those histories,
the counter takes exp(o(n)) deterministic bit work from n alone.
The hypotheses are equivalent to existence of separate interleaving
grammars of subexponential size and path product, allowing the bounds
to change by subexponential factors. No such estimate on the actual
histories is known.

In one direction a grammar of size g with path products ≤q gives
Z_q(X)≤g. In L_d include all factors of the expansions of all rules
reached with product d before entering the rule. Include the empty
word at every d. Descend the outer binary concatenations containing
a factor of length l≥2. If the factor lies inside an interleaving its
lanes belong to the required higher family. Otherwise it crosses a
binary seam. There are at most g(l−1) such words, by the rule and
the number of positions on one side of the seam. This direction
even bounds E(d,l)/l at **every** length, counting literal rules
at length one.

The other direction uses the same pooled algorithm. Assume suitable
families with ratio at most Z. Adapt them to the four copies of X
used for the successive return tests by adding all factors of X⁴ to
L_1. This increases the bound to Z'=Z+3 at most since any new factor
must straddle one of three seams. We prove that the top budget need
only be O((n+1)(1+Z) q³). The count of all attempts and bit work
then follows verbatim from the [pooled work estimate](carry-return-pooled.md#counting-all-attempts).
At completion the learner has materialized grammars of the resulting
subexponential size and product. Restricting to the first lap gives
the claimed converse.

## Why an exceptional band consumes many distinct words

Consider any fresh parser task with a word in L_d. As in the pooled
proof, a counted phrase and the next letter cannot lie in a substring
having a copy wholly before the phrase starts, either in the current
task or in its earlier visible data. If a contiguous interval containing
that extension splits at m, the attempt at m must have exhausted a
fresh child in its last scale. That child's task word is a factor of
one of the indicated lanes, hence belongs to L_(dm). Select one such
exhausted child. These assertions need B≥q, and all selected calls
use products ≤q. As before, selected tasks with the same label
(sequence of strides and child indices) have their earlier tasks
available in full. There are at most q³ labels.

Take an interval I=[a,b) containing four phrase starts with width
w=b−a≤k, where k≥4 is a power of two, and with at least k−1 letters
to either side in this task. If I splits, the first three of the
four starts give three distinct selections as above. Otherwise choose

    l = 5k/4 when w≤k/2,       l = 7k/4 when w>k/2.

Consider the k/4+1 length-l windows starting at a−j for
k/2≤j≤3k/4. Both choices of l ensure that the windows are inside
the task and contain I. All are exceptional by factor closure.

These windows are pairwise distinct. Suppose the windows at a−j
and a−j−e agree with e>0. Every letter from a−j through b−1
agrees with its predecessor at distance e. Each subinterval of I
of length r≤k/2 therefore has an earlier copy disjoint from itself.
Shift it left by the smallest multiple of e which is at least r.
The last step still starts within the equalities above, since all
but the last step shift by less than r≤j. But the first four phrase
starts in I include a pair of successive starts at distance at most
floor((k−1)/3). The extension of the earlier phrase through that
next start has length at most k/2, contradicting the earlier-copy
property.

The witness windows of two exceptional bands at the same d,k and
same label from different tasks are disjoint **as sets of words**.
If a later window had appeared in the earlier task, I would already
have a source for its entirety, again impossible. Thus at each
label and scale there are at most

    (E(d,5k/4)+E(d,7k/4))/(k/4+1) ≤ 12 Z'

such exceptional bands if choosing just one band per task.

## The top phrase bound

For each selected child take its overloaded band at exhaustion. In
the endpoint grouping of the pooled parser this is an interval of
width at most k with both margins at least k−1, containing at least
four starts. Therefore only U=O((n+1) Z' q³) selected children at
all depths can have exceptional bands. Every other selected child
produces at least three further selections. If T is the total number
of selected children then 3(T−U)≤T, hence T≤3U/2.

The top task does not use a band limit. Divide its phrase starts in
chronological order into groups of four, leaving at most three
unused. For each group take I from the first start through the
fourth and let k be the least power of two at least w. At each k
there are at most four groups without the stated margins since
the intervals are disjoint and each has width greater than k/2.
Among the others use the argument above, except that witness windows
of **one** task should now be compared with each other.

At fixed k color the groups in sequence by index modulo three.
For two groups of one color, the earlier witness windows end before
the later interval starts. Indeed the earlier windows end at most
5k/4 positions after their own left endpoint a, and the two left
endpoints are separated by more than 3k/2. Therefore no two such
exceptional groups can share a witness word. There are O(Z') of them
per scale. The splitting groups each select at least three children,
already bounded by T. This proves the claimed top budget.

## A finite optimization with rational checks

For a supplied literal X the criterion has a small linear relaxation.
A vertex v is one distinct tested word u in the stride-d corpus
(the factors of X[a::d]). Use a membership variable x_v. Require
all d=1 memberships. Require x_v≤x_w for each tested proper factor w
of u in the same corpus. It suffices to use only the next smaller
tested length. Every smaller tested factor is contained in one of
these.

For each allowed m put a variable y_(v,m) bounded above by each
membership for a tested factor of any of the m lanes of u at product
dm. Again only the largest tested length present in each lane is
needed. Introduce an exception variable e_v and impose

    x_v ≤ e_v + Σ_m y_(v,m),
    Σ_(v at d,l) e_v ≤ l z                         for all d,l.

All variables except z lie in [0,1]. Minimize z≥0. With integral
membership variables the minimum is exactly Z_q(X). Given memberships
closed under the implications, include all corpus words whose tested
factors, including themselves if tested, have membership one. This
gives valid factor-closed families with exactly the selected tested
words. Now a split is allowed exactly when all the corresponding
membership tests succeed. Conversely, enlarging a family in this
way adds no tested words and cannot remove any split.

The fractional optimum z_* satisfies

    z_* ≤ Z_q(X) ≤ 4 q² z_*.

Indeed select x_v≥1/d². This respects the membership implications
and selects all mandatory words. For a selected v with no available
split after rounding, every m has some unselected required word.
Thus y_(v,m)<1/(dm)². Using Σ_(m≥2) m^−2≤3/4 gives
e_v≥1/(4d²). Summing at the fixed pair d,l proves the bound. So
a direct sufficient condition for the counter is even a fractional
assignment with subexponential q and z. A proof of such an assignment
need not construct or solve a literal program during counting.

### Truncation by span

One may retain just vertices of span 1+(l−1)d≤L. Every implication
from such a vertex uses another retained vertex. Therefore the
reduced LP is a lower bound. For an upper bound leave all omitted
memberships at products d>1 unselected. Keep all omitted root words
and charge them all as exceptional. If the first omitted tested
root length is l≤|X|, this adds at most (|X|−l+1)/l to the list of
ratios taking part in the maximum. No retained split is lost.

### Literal checks

The [measurement program](carry_return_exceptional.py) enumerates
these factors and uses SciPy only to propose the two witnesses.
For an upper bound try several thresholds, close the selected sets
under membership implications and count exceptions exactly. For a
lower bound write the constraints apart from variable bounds as
A v≤0. For any nonnegative integer row prices c, choose a positive
integer D large enough that D z + c A v has nonnegative coefficient
at z. Its minimum over the variable bounds is an exact lower bound on
D times the optimum. Set all mandatory variables to one and take the
smaller contribution from each remaining [0,1] variable. This checks
rounded solver prices even if the suggested floating point solution
is inaccurate.

    uv run --with scipy python carry_return_exceptional.py R 16 10 4 --limit 80
    uv run --with scipy python -m unittest test_carry_return_exceptional

Modes A,C,R use the gap circuit, V,P the prefix-parity circuit.
The remaining arguments are n, the zero-based site, and q. Optional
`--cap` sets the literal period cap, default 1000. Output fields are
p, number of vertices, number of variables, checked lower bound and
realized upper bound. The [tests](test_carry_return_exceptional.py)
compare with exhaustive selection on tiny words, including truncated
programs and arbitrary row prices.

Here are bounds for one R history at each width, rounding fractional
lower bounds down to three decimal places. The q=1 column gives the
exact ratio on the tested lengths. The width-16 runs used L=40 for
q=1,2 and L=80 for q=4. Other runs used all tested lengths.

| n | site | p | q=1 | q=2 | q=4 |
|---|---|---|---|---|---|
| 11 | 5 | 64 | 26/7 | [1.336, 10/7] | [0.556, 1] |
| 13 | 7 | 129 | 93/14 | [2.694, 3] | [1.154, 14/5] |
| 16 | 10 | 466 | 325/14 | [10.759, 82/7] | [3.987, 91/10] |

These finite bounds concern one history each. They do not establish
a growth rate for the maximum over the circuit, or a time saving on
these widths.
