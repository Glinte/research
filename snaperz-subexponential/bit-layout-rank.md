# Arbitrary bit orders and universal tensor contraction interfaces

**Result.** The exponential power/event rank obstruction extends to
**every ordering of individual input and output bits**, and every binary
tree over those bits. Use fixed-width positional binary occupancies,
with b=ceil(log2(n+1)) bits per cell. The lower bound is exponential in
the physical width n; the combined input/output has 2nb bits.

The result also forces an exponentially large interface in every binary
contraction tree of any tensor network for the universal exact relation,
including networks with cycles. Such a network may have a polynomial
description. The conclusion concerns dense intermediate arrays and
explicit universal boundary-response tables, not graph-description size
or arbitrary evaluation algorithms.

Both conclusions hold over every field, at one linear-time power and at
an appropriate dyadic power. They also hold for a universal exact
first-event endpoint relation with its common delay supplied. All cross
inputs and outputs are Catalan with chi=eta=0. **Erodibility is still
unproved**, and no canonical-only or scalar-clock hardness is asserted.
The earlier [paired-cell layout theorem](layout-independent-rank.md)
supplies the physical transport; this extension removes its requirement
that corresponding input/output cells, or even bits of a cell, stay together.

## 1. One varying bit in each transported occupancy

Keep the earlier construction's parameters

    k>=5m+1,    n>=4k+11m+16,    a=k+7.

Write x for the input and y for the output of I^k. Designate the following
2m distinct bit variables, indexed by their physical positions:

    X_i = least significant bit of x_(a+i),    0<=i<m,
    Y_j = least significant bit of y_(a+j),    m<=j<2m.     (1)

These variables are fixed before choosing a layout or a hole pattern.
Let S be any subset of **all** input and output bit variables containing
between 2m/3 and 4m/3 of the designated variables.

The same crossing count as in the paired-cell theorem applies. If l of
the X variables and r of the Y variables are in S, the opposite-side
pairs number

    l(m-r)+(m-l)r >= 4m^2/9.

Group by displacement H=j-i and by the side containing X_i. Some H and
orientation contain e>m/9 pairs. Choose those source positions for the
constant-weight data family: their occupancies are two or three, with
exactly floor(e/2) threes. Separated holes transport every selected value
from a+i to a+i+H at time k, with no signature dependence elsewhere.

Crucially, the binary encodings of two and three are

    ...0010,       ...0011.

Only the least significant bit changes. Therefore every varying input
bit belongs to the selected X variables on one side of S, and every
varying output bit belongs to their selected Y variables on the other.
All other bits are constant across the signature family. This includes
the higher bits of each data cell, even when a cut places them on the
opposite side from that cell's least significant bit.

Crossing row sigma with column tau thus gives exactly the complete
binary encodings of `(x_sigma,I^k x_tau)`, or the reversed signature
assignment. It never produces a mixed or invalid occupancy. Every cross
pair is inside the promised Catalan/color domain. The minor is the identity
matrix of size

    B=binomial(e,floor(e/2)) >= 2^(m/9)/(m+1).               (2)

Hence every extension of the promised relation to all binary strings has
rank at least B across this cut, over every field. No behavior on invalid
binary strings is assumed.

This is not a theorem about every binary encoding of a Catalan state.
For example, it does not transfer unchanged to a variable-length Dyck
word, a globally transformed code, or an encoding with duplicated bits.
The one-bit difference of the transported local occupancies is essential
to the proof of valid cross splices.

## 2. Orders, trees, blocks, forward time, and first events

In any ordering of all 2nb bits, stop after m designated variables have
been read. The cut is balanced for (1), irrespective of how input and
output bits or bit positions are interleaved. A linear matrix-product
representation therefore needs bond dimension at least B somewhere in
every order. Accepting-path splicing gives the same cut-state bound for
exact nondeterministic read-once recognizers, including ambiguous ones,
and for deterministic ordered decision diagrams.

In any binary tensor tree, weight the designated variable leaves by one
and all other leaves by zero. A weighted centroid supplies an edge with
between one third and two thirds of that weight on each side. Its bond
dimension is at least B. The same argument permits arbitrary groups of
variables as long as no block contains more than floor(m/3) designated
variables: a linear block order can cross the midpoint without leaving
the balanced range, and a binary block tree still has an internal
weighted centroid. Whole occupancies and paired physical cells each
contain at most one of these designated variables.

For the forward relation y=A^k x, designate the output bits at positions
a+i and the input bits at positions a+j instead. Swapping the logical
input and output of the transport construction preserves the identity
minor; the order need not be symmetric under that swap.

For the first-event relation, use the existing guard around I^k x_sigma.
The output contains x_sigma. Shift the designated positions by k+2,
and again assign the first group to the output and the second to the
input. The guard contributes only signature-independent bits. Every
cross input has first forward event exactly k, and every output has
the scalar fibre clock 2k, as proved in the preceding event theorem.
Grouping and bit order do not alter those physical facts.

Thus all earlier width bounds are retained:

| Relation | Width sufficient with k>=5m+1 | Linear-power rank lower bound | Dyadic-power rank lower bound |
| --- | --- | --- | --- |
| A^k or I^k | n>=4k+11m+16 | 2^(n/279-O(log n)) | 2^(n/459-O(log n)) |
| First-event endpoint | n>=6k+11m+20 | 2^(n/369-O(log n)) | 2^(n/639-O(log n)) |

These bounds are uniform over bit layouts chosen after the width and
power are known. The dyadic case is reached after O(log n) squarings.
It requires no hypothesis on canonical-period growth.

## 3. General tensor networks: a cut capacity bound

Let a tensor network over a field represent any function agreeing with
the exact relation on the promised inputs. Its internal graph may have
cycles. Supply each physical Boolean variable at its own selector tensor;
copy tensors may distribute it inside the graph. All other tensors have
constant field coefficients. This is the usual representation of one
universal relation tensor evaluated at different bit assignments.

Partition the tensor vertices into U and its complement. Let S be the
physical variables whose selector tensors lie in U, and let delta(U) be
the internal edges crossing the partition. For bond dimensions d_e, set

    D_U = product_(e in delta(U)) d_e.

Contracting inside the two sides, with the crossing indices left open,
gives the factorization

    K(u_S,u_notS) = sum_(alpha in boundary assignments)
                       L_alpha(u_S) R_alpha(u_notS).

There are D_U summands, so rank_S K<=D_U. If U contains between one third
and two thirds of the designated selector tensors, section 1 gives

    D_U >= B,
    sum_(e in delta(U)) log2(d_e) >= log2(B)
                                    >= m/9-log2(m+1).       (3)

This proof does not assume that the network is a tree, that bond
dimensions agree, that coefficients are positive, or that tensors have
uniform degree. It uses a promised-domain identity minor, so arbitrary
values assigned outside the Catalan domain do not avoid it.

## 4. Every binary contraction plan exposes an exponential interface

Take any binary contraction tree whose leaves are the original network
tensors. A leaf gets weight one if it is a designated selector and zero
otherwise. The weighted-centroid argument again gives a tree edge with
balanced weight on both sides. One side is an actual contraction subtree,
representing a vertex set U of the original network. All edges crossing
delta(U) remain as boundary indices of that intermediate tensor. Its
dense array therefore has D_U>=B entries.

Consequently no binary contraction order of this unchanged universal
network has subexponential dense interface size in physical width n.
The graph can still be polynomial-size. Choosing a contraction order
adaptively does not reduce its formal dimensions; each resulting binary
tree has a cut satisfying (3).

There is also a sparse **universal-table** statement. Regard each boundary
entry L_alpha as a function of the physical variables inside U. The
matrix of these functions must have rank at least B, because multiplying
it by the complementary response matrix produces the rank-B minor.
It therefore has at least B linearly independent, nonzero columns. An
explicit list of boundary-response functions still has at least B entries,
even if identically zero entries and identical functions are omitted.

This does not lower-bound the number of nonzero entries at one particular
input assignment. Value-dependent simplification, conditional layouts,
distributive rewrites, sums of separately contracted networks, and an
implicit formula for a family of boundary entries are not covered.
Nor does (3) imply that slicing some unrelated small control variable,
then choosing a different representation per slice, requires B slices.
Only explicit enumeration of this balanced interface has that bound.

## 5. What this does and does not settle

This closes two previously stated escapes: arbitrary input/output bit
interleavings in positional binary, and replacing a tree with a cyclic
network while retaining explicit universal contraction interfaces.
It is a representation/contraction obstruction for an unrestricted
Catalan power or event operator with both known root colors.

Ordinary physical simulation evaluates these particular k=O(n) examples
in polynomial time. The theorem cannot be read as an evaluation-time
lower bound, a canonical counting lower bound, or a hardness result for
the output fibre clocks, which remain exactly 2k in the event family.
An erodible-only restriction, a genuinely different encoding, conditional
implicit composition, or direct scalar counting still needs separate
analysis. No subexponential counter is obtained here, and ETH is not used.

Constructors and independent tests:

```sh
python -m unittest test_bit_layout_rank
```

## 6. Finite audit and work accounting

The [saved audit](results/bit-layout-rank.json) tests all three relations
against eight bit orders or trees at m=9 and m=18. These include input
before output, output before input, high bit planes first, shuffled bits,
balanced trees, and a comb tree. An order that places X_i next to Y_(m+i)
aligns one displacement deliberately; selecting another hole count still
produces a crossing family. Six larger cases use m=36, and six controls
use dyadic powers at widths 256 and 1024.

Across these sixty cases, the audit independently replays 219 physical
signatures and checks 829 cross-spliced bit pairs. It checks that all
unselected bits stay fixed, decodes every cross, checks Catalan validity,
and compares with independently replayed forward/inverse endpoints.
Every event signature also has its literal first-event delay and scalar
minimum-clock certificate checked. Seven minors are enumerated completely;
the larger ones are sampled, with their full size supplied by the proof.
For example, at m=36 the matched-displacement order yields eighteen
signature sites and a proved minor of size 48,620; two signatures and
four crosses are replayed for each relation in that larger control.

The earlier exhaustive check of 69,618 balanced marker cuts is reused
with its source digest, not counted as a new run. New physical work is:

| Work | Count |
| --- | ---: |
| Constructor inverse sweeps | 16,824 |
| Constructor flux evaluations | 10,237,292 |
| Independent inverse and forward verification gates | 20,474,584 |
| Event forward sweeps / gates | 5,576 / 4,388,316 |
| Scalar prefix sweeps / gates | 5,503 / 3,815,472 |
| Encoding bits written | 2,408,940 |
| Cross bits written, and separately decoded | 8,842,800 each |
| Constant-bit comparisons | 1,708,350 |

The JSON also records layout validation, tree traversal, routing, and
domain checks per case. These are counted operation categories, not a
complete instruction count or a runtime claim. The general-network
conclusion follows from the cut-factorization proof; no arbitrary-network
contraction benchmark is claimed.

```sh
python bit_layout_rank_audit.py results/bit-layout-rank.json
```
