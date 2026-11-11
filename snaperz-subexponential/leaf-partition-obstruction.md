# The learned partition cannot be repaired by relabeling

The preceding [membership pilot](countable-membership-learning.md) showed
that its selected classifier is inaccurate and noninvariant. This note
asks whether different labels on the same regions could repair it.

**All-width result.** Let L_n(x) be the leaf ID of that fixed, saved
255-node tree. For every n>=65, every sweep-invariant function of L_n(x)
is constant on C_n. Its smallest invariant union of leaves containing
the root is therefore the entire Catalan domain. More generally, every
exact autonomous deterministic factor through L_n is constant.

**Filtered-domain result.** At width 50, a canonical state and a verified
noncanonical state share leaf 98. Both are erodible and belong to the
certified sixteen-zero suspension. Thus no relabeling of these leaves
decides canonical membership even when the existing filters are supplied.

These conclusions concern the frozen partition. They allow arbitrary
nonlinear and width-dependent postprocessing of its leaf ID. They do not
rule out different thresholds, additional tests, larger partitions,
histories, or recursive membership descriptions. The all-width theorem
is on the full Catalan domain; it is not asserted on the erodible
suspension alone. The separate filtered collision is a width-50 result.

## 1. A finite partition graph suffices

For any partition of a finite permutation domain, put an edge i->j when
some state in region i sweeps to region j. If h of the region ID is an
invariant, each edge forces h(i)=h(j). An undirected connected spanning
subgraph is enough to force every invariant h to be constant. It is not
necessary to construct or count all graph edges.

In particular an invariant union of regions has a constant indicator on
each connected component. If all regions are connected, the only such
unions are empty and the full domain. A union containing the root must
be the latter. This concerns forward closure too: a forward-closed subset
of a finite permutation domain is also inverse-closed.

There is a stronger consequence when the graph also has a self-loop.
Suppose an arbitrary function f of the region ID and a deterministic map
T satisfy

    f(L(Ax)) = T(f(L(x)))        for every x in C_n.       (1)

The image Y of f is finite. Since A is a permutation, T(Y)=Y, so T is a
bijection on Y. A self-loop gives a fixed value y of T. Along any edge,
if either endpoint has value y, the other does too: forward propagation
uses T(y)=y and backward propagation uses injectivity. Connectivity
therefore makes f constant. This includes arbitrary vector-valued or
real-valued encodings; it does not assume linearity or a bounded target
alphabet beyond the finite image of the supplied partition.

## 2. The leaf set stabilizes at a computable width

The selected tree tests the first/last 32 positions and corresponding
prefix surpluses/suffix deficits. Every explicit width threshold is at
most 30. At n>=65 the two observed end windows are disjoint and have at
least one unobserved cell between them; all width branches are fixed.

For each surviving leaf, separately collect constraints on the left
32-cell block and on the reversed right 32-cell block. On the left,
partial masses are at least the number of cells. On the reversed right,
partial masses are at most the number of cells. Coordinate and partial
mass constraints are integer intervals.

The attainable masses after each coordinate also form an interval:
add the coordinate interval to the previous mass interval, then intersect
the new prefix interval. Empty coordinate intervals and empty resulting
mass intervals make that leaf impossible. This calculation is exact by
induction; it does not enumerate block states.

Let l and r be the minimum possible total masses of the two end blocks,
and let K=32. With m=n-2K>=1 interior cells, they can be joined iff

    l+r <= n.                                           (2)

Necessity follows from nonnegative interior mass. For sufficiency choose
the end blocks attaining their minima, put all n-l-r interior mass in
the first interior cell, and put zeros in the others. After that first
cell, the height above the Catalan lower boundary is `m+K-r-1`, which
falls by one to `K-r>=0`. The reversed-right prefix bounds then ensure
that every prefix through the final block is admissible. The left block
is admissible by construction.

For a general supplied end-window tree, this computes an explicit
stabilization threshold from its width tests and the leaf minima. In
the saved tree, exactly 73 leaves survive and every one satisfies (2)
already at n=65. These are precisely its nonempty leaves for **every**
n>=65. The certificate records all 73 pairs of minimum masses.

## 3. A sweep-edge padding identity

Read a sweep as a streaming transducer, retaining its un-emitted carrier.
Immediately after reading input coordinate k, suppose the carrier is
c in {0,1,2}. Feeding two extra input ones returns the same carrier:

| Carrier before | Two emitted occupancies | Carrier after |
|---:|---|---:|
| 0 | 0,2 | 0 |
| 1 | 2,0 | 1 |
| 2 | 1,1 | 2 |

If x'=x[:k+1] || 1^(2q) || x[k+1:], the exact identity is

    A(x') = A(x)[:k] || B_c^q || A(x)[k:],                (3)

where B_0=(0,2), B_1=(2,0), and B_2=(1,1). Input insertion is **after**
coordinate k, whereas output insertion is **before** coordinate k.
This offset matters because the carrier has not yet been emitted.
The table proves (3) by repeating the two-gate calculation q times.

Inserting ones preserves the Catalan inequalities. If

    K <= k < n-K,

both inserted blocks lie outside the observed end windows. Thus the
source and target leaves are unchanged, once width tests have frozen.
Each one-step witness edge at width n extends to every width n+2q.
No long orbit or growing-time simulation is needed for this extension.

## 4. Two finite spanning certificates prove every larger width

The [constructor](leaf_partition_audit.py) builds leaf-counting DPs and
draws exact samples from their regions. It retains only sweep edges with
a valid padding cut, merging connected regions as witnesses appear.
A sampling cap is an experimental stopping rule, not a proof of failure.

At each of widths 65 and 66, it finds 72 edges forming a spanning tree
on all 73 active leaves. It also supplies a self-loop from the known
canonical root-cone phase

    (n-32, 1^32, 0^(n-33)) = A_n^32 R_n.

That state's image has the same leaf ID, and its padding cut has carrier
two. The general leaf graph and self-loop conclusions of Section 1 now
apply. Section 3 transports the width-65 certificate to every larger odd
width and the width-66 certificate to every larger even width. Section 2
ensures that no new, unrepresented leaves appear. This proves the stated
all-n result, rather than extrapolating sampled connectivity.

The [verifier](leaf_partition_certificate.py) recomputes the eventual
leaf set, checks every state is Catalan, independently sweeps all 146
edges, checks their leaves and cuts, verifies both spanning trees and
self-loops, and checks the root-cone forms. Its finite sweep work is 9417
local gates. The unbounded extension follows from (2)--(3).

Consequently the invariant-union repair counts C_n states, with C_(n-1)
ending in one. This is not the canonical set: for n>=4, the valid state
`(1,2,1,0)||1^(n-4)` has the nonzero invariant color, unlike the root.
The repaired domain remains exponentially large; for example
`C_n >= 4^n/((n+1)(2n+1))` follows by bounding the largest binomial
coefficient by the average in `(1+1)^(2n)`. No lower bound on the
canonical period itself is assumed or obtained.

## 5. A same-leaf collision inside the actual training promise

The all-width spanning witnesses are general Catalan states. To avoid
using that broader domain to reject a conditional classifier, a separate
audit works inside the erodible suspension at width 50.

A fresh complete root lap finds a canonical state at phase 27593 in
leaf 98. The saved noncanonical lookalike is in exactly the same leaf.
The audit records both full vectors. Both normalize to the sixteen-zero
section; their normalizations take 149 and 295 sweeps, respectively.
The positive normalized state belongs to the freshly collected 936-state
root section set, while the negative one does not. The complete root
lap has period 439822 and 71672 terminal-one visits.

Erodibility of the negative has a short structural certificate. Its
first 30 coordinates form a balanced prefix of the saved canonical
source, independently found at root phase 366687 in that same fresh lap.
Its remaining coordinates are explicitly verified concatenated roots.
The proved balanced-prefix and root-append properties therefore give
erasure core zero. The positive is canonical and hence erodible.

An earlier attempt to classify the negative by literal erasure reached
a 100000-state cap. It gave no conclusion and is not used as evidence.
The structural certificate replaces that failed computation; the
lookalike's short inverse first-event clock was not its full erasure time.

Thus even arbitrary relabeling after applying the existing filters must
assign the same answer to these two opposite membership instances. The
partition must be refined or replaced to resolve them. This is stronger
than saying that the particular fitted labels were wrong.

## 6. Work and research consequence

The [saved audit](results/leaf-partition-obstruction.json) includes all
witness states, cuts, leaf minima and sizes, both source digests, and
construction/verification work. The two finite discovery runs use:

| Base width | Samples | Counting-DP transitions | Witness gates |
|---:|---:|---:|---:|
| 65 | 292 | 3166909 | 16256 |
| 66 | 584 | 3314088 | 36660 |

Additional finite padding controls check one, two, and seventeen inserted
pairs, using 34091 gates. The filtered collision uses a separate complete
width-50 lap costing 21551278 gates. These are verification/discovery
costs; none is presented as accelerated canonical counting.

Tests compare eventual leaf feasibility with exact counting, check (3)
on complete small Catalan domains, verify region sampling, recheck the
saved certificate, and reject altered cuts or missing spanning edges.

    python -m unittest test_leaf_partition_certificate test_countable_membership
    python leaf_partition_audit.py

The result closes relabeling, invariant closure, and autonomous decoding
of this particular learned partition. It does not close the countable
threshold-tree language. Further work needs additional distinctions,
such as an independently justified arithmetic or recursive predicate,
rather than different output labels on the same regions. The original
subexponential counting objective remains unresolved.
