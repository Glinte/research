# Canonical loop markers and a one-completion counter

The general loop marker belongs to a Catalan monoid, but canonical loop
markers are much more restricted. They vanish at every phase except
possibly the last n-1 phases before the root returns. The exceptions,
their erasure-clock excesses, and the one-point completion-cycle case
have exact descriptions.

This is a structural refinement and a concrete early exit for the exact
counter. Constructing the root completion is still charged. No
subexponential time bound follows.

## 1. Any prime visit kills all proper markers

For a Catalan state x and h ordinary sweeps, let M_(x,h)(k) be the remaining
width of G^h(x[:k]), for each initially balanced prefix length k, including
zero. The prefix-coupling lemma says this eroding state is the prefix of
A^h x of that remaining width.

Suppose the ordinary orbit visits a prime state, meaning a state with no
proper nonempty balanced prefix. Every initially proper marker must have
emptied by the next prime visit: its width never increases, so it cannot
be the full width there. Therefore over one ordinary period p,

    M_(x,p)(k)=0 for all balanced k<n.                    (1)

Only the full marker can survive. If the cycle is erodible, its remaining
width is less than n and the loop map squares to zero. If the cycle is
silent, the full marker stays at n and the loop map is idempotent. These
are the two cases of the prime-state dichotomy. This applies to every
phase of any cycle containing a prime, not only to the canonical orbit.

After indexing the b positive balanced lengths, the map has form
(0,0,...,0,j), with 0<=j<=b. In the erodible case j<b. This does not bound
the deletion times carried by a weighted profile.

## 2. The last terminal-one phase is explicit

Fix n>=2. Write R=R_n, p=p_n, x_t=A^t R for 0<=t<p, and h=H(R).
The previously proved root-erasure bound is h<=p. Put

    s=p-n+1.

Then x_s is the last terminal-one state before the root returns.

Here is a direct inverse-sweep proof. Define U_0 empty and
U_(j+1)=A_(j+1)^(-1)(U_j||1). For 0<=j<=n-1,

    A_n^(-j) R = U_j || (n-j) || 0^(n-j-1).              (2)

To pass from j to j+1, the rightmost active inverse gate changes
(n-j,0) to (1,n-j-1); the remaining leading inverse gates produce
U_(j+1). This proves (2) inductively. The inverse states have distinct
rightmost occupied positions j, so p>=n. At j=n-1 the last coordinate
is one. At 0<=j<n-1 it is zero. Thus s is indeed the last section visit,
and the following n-1 sweeps contribute no terminal visits.

Constructing and comparing these at most n inverse-tail states costs
O(n^2) coordinate and local-gate work. This does not require p.

## 3. Exact canonical loop map and erasure excess

Every proper marker vanishes over a lap by (1). The full marker satisfies

    G^p(x_t) = empty,                 0<=t<s,
    G^p(x_t) = G^t(R),                s<=t<p.              (3)

For the first case, a terminal-one state occurs after phase t and before
the next root. The full eroder has therefore lost at least one cell by
that root visit. Any surviving marker would be a proper balanced prefix
of R, which is impossible. For t>=s there is no terminal-one state in
the next p-t sweeps. No deletion occurs, so G^(p-t)(x_t)=R. Applying
another t eroding steps proves the second case.

The same argument gives clock information:

    H(x_t) <= p-t,                    0<=t<s,
    H(x_t) = p-t+h,                   s<=t<p.              (4)

Consequently, with

    e=max(0,h-s)=max(0,h-p+n-1),

the nonzero canonical loop maps occur at exactly the e phases
s,s+1,...,h-1. In particular e<=n-1, independent of p. Equivalently,

    H(x_t)>p  iff  s<=t<h,
    sum_(t=0)^(p-1) max(H(x_t)-p,0) = e(e+1)/2.           (5)

The excess clocks at those phases are e,e-1,...,1. At every phase,
H(x_t)<=p+n-1. If e>0 the maximum is exactly p+e; if e=0 only the bound
H(x_t)<=p follows. It would be incorrect to assert equality in that case.

Thus a large catalogue of abstract loop marker shapes is not the main
canonical difficulty. The ordinary clock and the ordered deletion times
remain to be constructed. Formula (3) uses an already known period;
it is not an independent way to discover that period.

## 4. Exactly when one completion determines the answer

Let B(x)=A^H(x)x be the completion map. Its canonical directed cycle has
winding one by the earlier synchronization theorem. It is a single
fixed point if and only if

    p-h <= n-1.                                         (6)

To prove this, a fixed point must have H(x)=p. For phases t<s, (4)
permits this only at t=0 with h=p. For phases t>=s, (4) makes H(x_t)=p
equivalent to t=h. If h=p the root is fixed; otherwise such a phase
exists exactly when s<=h<p. Conversely those states are fixed. In every
case satisfying (6), the fixed point is B(R).

There is a useful test that does not need p. Construct one exact weighted
root completion, obtaining its clock h, endpoint z=B(R), and positive-time
terminal count v through that interval. Compare z with A^(-j)R for
0<=j<=n-1. If a match occurs, then

    p=h+j,        v_n=v.                                (7)

Indeed h+j is a positive ordinary return time, so a positive multiple of
p. Since h<=p and j<=n-1<p, it is less than 2p and therefore equals p.
The remaining j sweeps lie in the silent final segment proved in (2),
so they add no terminal visits. Hence the ordinary period and section
parity, and thus the physical pulse count, are already known.

The match occurs exactly in the one-point completion-cycle case (6).
If it fails, use the already computed endpoint as the anchor for the
general completion-cycle counter. Its successful seed is reused, not
recomputed. At n=1 the root match gives period one; its exceptional parity
is set to zero.

This early exit saves the otherwise redundant full completion lap in
the one-point case. Its root-code and endpoint-assembly costs remain.
When (6) fails, the only new cost is the bounded inverse-tail test.

## 5. General loop-map diversity does not describe the canonical difficulty

The general Catalan-monoid inclusion cannot be substantially narrowed on
small chains: all two, five and fourteen order-preserving decreasing maps
on respectively two, three and four labels occur as actual Snaperz loop
maps. The finite witnesses in the audit have width at most twelve. This
is a complete realization statement for those chain sizes only.

There is also an elementary exponential family at arbitrary width. Let

    P=(2,2,0,0),       Q=(1,2,1,0).

These are consecutive phases of the silent three-cycle
2200 -> 1210 -> 3010 -> 2200. A P block has only its full positive balanced
prefix; a Q block has balanced lengths 1 and 4. Its proper marker erases
within the three-sweep loop, while its full marker survives.

For each binary word of length m concatenate m eight-cell blocks,
choosing Q||P for bit zero and P||Q for bit one. Every boundary is shielded,
so the factors evolve independently. The whole state has width 8m,
primitive period three, and exactly 3m positive balanced-prefix labels.
On ranked labels a+1,a+2,a+3 in block j, where a=3j, its loop map is

    bit 0: (a,   a+2, a+3),
    bit 1: (a+1, a+1, a+3).                            (8)

The image of a+1 recovers the bit. Thus there are at least 2^m distinct
ranked loop maps at width 8m, even with the same primitive period and the
same number of balanced labels. These maps are idempotent. An explicit
table listing every admissible ranked loop map on all Catalan inputs
would already have exponential size on this family.

This is not a general counting obstruction: the displayed states have
linear-size descriptions and trivial exact powers. They are all silent
and noncanonical. For a fixed canonical width, by contrast, (3) leaves
at most n zero-map shapes (one per possible label count) and at most n-1
nonzero phase maps. Hence at most 2n-1 ranked shapes occur along the entire
canonical orbit. This count forgets the physical locations of the labels
and all deletion times. The corresponding weighted profiles need not
have small descriptions or a small constructive catalogue.

## 6. Verification and cost

`canonical_loop_markers.py` composes the marker maps at all phases of a
supplied cycle using prefix and suffix products. This avoids a fresh lap
per phase; discovery of the supplied cycle remains a separate paid cost.
It also implements `count_tail_first`, the complete counter with the
inverse-tail early exit and the general completion-cycle fallback.

Five new tests and two related suites pass (17 tests total). They compare
the composed maps with independent eroders, verify the inverse-tail
formula and every possible matching offset through width thirty, check
the canonical excess identities at every phase through width twenty-five,
and check both counter branches and cap behavior.

The independent audit `results/canonical-loop-markers.json` enumerates all
290511 Catalan states through width twelve, in 5496 ordinary cycles.
There are 2581 cycles containing a prime (292 erodible, 2289 silent),
covering 169842 states. Every phase satisfies the collapse theorem.
Through width eight, 6916 individual prefix-marker results are also
checked by separately eroding those prefixes for the supplied period.
The 21 witnesses for all maps on at most four labels are retained.

For the canonical clock identities, the audit checks all 46829 phases
at widths 2--30, including the exact residual-marker formula (3), the
exception phases, and the triangular excess sum. Eighteen additional
clock samples at widths 35, 50 and 69 check both sides of the final
section boundary and the root-completion phase. These larger clock
checks are samples, not complete phase censuses. The inverse construction
and the proof supply the all-width statements.

All 42 complete counters at widths 1--40, 50 and 69 agree with the saved
exact counts and fresh scalar ordinary laps. The early exit succeeds at
widths 1,2,3,4,5,6,9,10,12,17,18,20. These are exactly the twelve controls
whose previously computed completion cycle has one point. In every
observed match j=0: the seed endpoint is the root. No control here supplies
an example with 0<j<=n-1; the theorem allows that case without asserting
that it occurs.

For example, width twenty now needs one completion query: 470 erasure
sweeps and 26 assembly sweeps, versus the old 940 and 52. It still exceeds
the 470 sweeps in a direct ordinary lap. At widths 35, 50 and 69 the
forward work is unchanged; the tail test adds respectively 34, 49 and
68 inverse sweeps. The hard cases therefore remain hard.

Across all 42 runs, the counter executes:

* 3615450 erasure sweeps / 160409686 gates;
* 136798 assembly sweeps / 2528904 gates;
* 802 inverse-tail sweeps / 26338 gates;
* 844 tail comparisons, charged at 28079 coordinate comparisons.

There are 318 completion queries, compared with 330 previously. Including
the inverse-tail work saves 870 literal sweeps overall but adds 4012 gate
operations overall: the avoided queries happen at relatively small widths.
These are exact operation ledgers, not a wall-time speed claim or a
subexponential bound.

The binary-product realization checks cover all 2046 binary words of
lengths 1--10, up to width eighty, and verify their exact maps and primitive
period three. Across the entire audit, independent references execute
3491450 ordinary sweeps / 159402502 gates and 2185531 erasure sweeps /
116012837 gates. The separate memoized erasure classifier adds 75417 sweeps
and 1861397 gates. Selected composition work and peak map entries are
recorded separately; no complete resident-memory or bit-work bound is
claimed for this finite audit. Unknown-clock scalar references have an
explicit two-million-sweep cap. Source and fixture hashes are verified.

The detour settles a useful question: abstract loop-map complexity is
small on the canonical orbit, even though it is exponential on the full
domain. Further abstract-map cataloguing is therefore not the next
counting milestone. The missing construction concerns the elapsed clocks
and deletion-time data inside weighted queries.
