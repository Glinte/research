# Exponential filter collisions remain after erodibility and the known root colors

**Theorem.** Let n be even. A q-state deterministic automaton with
permutation letter transitions reads the binary Catalan encoding and
accepts the canonical all-one state O_n. The automaton and decoder may
depend arbitrarily on n. For every even L>=6 with floor(n/L)>=q^2, it
accepts at least

    2^((L-1)*(floor(n/L)-q^2))                          (1)

distinct noncanonical states satisfying

    c(x)=0,       chi(x)=eta(x)=0.                     (2)

Thus q=o(sqrt(n)) still forces 2^(n-o(n)) false positives **inside the
erodible joint-color promise**, along even widths. This rules out
subexponential survivor enumeration after applying those prefilters and
such a reversible automaton. No canonical-period growth assumption is
used. Exact canonical membership on this promised domain requires
q>sqrt(n/6), by taking L=6 in (1).

The construction also applies to singular automata passing the same
finite graph test as the [balanced-block theorem](balanced-block-filter-obstruction.md),
with a different guard and a restricted block alphabet. It does not
prove the result for all singular automata.

The additional **sector filter rejects these particular witnesses**.
This note does not establish an exponential collision family inside
the intersection of erodibility and the canonical sector, nor inside
the sixteen-zero suspension. Those stronger promises remain separate.

**Follow-up:** the [joint-sector survivor bound](joint-sector-filter-obstruction.md)
now rules out enumeration after the combined erodible-sector-color
prefilters and reversible q=o(sqrt(n))-state models. It counts at least
2^(n/2-o(n)) survivors, without asserting that all are false positives.
The stronger certified-foreign family inside that promise remains open.

## 1. Root compositions are erodible and have exponential multiplicity

For a positive composition lambda_1+...+lambda_k=L, concatenate the
physical roots

    R_(lambda_1) || ... || R_(lambda_k).

There are exactly 2^(L-1) such states. The composition is recovered
uniquely: each positive occupancy lambda starts a root block, followed
by lambda-1 zero cells. Every state is Catalan.

The proved [root-append identity](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core)
gives c(x||R_j)=c(x). Starting from the empty state, every root
composition is therefore erodible. This uses closure under appending
roots, not an assumed closure under arbitrary erodible concatenation.

The root-append identity itself follows from inverse gates: writing
B(x)=A^-1(x||1), one has

    A^-j(x||R_k)=B^j(x)||R_(k-j),  0<=j<=k,

with the last root omitted at j=k. Invariance of c under inverse sweeps
and under appending one then gives the claim.

## 2. A static guard excludes the canonical even-width sectors

Use the six-cell prefix

    H=(1,1,1,1,2,0)=R_1||R_1||R_1||R_1||R_2.

At even widths the canonical orbit lies in the two proved alternating
sectors S_0 and S_1. In S_0, each aligned pair must be of the form
(0,even) or (odd,odd). In S_1, the first occupancy must be positive and
even. A state beginning with H is in neither sector: its first cell is
one, and its aligned pair at positions four and five is (2,0).
Hence every even-width Catalan extension of H is noncanonical.

Its first four cells agree with O_n. Both known colors depend only on
those cells and are zero there, proving chi=eta=0. If its remaining
suffix is a root composition, the entire state is one too, proving
c=0 independently of any erasure-time bound.

This guard is not shielded. Its noncanonical certificate is sector
exclusion at the supplied even width, not permanent survival of a prefix.
Odd widths cannot be inferred by appending one.

## 3. Restrict every free and repair block to root compositions

Fix even L>=6. Take the block alphabet B_L to be all root compositions
of width L. It contains O_L and the guard block H||O_(L-6), and has
size 2^(L-1). All concatenations of these blocks, followed by any number
of ones, remain root compositions.

Use the balanced-block phase graph and repair argument with this
alphabet. For reversible automata the graph reachable from the initial
state is closed and strongly connected. If ell is the all-one block's
cycle length, it has at most q*ell<=q^2 vertices. One guard block and
at most q^2-1 repair blocks suffice to return to exactly the automaton
state attained by O_n, at exactly the same total width.

For n=kL+r, every choice of the k-q^2 free root-composition blocks gives
a distinct accepted state. The bounded repair uses blocks from the
same alphabet, and the final O_r is also a root composition. The fixed
prefix H is unchanged. Every state therefore satisfies (2), is
noncanonical, and has the same automaton output as O_n. This proves (1).

For q=o(sqrt(n)), choose even L tending to infinity with Lq^2=o(n),
for example the largest even integer at most sqrt(n/q^2). Eventually
L>=6, and

    (L-1)*(floor(n/L)-q^2) = n-o(n).

The statement is restricted to even n. That infinite subsequence
already rules out an exp(o(n)) worst-case bound for the stated
enumeration method.

For a singular model, the graph certificate instead verifies that the
guard can enter the closed component of the all-one block trajectory.
A shortest entry path and the repair consume at most q*ell<=q^2 blocks
when the test passes. The same count follows for a full root-composition
alphabet; a supplied subalphabet gives its cardinality to the number
of free blocks. Failed graph tests remain inconclusive.

## 4. Membership and score certificates inside the promise

The constructed states and O_n have the same automaton state, erasure
core zero, both known colors zero, and root indicator zero. Thus any
decoder of those quantities must assign them the same value. The
collision excludes exact canonical membership, and both existing
score-and-clock certificates for such score features, regardless of
the clock's representation or complexity.

This remains true if the counter is promised c=chi=eta=0 from the start.
That domain is invariant under the sweep, so the certificate arguments
apply to its induced permutation as well. The construction does not
assume that recognizing or counting the erodible domain is cheap.

As a simpler consequence without an automaton, H followed by an arbitrary
root composition gives at least 2^(n-7) explicitly noncanonical states
inside (2) for every even n>=8. This improves the older domain-size
construction and, unlike a mere size bound, identifies the counted
states as false positives without assuming anything about p_n.

The sector predicate supplies a genuine distinction: it separates O_n
from every witness here. Further work on the combined erodible-sector
domain must use another noncanonical certificate; the shielded prefixes
from the preceding theorem and the bad-sector guard here cannot simply
be reused under that stronger promise.

## 5. Verification and the remaining joint-domain gap

[erodible_block_filters.py](erodible_block_filters.py) specializes the
balanced-block constructor. The shared verifier checks the proof type:
an erodible certificate must use the exact six-cell sector guard, even
block and total widths, and root compositions for **all** free and
repair blocks. Supplying an arbitrary Catalan or merely erodible block
is rejected. A separate point-witness verifier checks the factorization,
known colors, sector exclusion, and equality of the automaton output.

The [saved audit](results/erodible-block-filter-obstruction.json) verifies:

* All 1,024 root compositions through width ten, including the empty
  state, and 43 guarded states at even widths six through twelve by
  independent literal erasure. The memoized control pays for 5,089
  erasure sweeps; that cost is not hidden in the construction theorem.
* Every binary transition pair through three states, plus all 576
  four-state permutation pairs. All reversible cases and 685 singular
  cases pass; twenty singular three-state models are inconclusive for
  this guard and alphabet.
* 9,216 literal constructed false positives, including a five-state
  reversible model whose phase graph has 25 vertices. Every witness
  has a root-factor certificate of erodibility, both root colors zero,
  a bad sector pair, and the same automaton state as O_n. Their large
  erasure paths and canonical orbits are not traversed.
* Symbolic family bounds with no family enumeration. At width 1,000,000,
  any reversible seven-state automaton accepting O_n retains at least
  2^986013 of these promised-domain false positives.

The stronger erodible-sector domain is checked separately by explicitly
enumerating the listed small Catalan domains and paying for complete
root cycles. At all applicable widths in this table, adding the known
two root colors leaves the counts unchanged:

| n | Erodible states in the sector | Canonical period | Foreign states |
|---:|---:|---:|---:|
| 2 | 2 | 2 | 0 |
| 4 | 6 | 6 | 0 |
| 6 | 14 | 14 | 0 |
| 8 | 44 | 30 | 14 |
| 10 | 150 | 32 | 118 |
| 12 | 500 | 34 | 466 |

For example, (1,1,1,1,1,3,0,0) is an erodible root composition in the
canonical sector and both root-color zero sets, but is outside the
width-eight canonical cycle. This finite control does not make its
extensions noncanonical at all widths. The table inspects 226,386
Catalan states and uses 118 canonical sweeps plus 3,889 memoized erasure
sweeps. It is separate from the orbit-free constructor and proves no
asymptotic bound inside the full joint promise.

```sh
python erodible_block_filter_audit.py results/erodible-block-filter-obstruction.json
python -m unittest test_erodible_block_filters test_balanced_block_filters test_fixed_width_reversible test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 62 focused tests pass, including odd-width rejection, invalid repair
alphabets, changed promise flags, and the independent erasure controls.
