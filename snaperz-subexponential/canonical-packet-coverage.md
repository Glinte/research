# Where packet returns can occur in canonical computations

The closed packet family has an efficient counter when its suffix is
small. Its full inputs are noncanonical, so the next applicability test
is whether a packet can occur as an independently advancing suffix of a
canonical state. The answer depends on width parity. At even width the
known alternating sectors exclude every packet-section suffix, and an
arbitrary packet phase must receive an incoming interaction before its
next section return. At odd widths there are certified canonical examples
of complete independent packet returns. Their incoming clocks are still
constructed by literal prefix evolution.

This does not yield a subexponential canonical counter. It identifies
where the new return identity applies and a structural limit on extending
it using only inactive boundaries.

## 1. Even-width exclusion, including arbitrary packet phases

Recall the [alternating-sector theorem](local-score-obstruction.md):
at even width every canonical state is in S_0 or S_1. In S_0 all aligned
pairs are good, meaning (0,2a) or (2a+1,2b+1). In S_1 the head is positive
even, the terminal coordinate is zero, and all staggered pairs are good.

**Lemma.** In either sector, every positive even coordinate except the
head has a zero immediately to its left.

**Proof.** A positive even value cannot be the first coordinate of a
good pair. As its second coordinate it must be paired with zero. The
unpaired terminal coordinate in S_1 is zero. These exhaust all indices
except the head.

A packet-section state has initial coordinates (h+2,2,0), with h>=1.
Its second coordinate violates the lemma wherever the state is embedded.
Thus no canonical state of even width contains such a substring, in
particular no balanced suffix belongs to the packet section. This is
an all-width consequence of the sector theorem, not an extrapolation
from a finite scan.

There is also a statement about phases outside the section. Fix k>=m+2
and a cycle in the closed packet family. Every phase on that cycle has
a next packet-section visit in at most 3k+m-6 sweeps: consecutive visits
are separated by 3k+h-6, where 1<=h<=m. Suppose such a phase is a suffix
of an even-width canonical state, and its next section visit would be at
time d. Its incoming boundary must interact by time d. Otherwise the
independent suffix evolution would place a forbidden (h+2,2,0) substring
in a canonical state at time d. Contact at time d itself is allowed by
this conclusion. Consequently a complete packet excursion cannot be
embedded at even canonical width using an inactive incoming boundary,
even if recognition starts at an arbitrary phase of the packet cycle.

This does not exclude a driven packet rule that accounts for incoming
interactions, another background, or a different induced map.

## 2. An exact guarded return at a balanced cut

Let x=u||X(k,h,z), where u is a nonempty Catalan prefix and X is the
packet state. Put T=3k+h-6, and assume k>=h+2. A sufficient and necessary
condition for independent evolution throughout this complete excursion
is

    (A^t u)_last = 0,    for every 1<=t<=T.                 (1)

The packet head stays positive under its isolated sweep. The
[first-interaction theorem](inert-cut-clocks.md) therefore applies with
threshold one. If (1) holds, the endpoint is

    A^T(u) || packet_return(X).endpoint,

and the whole-state terminal count is exactly the packet return's count.
If the first failed test is at t<=T, independence fails at that time;
testing only the endpoint of the prefix would be unsound. The half-open
terminal observation includes times 0 through T-1, as in the original
packet theorem.

`canonical_packet_guard.py` recognizes all balanced proper suffixes in
the closed family and constructs one such guarded return. The recognition
uses coordinates only. The constructor pays T prefix sweeps on a success,
or the first-interaction time on rejection, and charges all smaller tail
powers separately. It performs no full-state sweeps, but it still has
one prefix sweep for every elapsed sweep. The earlier literal-prefix
accounting bound continues to apply; a lower source-gate count would not
by itself show fewer temporal steps or a subexponential runtime.

## 3. Canonical examples and the bounded audit

Here phases start at R_n, with phase zero the root. Initial direct probes
found complete guarded returns at these entrances:

| n | Phase | Cut | k | First incoming contact | Complete packet returns before contact | Their total time |
| --- | --- | --- | --- | --- | --- | --- |
| 29 | 2847 | 23 | 4 | 9 | 1 | 7 |
| 31 | 1590 | 26 | 4 | 24 | 3 | 21 |
| 33 | 8945 | 26 | 5 | 18 | 1 | 10 |
| 35 | 5944 | 25 | 7 | 58 | 3 | 48 |

These are finite canonical membership certificates obtained by replay
from the root, not a theorem that such entrances exist at all odd widths.
The width-35 interval has 24 terminal-one visits over its 48 sweeps.
At width 15, phase 84, a packet suffix is present but contact occurs at
time two, before its seven-sweep return. Mere suffix recognition does
not certify applicability.

The [reproducible audit](canonical_packet_guard_audit.py) scans complete
canonical orbits at every width 6 through 35. It finds 893 packet-section
suffixes and 230 valid complete returns. The other 663 receive incoming
contact too early. There are no candidates at widths not listed below.

| n | Canonical period | Packet candidates | Safe complete returns | Covered sweep positions |
| --- | --- | --- | --- | --- |
| 15 | 225 | 2 | 0 | 0 |
| 23 | 1875 | 25 | 0 | 0 |
| 25 | 3753 | 16 | 0 | 0 |
| 29 | 11279 | 87 | 30 | 210 |
| 31 | 115318 | 242 | 116 | 872 |
| 33 | 36536 | 85 | 11 | 92 |
| 35 | 201661 | 436 | 73 | 588 |

The covered positions are the union of all successful half-open intervals,
not a sum that double-counts overlaps. These particular intervals are
disjoint. Sixty-nine successful returns change the packet mass; 125 have
nonzero terminal counts. Each successful endpoint and full integer count,
and every rejected first-contact time, is checked against a separate
in-place source simulator and both isolated factor evolutions.

The [saved result](results/canonical-packet-coverage.json) charges 415,828
full canonical discovery sweeps and 13,170,484 discovery gates. Candidate
guards cost 3,625 prefix sweeps and 90,562 gates. Successful returns use
704 smaller suffix sweeps and 498 gates. Independent validation adds
3,625 full-state sweeps and 7,250 factor sweeps. Coordinate recognition
is not free: its implementation has an O(n^3) coordinate-work bound per
input, and the audit records the number of calls and the sum of n^3+n,
rather than claiming an operation-exact runtime comparison. The four
consecutive-return controls above are reconstructed and charged separately.
Exploratory scans preceding the fresh audit are disclosed separately too.

An exhaustive check of the local exclusion lemma covers 3,544 sector
states among 226,386 Catalan states at even widths through twelve. An
arbitrary-phase control shows why the stronger statement matters:
A_8^13 R_8=(1,1,1,3,0,2,0,0) has a five-cell wave suffix. Its isolated
next packet-section visit is four sweeps away, but incoming contact
occurs on the first sweep. Arbitrary packet phases can occur even though
complete quiet excursions are excluded.

Twelve proof and code sources are hashed in the result. Six new tests
and twelve dependency tests pass. Reproduce with:

```sh
python -m unittest test_canonical_packet_guard test_packet_return_counter test_inert_cut_clocks
python canonical_packet_guard_audit.py
```

All discovery and validation work must be counted; the scan is an
applicability experiment, not a proposed fast membership test.

The next construction would need to handle incoming interaction or find
a different canonical reduction. Expanding the same quiet-suffix
catalogue cannot remove the even-width exclusion or the literal guard
cost established above.
