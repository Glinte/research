# Seventeen cells recognize the sixteen-zero suspension and its clock

**Theorem.** On Catalan states of width n>=17, membership in the known
invariant suspension I_16, and the distance to its next section visit,
are determined by the first seventeen occupancies. A fixed finite table
and integer comparisons evaluate both without any physical sweep. The
table is obtained from the existing finite universal prefix certificate,
not from a canonical orbit at the queried width.

This gives a faster exact test for a known invariant, not a new canonical
membership criterion. I_16 contains other cycles. Its next-section clock
is bounded by n+449; this result does not evaluate the long canonical
period or its induced return orbit.

It also supplies a previously missing all-width foreign-state certificate
for the counter-collision family: all words whose first block bit is one
miss I_16. Thus the original unordered-summary interface has exponentially
many **false positives** even inside erodibility, both colors, and the
sector promise. Adding I_16 removes that half, but an exponential
indistinguishable survivor family remains in the strengthened promise.

## 1. A disjoint prefix description

Let U=(1,...,1) have sixteen cells, and let S be the section of states
starting with (H,0^16), H>=17. The suspension I_16 consists of all cycles
meeting S. Write

    P_t=A_16^t U,                       0<=t<=435.

These 436 distinct prefixes are balanced. Every positive-time P_t ends
in zero. The next isolated sweep ends in one and activates the boundary
against the first tail occupancy c>=1. Define F_j(c), 0<=j<=30, to be the
affine sixteen-cell response prefixes stored by
[certify_prefix_identity](sixteen_section.py), after 436+j full sweeps
from U followed by a nonempty Catalan tail. Throughout this response,
the first tail coordinate is zero. Every F_j has mass 16+c, with

    F_15(c)=(c+16,0^15),
    F_30(c)=(c+1,1^15).

The certificate proves these statements for every integer c>=1 and every
admissible tail. It also verifies all gate branches and the boundary
behavior, rather than extrapolating a finite set of c values.

For a Catalan x of width at least seventeen, exactly the following three
disjoint cases describe I_16:

| Case | First sixteen occupancies | Seventeenth occupancy |
| --- | --- | --- |
| Autonomous | P_t, 0<=t<=435 | unrestricted |
| Response | F_j(c), 0<=j<30, c>=1 | zero |
| Drain | (a,1^15), a>=2 | unrestricted |

In a response match, c is recovered as sum(x[:16])-16. The thirty affine
patterns are distinct for every positive c. They have positive surplus,
so cannot coincide with an autonomous prefix. None has drain shape.
F_30 belongs to the drain case and is intentionally omitted from the
response table.

## 2. Why the prefix criterion is exact

First, cycles meeting U followed by a Catalan tail are exactly I_16.
The universal response reaches S at time 451, because F_15(c) has the
required first sixteen entries and the next entry is zero. Conversely,
starting in S with head H, the first sixteen entries become U after
H-1 sweeps. During this initial expansion the head decreases by one per
sweep and the trailing ones transmit the outgoing unit. No information
from the remote tail changes those sixteen entries.

Every orbit segment between successive U-prefix visits has exactly the
three forms above: 436 autonomous states, thirty response states, and
c drain states with heads c+1,c,...,2. The established first-return
duration is 466+c. This proves that every I_16 state passes the test.

For the converse, each admitted prefix works with every Catalan
completion satisfying the stated seventeenth-coordinate condition.
For P_t||z, the tail z is Catalan and

    P_t||z = A^t(U||A_tail^(-t) z),

since the boundary stays inactive during the first t sweeps. Thus this
state lies on an orbit meeting the U-prefix section. For F_j(c)||0||z,
the remaining affine response is valid independently of z and reaches
(c+1,1^15)||0||z' after 30-j sweeps. Finally any drain prefix (a,1^15)
becomes U after a-1 sweeps, injecting one unit into the tail each time.
The resulting tail is Catalan because the full state is Catalan and its
prefix is balanced. All three admitted cases therefore belong to I_16.

This proof requires that the input is Catalan. Reading and validating a
complete input is a separate linear-time operation. On promised Catalan
inputs, the recognizer reads only seventeen cells and performs a fixed
number of operations on O(log n)-bit integers.

## 3. An exact next-section clock

Let d(x)=min{t>=0: A^t x belongs to S}; in particular d=0 on S itself.
For the three matching cases,

    autonomous P_t:      d=451-t,
    response F_j(c):     d=15-j,           0<=j<=15,
                         d=c+481-j,       16<=j<30,
    drain (a,1^15):      d=a+450.                         (1)

For the later response states, finish 30-j response sweeps, drain c
units to reach U, then take 451 more sweeps to S. The other formulas
follow from the same trajectory decomposition. The finite affine table
has no other section pattern, and autonomous/drain states cannot lie
in S. Thus these are first-hit times, not merely times of some visit.

Away from S, d(Ax)=d(x)-1. At S, the known first return has duration
x_0+450, so d(Ax)=x_0+449. This supplies an independent local check of
the clock. Rejection means that the entire cycle misses S; no clock is
reported outside I_16.

The prefix formula does not give the full state A^d(x). Computing a
section endpoint, or following the induced permutation to its root,
remains additional work.

## 4. A fixed automaton, sharp prefix length, and extension closure

Each response pattern has exactly one variable coordinate c+b, c>=1;
all other entries are fixed. It is therefore an ordinary threshold
condition on that coordinate. The 436 autonomous patterns, thirty
response patterns, and one drain pattern form a regular language in
the binary encoding 1^x_0 0 ... 1^x_(n-1) 0. Appending an unrestricted
seventeenth cell to the autonomous/drain patterns makes a common
seventeen-cell interface. A verified subset construction followed by
transition-congruence minimization gives a **1,143-state binary DFA**
from 13,421 raw states. Its table is independent of n. No minimal-size
claim on the restricted Catalan domain is made.

Seventeen cells are necessary for any prefix-only recognizer uniformly
over widths n>=18. The Catalan states

    u=(17,0^16,1^(n-17)),
    v=(17,0^15,1,0,1^(n-18))

agree on their first sixteen entries. The first lies in S. The second
matches the same response prefix F_15(1) but violates its required zero
at the next cell, so v is outside I_16.

For every Catalan x of width at least seventeen and every Catalan suffix
z, the first seventeen entries of x||z are unchanged. Consequently

    [x||z in I_16]=[x in I_16],
    d(x||z)=d(x) whenever x is in I_16.                  (2)

This proves balanced right-extension closure, including append-one
closure at these widths, without assuming erasure reaches the section
before deleting a terminal cell.

As a counting check, put m=n-16. Each autonomous prefix has C_m
completions. The response states F_j(c)||0||z correspond bijectively to
the Catalan words (c,z) of width m, so each of the thirty response patterns
has C_m completions after summing over c. The drain states (a,1^15)||z
correspond to Catalan words (a,z) of width m+1 with a>=2, giving
C_(m+1)-C_m completions. The disjoint union therefore recovers

    |I_16 at width n|=C_(m+1)+465 C_m.                  (3)

Deleting a terminal one preserves the first seventeen cells when n>=18,
and appending it is the inverse bijection. Hence the terminal-one subset
at width n>=18 has size |I_16 at width n-1|. At the boundary width n=17,
it has 436 states, exactly the autonomous patterns followed by one.

## 5. What this does to the counter-collision family

In the [joint-promise binary family](joint-counter-collisions.md), the
first block is either B_0 or B_1 and has mass sixteen. B_0=P_14. The
other block B_1 is absent from all 436 autonomous prefixes. Hence, for
every even n>=18 and every family word b,

    X_b in I_16  <=>  b_1=0.                             (4)

All accepted members have d=437. Membership in I_16 implies membership
in each smaller known suspension I_2,I_3,I_4,I_8: the sixteen-zero
section is contained in each smaller section. Thus imposing all these
section filters, erodibility, both colors, and the sector still leaves

    2^(floor(n/16)-1)

members with the same transition and pair histograms as the canonical
comparison. If exact prefix/suffix windows of lengths a,b are also
observed, fix the first block and all blocks touching either window.
The number of remaining free bits is

    f=max(0, floor((n-b)/16)-max(1,ceil(a/16))).          (5)

For a+b=o(n), this is still an exponential survivor bound. Arbitrary
nonlinear readouts and randomized cascades restricted to these data,
including all suspension flags and d, cannot distinguish this family.
Canonical acceptance at least 1-delta forces expected retention of at
least (1-delta)2^f. This counts survivors; it does not prove that the
retained words other than zero are all foreign. The canonical word 01
at width 32 remains a counterexample to that stronger claim.

Even recording every transition of the **product** of the sector DFA
and the new section DFA preserves this survivor collision. All retained
members share their first seventeen cells. After reading those cells,
the prefix DFA is in its absorbing accepting state. Product transitions
on the common prefix agree literally; their remaining counts are just
sector transitions tagged by that one fixed state. The complete sector
histograms already agree, so subtracting their common prefix histories
proves equality of the remaining product histograms. An arbitrary joint
readout of those counts still cannot separate the family.

The rejected half, with b_1=1, is uniformly foreign by (4). There are
2^(floor(n/16)-1) such words at every even n>=18. They retain the
canonical comparison's full sector-DFA transition histogram, aligned
pair histograms within each pair-position parity class, erasure core,
both colors, sector, terminal bit, and root marker.

**Corollary.** On the erodible, root-colored, sector-restricted domain,
no function of this feature packet can identify the canonical cycle at
any even n>=18. Neither the exact invariant-score/clock certificate nor
the robust approximate certificate can pass for such a score, regardless
of its clock. An invariant normalized score would equal one on a foreign
cycle, forcing clock loss at least one. The robust certificate would
imply exact threshold membership, contradicted by the equal-feature pair.
The score/readout and counter weights may depend on n.

This closes the former all-width foreign-collision gap for that feature
packet. It does not exclude the extra I_16 flag, its clock, or an exact
prefix window distinguishing B_0 from B_1 at the first block: those
observations remove this witness. The exponential survivor bound inside I_16 is the
separate conclusion above. Symbolic counting and correction remain open.

## 6. Implementation and verification

[section_prefix_recognizer.py](section_prefix_recognizer.py) supplies the
finite certificate, direct prefix membership/clock query, optional full
Catalan validation, binary DFA compiler, and section-filtered collision
family. The compiler records its minimization congruence and has an
explicit state cap. A failed cap yields no automaton or membership claim.
The original sweep-based normalizer remains available as an independent
verifier and to construct the actual section endpoint.

The [saved audit](results/section-prefix-recognizer.json) includes:

* Every state in every section tower at widths 17 through 22: 91,764
  states, 1,881,186 physical gate operations, and 3,945,900 DFA letters.
  All first-hit clocks agree with the literal tower positions.
* Independent binary Dyck dynamic programming through width 48, matching
  both the total and terminal-one formulas. It processes 4,776 dynamic
  states and 9,244 transitions, without enumerating Catalan states.
* 848 comparisons against the existing normalizer, including 244 positive
  queries, arbitrary balanced extensions, and sixteen-cell ambiguity
  controls. Their forward normalization and decode work costs 13,315,820
  gates; constructing the sampled positive trajectories costs another
  132,060 gates.
* All 1,006 binary-family members at even widths 18 through 110: exactly
  503 are rejected and certified foreign, and 503 pass with clock 437.
  These literal normalization/decode checks cost 43,701,588 gates. Every
  retained member also matches the complete sector-times-prefix-DFA
  transition histogram of its canonical comparison; the full Cartesian
  product has 25,146 states.

At n=10^6, the strengthened family has 2^62499 survivors after all known
section filters. Fixing 1,000 cells at each end leaves 2^62374. A symbolic
width-10^50 case and affine parameters as large as 10^100 require no
expanded physical state. The tests additionally reject forged proof and
automaton certificates and check invalid inputs and resource caps.

```sh
python section_prefix_audit.py
python -m unittest test_section_prefix_recognizer test_canonical_membership test_joint_counter_collisions test_sector_counter_collisions test_sector_counter_obstruction test_uniform_dfa_invariants test_root_family_transfer test_canonical_anchor_filters test_joint_sector_filters test_erodible_block_filters test_balanced_block_filters test_fixed_width_reversible test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 145 related tests pass, including fifteen focused recognizer tests.
The audit records hashes of fourteen source dependencies. Its finite
checks support the implementation; the all-width statement follows from
the prefix/tower proof and the verified affine certificate.
