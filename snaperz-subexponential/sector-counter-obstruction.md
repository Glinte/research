# Additive counters cannot refine the sector invariant

The known sector filter is a useful singular finite-state invariant.
A natural next model attaches counters to its transitions, learns their
increments, and uses conserved counter values to refine the filter.
For this particular base automaton, the entire additive search fails.

**Theorem (finite integer certificate).** Fix any even width n>=8. Run
the established 22-state deterministic sector automaton on W(x). Assign
an arbitrary element w_(s,b) of an abelian group G to each transition
from state s on bit b, and add these increments along the run. Allow
arbitrary initial and final-state offsets. If the resulting statistic
is sweep-invariant on S_0 union S_1 at width n, it is constant there.

The weights, group, and offsets may be chosen separately for each n.
The group can be the reals, the integers, any modular counter, or a
product of arbitrarily many such groups. The result does not require
one shared readout across widths or a bounded counter modulus.

Consequently any collection of individually conserved counters of this
form gives no additional invariant information inside the sector domain.
A scalar score of this form, invariant there and normalized to one on
the root, fails the exact score-and-clock certificate for every clock.
The result concerns additive readouts of this base automaton. It does
not cover nonlinear invariant decoders of counters that themselves
change, counters with feedback, different transition structures, or
additional erasure-core/prefix-color features.

The subsequent [commutative-counter collision theorem](sector-counter-collisions.md)
also excludes arbitrary nonlinear decoders of the full transition-count
vector, including counters that are not individually invariant. It uses
explicit canonical/foreign collisions rather than this lattice argument.
The theorem below gives the stronger classification of additive conserved
statistics themselves: they are constant everywhere in the sector domain.

## 1. The counter feature and a physical padding identity

Let C(x) in Z^44 count the traversals of all labeled transitions of the
sector DFA. Any additive statistic is a homomorphism applied to C(x),
plus a constant. A final-state offset gamma can be absorbed by replacing
each edge weight w_(s,b) with

    w_(s,b) + gamma(delta_b(s)) - gamma(s).

The extra terms telescope. This works over every abelian group.

Write D(x)=C(x)-C(Ax), O_k=1^k, and V_k=(2,0)^(k/2)=A O_k. In this
specific determinized automaton, every nonempty even-width S_0 word
finishes in state 3, and every S_1 word in state 14. The construction
from the two explicit sector recognizers establishes this identification.
The sweep exchanges S_0 and S_1; in particular (Ax)_last=0 for x in S_0.

For any x in S_0 of even width k and any t>=0,

    A(x || O_(2t)) = (Ax) || V_(2t).                 (1)

Indeed, run the internal gates of x. Its final output is zero, so the
boundary gate is inactive. The suffix then undergoes its own sweep.
Both before and after this operation, the automaton starts the suffix
from a state independent of x: respectively 3 and 14. Thus

    D(x || O_(2t)) - D(O_(k+2t))
      = D(x) - D(O_k).                             (2)

The potentially large suffix contributions cancel exactly as integer
vectors. This is a same-width comparison of two actual sweep edges.
It does not assume that x is canonical.

## 2. Ten integer directions from small physical states

For every S_0 state x of widths k=2,4,6,8, form

    h_x = D(x)-D(O_k).

There are 71 source vectors. The finite certificate gives ten independent
integer basis vectors for their lattice H, each with an explicit integer
linear combination of the physical sources. Every leading pivot is one,
and every source reduces to zero using integer operations. This is an
integer lattice equality, not merely equality of rational spans.

At any even n>=8, pad each source to width n in (2). Sweep invariance of
an additive statistic at that one width annihilates both terms on the
left. Hence its homomorphism annihilates every h_x and therefore H.
This is why the theorem allows the weights to vary with n. Small-width
invariance is never assumed for the weights used at the larger width.

## 3. All sector deviations lie in that same lattice

Two finite grammar certificates prove, at every positive even width,

    C(x)-C(O_n) in H       for x in S_0,
    C(x)-C(V_n) in H       for x in S_1.             (3)

Here is the general certificate mechanism. Run the sector automaton on
the input while a second copy reads the reference word. Each input zero
advances the O reference by `10`. For the V reference, every second zero
advances it by `1100`. A parity coordinate ensures that only even widths
are accepted. Each machine edge is weighted by its input transition
count minus the reference transitions' counts. The total weight of a
Dyck input is exactly the appropriate vector in (3).

Use the complete nonempty-Dyck endpoint grammar from the
[uniform invariant compiler](uniform-dfa-invariants.md). Choose a
productive base derivation for each summary X and let b_X be its integer
weight. For each productive rule P with parent X, define its defect

    d_P = (terminal weights of P) + sum_(children Y) b_Y - b_X.

For every accepted summary, collect its base weight and the defects of
all productions reachable through grammar dependencies. These finitely
many vectors generate exactly the integer span of the accepted weights.

To prove containment from right to left, expand a derivation recursively:
its weight is its root base plus the sum of its rule defects. Conversely,
a rule defect is the difference between two productive derivations with
the same endpoints. If its parent is reachable from an accepted summary,
place both derivations in the same productive accepting context. Their
terminal context weights cancel, so their difference is still d_P.
The accepted base weights themselves are actual accepted weights.

The checker reconstructs every productive rule and verifies closure of
the summary relation. It then reduces every required base and defect
modulo the independently certified physical lattice H. All remainders
are zero. No Catalan enumeration beyond the finite source construction
is needed to prove (3).

| Comparison | Machine states | Productive summaries | Productions | Active summaries | Checked generators | Distinct nonzero generators |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| S_0 versus O_n | 23 | 83 | 333 | 19 | 53 | 5 |
| S_1 versus V_n | 32 | 118 | 476 | 24 | 67 | 5 |

## 4. Collapse and the clock consequence

An invariant counter at width n>=8 annihilates H by (2). Equation (3)
therefore makes it constant on S_0 and separately constant on S_1.
The actual canonical step O_n -> V_n equates these two constants.
This proves the theorem over any abelian group, including composite
moduli and products of counters, without division in that group.

For the scalar-score consequence, the canonical root belongs to the
sector domain, so normalization forces the value one throughout it.
At every even n>=8 the sector state

    (1,3,0,2,0,0) || O_(n-6)

is foreign: its conserved prefix color eta is one, whereas the root has
eta=0. Its entire cycle stays in the sector domain. For any real clock h
on that foreign cycle F, telescoping and Cauchy-Schwarz give

    sum_(x in F) (h(Ax)-h(x)-1)^2 >= |F| >= 1.

Thus the required off-root clock residual J<1 is impossible, regardless
of the clock architecture. Outside the sector domain the score may have
arbitrary behavior; this single foreign cycle already suffices.

### A separate root marker does not repair the score

For even n>=10, the same conclusion holds after adding an arbitrary
multiple beta of the exact root indicator to the additive score.
Every source has width at most eight, so its padding to n has a nonempty
all-one suffix. Neither endpoint of the padded source edge is the root:
the input belongs to S_0, and its image in (1) has positive mass in both
the prefix and suffix. Neither O_n nor V_n is the root at these widths.
The marker is therefore zero on every edge used to derive H.

The additive part must still annihilate H, so it is constant on each
sector. The marker-free edge O_n -> V_n equates the two constants.
Full score invariance and root normalization give value one at O_n,
which lies on the root cycle. Thus the additive part is one everywhere
in the sector domain, including at the root. Root normalization then
forces beta=0. This excludes the additive counter score plus an
independent root marker for every clock at all even n>=10.

The same collapse leaves every sector state in a root-value filter based
on these individually conserved counters. For example the aligned-sector
root compositions U_j=(1,2j-1,0^(2j-2)) give 2^(n/2-1) distinct accepted
states at even width n. This survivor bound does not assert that all of
them are foreign. Additional filters can reject these states; the theorem
does not establish collapse after extra promises are imposed.

## 5. Certificate implementation

[sector_counter_obstruction.py](sector_counter_obstruction.py) builds and
checks the integer provenance, both grammar comparisons, and physical
sources. The basis constructor defers nonunit pivots and reports an
inconclusive result if they cannot be eliminated. It never divides by a
nonunit and then claims a modular result. The checker validates integer
combinations, source sweeps, complete grammar closure, and every lattice
membership separately from the construction procedure.

The source construction examines the 1,578 Catalan states of widths
2,4,6,8 and selects 71 aligned-sector states. Its 75 sweeps consist of one
for each source plus four reference sweeps. These are finite proof
inputs, not a constructor that traverses a requested canonical orbit.
No subexponential pulse counter follows from this obstruction.

The [saved audit](results/sector-counter-obstruction.json) retains the
complete physical lattice and grammar certificates, as well as an
independently checked sweep-output graph for the sector automaton. It
checks 3,544 literal sector deviations through width twelve and 284
padded physical comparisons. Of the latter, 213 occur above width eight
and also check that the root marker vanishes at every required endpoint.
Symbolic padding identities are replayed at widths 10^6 and 10^50 without
expanding those words. Seventeen conserved-color checks validate the
foreign-cycle witness family.

```sh
python sector_counter_audit.py
python -m unittest test_sector_counter_obstruction test_uniform_dfa_invariants test_root_family_transfer test_canonical_anchor_filters test_joint_sector_filters test_erodible_block_filters test_balanced_block_filters test_fixed_width_reversible test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 107 related tests pass. The tests include 5,041 further comparisons
with arbitrary aligned-sector tails, fixed-width integer annihilators,
composite modular counters, the separate-root-marker extension,
inconclusive nonunit basis construction, and forged certificates.
