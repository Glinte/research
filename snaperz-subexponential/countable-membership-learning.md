# Membership learning with exact counting and invariance checks

The static counting identity changes what a learned rule should deliver.
It need not predict a phase or reconstruct a trajectory. It must describe
the canonical set exactly and allow its size and terminal-one subset to
be counted cheaply.

This experiment implements a rule language with those aggregation
operations: decision trees comparing occupancies and prefix sums with
integer thresholds. Counting and sweep-invariance verification are
polynomial in the supplied tree size and width. The learned tree fails
both classification and exact verification. No subexponential membership
constructor or counter follows.

The latest [invariant-score solver](invariant-score-counting.md) removes
nonlinear coefficient learning for a useful interface. It requires exact
score invariance and root normalization, but permits non-Boolean values
and positive clock error J<1. Second moments then give exact counts by
flooring. Both score and clock coefficients in supplied rational linear
feature families are synthesized by exact quadratic minimization, with
full-domain re-verification. No orbit labels or general real-feasibility
solver are needed by this procedure.

For deterministic global automata, the
[uniform invariant compiler](uniform-dfa-invariants.md) now removes
final-state label learning as well. Given transition tables, it computes
every invariant readout on all Catalan widths, or on all sufficiently
large allowed widths with an exact exception cutoff. Root normalization
gives the smallest sound Boolean filter and the complete affine scalar
score family. The compiler admits singular transitions and does not
enumerate domain states or orbits. Use learning to propose the transition
structure, then certify its readout and fit the clock exactly. Finite
cascades require a joint model with its full product size charged;
empirical rejection rates cannot be multiplied without a dependence
argument. This sufficient invariant-filter architecture does not cover
all predicates that happen to accept the canonical cycle.

The [counter-collision result](sector-counter-collisions.md) identifies
information a learned readout cannot recover. For the known sector DFA,
the entire vector of transition counts coincides on one canonical state
and exponentially many foreign states at every even width n>=8. Thus
neither linear fitting nor an unrestricted nonlinear decoder of those
counts can identify the canonical cycle. Larger moduli and more parallel
additive counters preserve the same collision. A separate integer-lattice
proof shows that individually conserved additive counters are constant
throughout the sector domain, even with weights fitted at each width.
Learn state refinements that preserve order or affect future transitions,
and evaluate their additional information inside the known promise.
The color chi rejects this particular family, so the theorem does not
exclude models with that extra feature or the full filtered-domain task.

The [joint-promise extension](joint-counter-collisions.md) now supplies
2^floor(n/16) survivors with c=chi=eta=0 and S_0 at every even n>=16.
They share a canonical state's entire sector-DFA histogram, aligned-pair
histogram within pair-position parity classes, terminal bit, and root
flag. A learned nonlinear readout or randomized cascade using only these
data cannot distinguish the family. Canonical acceptance probability
1-delta forces expected retention of at least (1-delta)2^floor(n/16),
without any independence assumption. Exact prefix/suffix windows of
total length o(n) preserve an exponential bound. This obstructs survivor
enumeration, not symbolic correction or arbitrary compact membership.
The family mixes canonical and foreign states in checked examples;
at width 32 even the nonzero substitution word 01 is canonical. Use this
family as a structural counterexample for proposed feature sets, while
keeping unknown member labels unknown. Ordered state refinements and
countable rules for the canonical intersection remain learning targets.

The [section-prefix result](section-prefix-recognizer.md) supplies a
certified global feature for that pipeline: a fixed 1,143-state DFA
recognizes I_16, and seventeen occupancy values also determine its exact
next-section clock. The feature is derived from the universal prefix
response, without orbit labels. It rejects precisely the first-bit-one
half of the collision family at every even n>=18, proving those states
foreign. This closes the all-width membership and score/clock obstruction
for the original feature packet inside its core/color/sector promise.

The first-bit-zero half still has 2^(floor(n/16)-1) members and constant
clock 437, even after all known section tests. Its entire transition
histogram agrees in the product of the sector DFA and the I_16 DFA as
well: the latter absorbs after a common seventeen-cell prefix. Richer
features must recover additional ordered information, or a symbolic
correction must determine the canonical subset. Neither is supplied by
the fixed prefix recognizer alone.

The [local-score theorem](local-score-obstruction.md) rules out arbitrary
additive sums of sublinear-scope augmented-cell features for this and the
fully approximate robust certificate, even inside the erodible domain
with known root colors. Global feature structures are the useful next
learning target; their linear coefficients can be fitted exactly. A
uniform sector automaton supplies an orbit-free positive control at
width four, but is not canonical at every width. A uniformly feasible
family of subexponential total encoding remains missing.

The [uniform invertible-score result](uniform-invertible-score-obstruction.md)
further constrains shared feature architectures across widths. Fixed
invertible letter matrices with a fixed polynomial decoder cannot supply
nonconstant uniform invariants. For finite permutation automata, any
fixed real decoder with subexponential total invariance loss is forced
to be exactly invariant and width-only. Permit singular transitions that
merge states, or retain genuine width dependence in the learned model.
This does not exclude arbitrary weighted automata or invariance on a
separately promised domain.

For finite reversible architectures, the
[fixed-width extension](fixed-width-reversible-obstruction.md) also
covers independently fitted decoders and bounded changes to generators.
Any sound Boolean filter in this bounded class retains exponentially
many false positives, so a fixed cascade followed by survivor enumeration
cannot give a subexponential counter. Learning singular transitions,
growing architectures, or a symbolic method of counting and correcting
the survivors remains outside the obstruction.

The [balanced-block follow-up](balanced-block-filter-obstruction.md)
constructs foreign states indistinguishable from O_n. For reversible
deterministic automata with q=o(sqrt(n)) states it forces 4^(n-o(n))
false positives. A finite graph test also certifies many singular
architectures; adapting its guard and alphabet handles the existing
sector filter. These collisions defeat arbitrary final score readouts,
including readouts with a root marker, so fit additional features that
actually distinguish them or count and correct survivors symbolically.
Failure of this sufficient graph test is inconclusive, not evidence of
successful canonical recognition.

The [erodible block construction](erodible-block-filter-obstruction.md)
also defeats small reversible automata after the known core/color
prefilters: its even-width witnesses all have c=chi=eta=0 and match O_n's
automaton state. The combined erodible-sector promise remains separate;
the sector predicate rejects these witnesses, although finite exact
checks show that its erodible zero-color subset still contains foreign
states. Do not infer an asymptotic bound from those finite checks.

The later [joint-sector bound](joint-sector-filter-obstruction.md) does
prove an exponential *survivor* count inside the full promise for small
reversible automata. The [canonical-anchor extension](canonical-anchor-filter-obstruction.md)
also covers every filter with at most three states, including singular
ones, by a complete finite certificate and a proved width lift. Its
symbolic block compiler makes the sufficient test polynomial in block
width and model size for larger proposed filters. These are enumeration
barriers; exact membership with symbolic aggregation remains open.

The [root-family transfer](root-family-transfer.md) supplies exact
aggregate counts and a complete growth test for this explicit family
under any fixed DFA. It also supplies a useful negative control for
learning: a ten-state regular rule accepts both canonical anchors and
no foreign Catalan states, yet misses the rest of the canonical orbit.
Its accepted root-family count is one at every width. Anchor agreement
or high precision therefore cannot replace a no-false-negative guarantee
and the global certificate needed for exact counting.

The complementary [robust score-and-clock construction](robust-root-isolation.md)
gives a more useful learning target: fixed positive budgets on total
Booleanity, invariance, and off-root clock errors suffice for exact
canonical counting. The cubic score readout has error at most 7/32.
These losses can be evaluated exactly over the whole Catalan domain;
small training error or small average error does not meet the contract.

For linear score and clock features, the clock can be fitted exactly
and eliminated symbolically before searching score coefficients. The
remaining problem consists of four inequalities of degree at most four.
With q score coefficients and total encoding S, theoretical synthesis
costs 2^O(q) poly(n,S), independent of the number of clock coefficients
in the exponent. Exact elimination and rational re-verification are
implemented; general multivariate feasibility is not. The next target
is a uniformly constructed family with q=o(n), S=exp(o(n)), and a
feasible certificate. Passing controls still use orbit-derived score
features. A label-free calculation already excludes the known-color
score family with unary clocks at width four.

The subsequent [algebraic weighted-automaton route](algebraic-membership-synthesis.md)
offers exact full-domain losses without an enumerated positive training
orbit. It compiles Booleanity, sweep invariance, and root acceptance from
tensor moments, and an optional clock-potential equation excludes every
foreign accepted cycle. A model-size theorem would then give a uniform
real-algebraic synthesis bound. This is a different architecture from
the threshold-tree pilot below; no successful small canonical model is
claimed. Its exact equations are distinct from the proved positive
global error budgets in the robust extension above.

The [single-potential refinement](potential-only-counting.md) supplies an
implemented exact solver for rational linear feature families. Its
full-domain loss is a positive semidefinite quadratic, assembled from
second moments without orbit labels. Rational normal equations either
synthesize a certified clock potential or exclude the entire feature
span. Small unary and pair controls validate the method; the known pair
obstruction still applies to this exact objective. That obstruction
does not automatically exclude the approximate two-model certificate.

The [approximate-potential criterion](approximate-potential-counting.md)
now permits positive minimum loss: E<3/(C_n(C_n^2-1)) suffices for exact
count rounding, with a weaker E<1/C_n criterion for exact threshold
membership. These are certified full-domain error budgets with O(n)-bit
thresholds, not empirical training tolerances. The implemented rational
solver and verifier can accept a family containing no exact potential.
The successful examples still pay for orbit-derived features; a cheap
uniform family remains missing.

The [polynomial-amplification follow-up](amplified-potential-counting.md)
weakens the needed loss to E<=c/C_n for fixed c<1 when the learned
potential has o(n) states. Symmetric powers evaluate a degree-O(n)
sharpening polynomial in subexponential work. This supports a fixed
membership margin instead of the much tighter raw-sum accuracy. The
engine is implemented; constructing a uniformly small canonical model
with that certified margin remains open.

The subsequent [partition theorem](leaf-partition-obstruction.md) rules
out repairing the same tree by arbitrary relabeling: for n>=65 every
invariant or autonomous factor through its leaf ID is constant on C_n.
A separate width-50 same-leaf collision rules out relabeling even inside
the erodible suspension. This concerns the frozen partition, not the
entire rule language described below.

## 1. A countable rule language

A tree can test the width n, an occupancy from either end, or a prefix
surplus `S_k-k`, where `S_k=sum_(i<k) x_i`. A suffix deficit is the same
feature at the complementary prefix:

    k-sum(last k occupancies) = S_(n-k)-(n-k).

Out-of-range occupancy features are zero. Prefix/suffix lengths are
clamped at n, making their whole-word surplus/deficit zero. These
conventions give one finite rule a precise interpretation at every width.
The experiment's window is 32 positions from each end, covering every
coordinate at its sampled widths. This is no claim of sufficiency at
unbounded widths.

An accepting root-to-leaf path intersects the Catalan domain with bounds

    l_i <= x_i <= u_i,
    a_k <= S_k <= b_k.

For a fixed width, each width test is constant. The other tests tighten
one of these integer intervals. Distinct accepting paths are disjoint.

For one leaf, dynamic programming over `(position, prefix mass)` counts
its states. From mass s at position i, try every next occupancy v allowed
by the coordinate and new prefix bounds. The final mass is n. On the last
transition, also accumulate the choices v=1. Summing across accepted
leaves gives exactly

    |D|,       |D intersect {x_last=1}|.                  (1)

For L accepting leaves this takes O(L n^3) integer additions and
polynomial bookkeeping in the tree encoding. All path counts have O(n)
bits, since even unrestricted partial mass-n words have fewer than 4^n
prefixes of length at most n. Thus the bit cost is polynomial too.
No Catalan-state enumeration or trajectory is used in this count.

If a separately proved constructor supplies an exact canonical predicate
of subexponential size in subexponential work, (1) and the
[section-parity identity](canonical-membership-counting.md) supply the
full physical answer. This conditional implication does not construct
the predicate.

## 2. Exact sweep-invariance verification

For an input leaf B and output leaf C, count

    {x in B : A(x) in C}.

Read the input through the ordinary sweep as a streaming gate computation.
After reading a prefix, retain its input mass s and the current un-emitted
carrier c. The total mass already emitted is exactly s-c. Consequently
the state needs only `(position,s,c)`, rather than another independent
output-prefix sum.

When the next input b arrives, apply the exact gate to `(c,b)`. Check the
input coordinate/prefix constraints against B, and the emitted coordinate
and prefix against C. At the end check the last carrier. This counts the
desired intersection in O(n^4) integer additions per leaf pair.

Summing over the L^2 ordered accepting-leaf pairs gives

    J = |D intersect A^(-1)(D)|.

Since A is a permutation of the Catalan domain, `J=|D|` is equivalent to
`A(D)=D`. Thus invariance is decidable in O(L^2 n^4) additions, with
polynomial bit complexity. A configured transition cap yields
**undecided**, never an invariance conclusion.

This is a symbolic verifier of a supplied set. An invariant D containing
the root may contain other cycles, so invariance alone does not certify
canonical membership. This is the same root-isolation issue present in
the older invariant searches. The construction task remains essential.

## 3. Frozen supervised experiment

The [experiment](membership_tree_learning.py) fixes its choices before
training:

- Training widths 20--36; validation widths 37,38,40; held-out test widths
  39,41,42,43,44,50. Entire widths, hence entire cycles, stay in one split.
- 256 canonical and 256 noncanonical examples per width. Canonical
  examples are uniform reservoir samples from complete physical laps.
- Negatives start as concatenations of roots with first block at least
  17 cells. The root-append theorem proves erodibility. They lie directly
  on the sixteen-zero section. Comparing with the complete canonical
  section set rejects canonical seeds, then shifting within the proved
  excursion supplies negative physical phases. Every retained negative
  therefore survives the erodibility, root-color, and suspension filters.
- Trees use at most 8,32,128,512,2048 leaves, with equal weight per width
  and class. Selection minimizes mean balanced validation error, breaking
  ties by node count. No changes follow inspection of the test widths.

The negative distribution is deliberately constructive and biased; it is
not uniform over the difficult domain or all noncanonical cycles. Some
negative examples can share a cycle within one width. Width separation
prevents those cycles leaking across training, validation, and test sets.

The selected model has 128 leaves and 255 nodes. Its mean training error
is 20.09%, validation error 28.19%, and held-out balanced error 31.45%.
The larger candidates have worse validation errors, 35.03% and 39.65%.
This supplies no evidence that increasing the leaf cap alone will help.

| Held-out width | False negatives | False positives |
|---:|---:|---:|
| 39 | 30.47% | 28.13% |
| 41 | 29.69% | 38.28% |
| 42 | 4.69% | 45.70% |
| 43 | 29.69% | 39.84% |
| 44 | 45.31% | 30.08% |
| 50 | 18.75% | 36.72% |

The saved width-50 canonical state and erodible lookalike are both
independently checked against the newly collected canonical section set.
The model reverses their labels: it rejects the canonical state and
accepts the lookalike. These are errors inside the intended difficult
domain, so adding those existing filters does not repair them.

## 4. Exact aggregation exposes the candidate's scope

As a complete predicate on C_50, the raw tree accepts

    1298574302731945635622381046 states,

of which `285333089722700822010281183` end in one. The actual canonical
counts are 439822 and 71672. Its period count is wrong at all 26 widths.
These are exact dynamic-programming counts, not estimates from sampling.

This count does **not** intersect the tree with the erodible suspension.
The experiment trained only inside that promise. Therefore the huge raw
count rejects treating the tree alone as a complete canonical recognizer;
it does not measure the cardinality of a filtered candidate. The errors
in Section 3 already reject that filtered candidate on promised inputs.
An efficient counting procedure for the combined predicate is an
additional obligation, not something supplied by cheap point filters.

At each of the 26 widths, a saved valid sweep edge changes the tree's
output. This is an exact noninvariance witness. The separate whole-domain
leaf-pair verifier at width 20 hits its two-million-transition cap and
correctly reports undecided; we do not infer noninvariance from that cap.

As a positive control, a hand-written tree for the proved chi=0 invariant
has exact width-50 counts

    |D| = 903535939906125234488584272,
    |D intersect {last=1}| = 232934219513742506137280370.

Its size matches `C_49+3 C_48`. The count takes 99374 DP transitions, and
the uncapped invariance verifier proves zero escaping states using
1518418 transitions. This checks a nontrivial invariant on an enormous
domain without enumerating it. The domain still includes many cycles.

## 5. Work, reproducibility, and next decision

The [saved audit](results/membership-tree-learning.json) contains the
selected exact tree, all split errors, counts, counterexamples, source
digests, and operation ledgers. Label construction traverses 4858678
physical root sweeps and 196470970 gates. Negative phase construction
adds 1577947 sweeps and 50135724 gates. There are 13312 labeled examples.
The exact raw-tree counts across 26 widths take 5063939 DP transitions.
Construction and verification are separate costs; none is presented as
an accelerated canonical counter.

The pure tests compare exact counts and escaping-state counts with
complete enumeration through width seven for 30 generated trees. They
also check the full Catalan count, terminal-one section size, the known
color formula, and honest budget exhaustion.

    python -m unittest test_countable_membership
    /tmp/snaperz-sequence-venv/bin/python membership_tree_learning.py results/membership-tree-learning.json

The environment uses the already installed NumPy and scikit-learn;
versions are recorded in the audit. Timings are single-run diagnostics.

The useful new component is the exact aggregation/verifier for proposed
membership rules. This supervised feature language supplies no successful
rule to promote. Further learning should test a new arithmetic or
recursive structural hypothesis, with root isolation and construction
cost proved separately. More width samples or a larger tree alone would
repeat a failed experiment. The original subexponential counting goal
remains open.
