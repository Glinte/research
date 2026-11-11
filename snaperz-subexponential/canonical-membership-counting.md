# Canonical membership can support counting without phase coordinates

**New counting identity.** Let O_n be the canonical root orbit, p=|O_n|,
and M the number of its states ending in one. For n>=2,

    epsilon = M mod 2,
    pulses = (1+(M mod 2)) p - n + 1.                    (1)

Width one has p=M=1 and pulses=1, with epsilon=0 by convention.
Thus two **static cardinalities** of the canonical membership set suffice
for the complete physical count. Neither phase ordering, a time-bounded
membership predicate, nor reconstruction of the midpoint is required.

This makes the user's membership direction a sufficient counting route
if its representation also supports efficient cardinality. A fast test
of one supplied state alone does not provide such an aggregation algorithm.
The subexponential constructor remains open.

The [invariant-score construction](invariant-score-counting.md) now
provides a fully quadratic synthesis route for supplied rational linear
feature families. Exact score invariance and root value one, together
with off-root clock residual J<1, make second-moment readouts one-sided
overestimates of the two counts by less than one. Flooring is exact.
The solver either obtains a rational certificate or excludes the full
family for these conditions in polynomial work in the total encoding.
Uniformly feasible subexponential feature families remain unknown.
The [local-score lower bound](local-score-obstruction.md) rules out
sublinear augmented-cell interaction order for additive scores; global
features and products of tests remain outside that exclusion.

The [robust score-and-clock theorem](robust-root-isolation.md) now permits
positive global errors without a loss threshold shrinking with C_n.
Nearly Boolean, nearly invariant scores can be certified canonical by
an approximate off-root clock equation. A cubic polynomial then recovers
both counts within 7/32. All losses and readouts are exactly countable
from supplied weighted automata; threshold-set enumeration is unnecessary.
For linear feature families, exact elimination removes every clock
coefficient from the nonlinear search. A uniformly feasible family with
q=o(n) score coefficients and subexponential total encoding would suffice
via a 2^O(q) poly(n,S) real-feasibility algorithm. The reduction and
rational verification are implemented; the general nonlinear solver and
the required uniform feature family remain missing.

The [algebraic synthesis theorem](algebraic-membership-synthesis.md)
now supplies an automatic constructor under a different representation
promise: a real weighted canonical indicator of dimension d can be
discovered and counted in exp(O(d^2 log(n+d))) poly(n) time. It compiles
exact all-state Booleanity and invariance equations, then minimizes the
accepted cardinality. An additional static clock potential certifies
root isolation without assuming that the minimum is canonical. Both
formulations still need an unproved small-model bound for a subexponential
guarantee. The implemented polynomial compiler and rational verifier do
not themselves implement the general real-algebraic feasibility solver.

The subsequent [single-potential construction](potential-only-counting.md)
eliminates the separate indicator: a normalized sweep difference of h is
canonical exactly when it is invariant. The certificate and counts use
only second moments and a fixed two-sweep correlation. For a supplied
rational linear feature family, global synthesis is an exact quadratic
minimization, and that solver is implemented. It returns certified counts
or a proof that the entire span fails. A uniformly cheap spanning feature
family remains unknown.

The [approximate-potential extension](approximate-potential-counting.md)
separates two sufficient targets. Global invariance loss E<1/C_n
certifies an exact threshold membership test, whereas
E<3/(C_n(C_n^2-1)) certifies both integer counts by rounding their
aggregated readouts. The rational verifier is implemented. A width-four
control passes the membership certificate while its raw period sum is
wrong; the counting test correctly rejects it.

The [amplified counter](amplified-potential-counting.md) now supplies an
aggregation route for a compact weighted score with a fixed certified
membership gap. Apply a degree-O(n) polynomial and compute its sums by
symmetric powers. A supplied d=o(n) potential with E<=c/C_n, fixed c<1,
and subexponential encoding size suffices. The implemented construction
does not enumerate threshold-accepted states. Its missing ingredient is
a uniformly cheap canonical model, not aggregation of a supplied model.

The [mass-sensitive constructor bounds](mass-bounded-filter-complexity.md)
now make static span w=o(n), or hierarchical boundary plus horizon
b+h=o(n), sufficient representation promises. The [finite span audit](window-hull-spans.md)
finds large minima even with erodibility and section promises; an
asymptotic representation theorem or obstruction is still missing.

The [sparse-scope extension](sparse-scope-filters.md) now gives the same
mass-sensitive cost with k equal to a supplied tree-bag size. It allows
distant cells and their prefix masses, provided the bags also cover the
physical coordinate path. Canonical representability with a uniformly
constructible k=o(n) layout is a broader sufficient target. Even all
augmented triples have an [infinite obstruction](sparse-triple-obstruction.md)
on the full domain; richer scopes and the erodible suspension remain open.
The [recombination certificates](scope-recombination.md) give finite
necessary bag-size bounds for every exact layout, with separate evidence
for the promised domain. Their forced connections are not a sufficient
representation recipe.

## 1. Proof of the terminal-section parity identity

The [root-anchored reflection](round46.md) is an explicitly defined
permutation K with

    K A = A^-1 K,       K(R_n)=R_n.

The [terminal-preservation identity](eroding-prefix-invariant.md#8-reflection-does-not-supply-a-second-core-invariant)
gives `K_(m+1)(y||1)=I_m K_m(y)||1`. Hence K takes the entire terminal-one
section bijectively to itself and preserves the terminal bit on C_n.
These statements hold at all widths and do not depend on an enumerated
canonical cycle or a conjecture that K is globally an involution.

On the root cycle, write b_t=(A^t R_n)_last. Root anchoring gives

    K(A^t R_n)=A^-t R_n,       b_t=b_(-t mod p).

Pair the phases t and -t. Their contribution to sum b_t is even unless
the phase is fixed. Phase zero is fixed and has b_0=0 for n>=2. For odd p
there are no other fixed phases, so M is even and epsilon=0. For even p
the only other fixed phase is p/2, whose bit is exactly epsilon. This
proves (1).

In particular the midpoint bit is an observable of the **unordered
canonical orbit**. The previous three-count marked-interval reduction
remains correct, but its time-restricted counting interface is stronger
than necessary for this problem.

## 2. What an exact membership representation must supply

Suppose chi_n(x) is one exactly for x in O_n and zero for every other
Catalan state. Then the sufficient queries are

    p = sum_(x in C_n) chi_n(x),
    epsilon = sum_(x in C_n, x_last=1) chi_n(x) mod 2.    (2)

A compact decision diagram or an acyclic finite-state recognizer can
support both sums by dynamic programming. For a representation allowing
arbitrary invalid words, its contract must either reject them or supply
an efficient Catalan-domain intersection. For non-deterministic or
weighted representations, the values must count states once, rather
than count potentially multiple accepting paths.

All construction, domain restriction, intermediate sizes, and integer
bit costs must be included in a complexity bound. Enumerating C_n and
calling a polynomial membership test on every word remains exponential.
Building the recognizer from an already enumerated orbit still pays for
that enumeration. An invariant superset containing R_n also fails the
contract: its counts can include other cycles.

For consecutive-window representations, the new
[automatic constructor](window-support-constructor.md) supplies a stronger
conditional result. Given n and a span w, it constructs the least invariant
window domain containing R_n in exp(O(w log n)) bit operations. If O_n
is window-representable at that span, minimality forces equality, and
the algorithm obtains both counts in (2). With the mass refinement, a span bound w=o(n)
would therefore settle the counting goal within this class without a
separate synthesis hypothesis. The required span bound remains unproved.
Absent that promise, its completed counts describe an invariant superset.

The [weak-filter extension](lax-filter-cascades.md) permits a noninvariant
window predicate checked at sweep times 0,...,h. Its automatic constructor
builds the least invariant domain of that form from the root, in
exp(O((h+2)w log(n+1))) bit operations. Hence a representation with
(h+1)w=o(n/log n) is another sufficient hypothesis, still unproved.
Supplied pair-value filters on the reduced section become exact after
one return at widths 34 and 40, but their pilot construction uses complete
canonical laps. Random filter chains require a uniform per-nonmember
rejection bound and efficient intersection counts; sampled error alone
does not provide either. Alternatively, a proved subexponential-size
sound superset already bounds the cost of literal canonical simulation.

The [survival obstruction](temporal-filter-survival.md) now rules out
span w<=3 for every temporal horizon at widths 16q: 34^q noncanonical
states pass all such tests forever. They fail the existing erodibility
and suspension filters, so the combined promise remains open. Joint
temporal words are stronger than separate allowed-value checks; a
four-value unary history distinguishes the base quiet cycle at width
sixteen.

The [joint-history constructor](joint-history-constructor.md) now supplies
that stronger counting interface for ordinary sweeps. It constructs the
least invariant space-time-window domain containing the root in
exp(O(w(h+1) log(n+1))) bit operations, including table synthesis. Thus a
joint patch-area theorem w(h+1)=o(n/log n) would suffice for both counts
in (2). At width eight it isolates the canonical 30 states where separate
time checks retain 300, but no uniform area bound is proved. The induced
section map's variable exchange step is not yet covered by this compiler.

The [section-transition obstruction](section-transition-rank.md) rules
out replacing that missing step with a subexponential universal exact
linear/read-once table in positional binary: every bit order and binary
tree needs an exponential interface for E and for F=P^31 A^435 E, even
with the duration supplied. The witnesses have no proved erodibility or
canonical-membership promise. Restricted-domain counting and direct
filter projections remain open, as does the ordinary-sweep static-span bound.

The [hierarchical alternative](hierarchical-mass-filters.md) supplies
exact counts and inverse-image projections for nested block-mass and
boundary-word tables. Its root-seeded closure has total bit cost
exp(O((b+1) log(n+1))), regardless of block lengths or tree depth.
Representability with b=o(n), using the mass refinement, would suffice for the two
canonical counts. Static adjacent-mass filters already have an
all-placement false positive at every width 16q; short-boundary aligned
trees force exponentially many foreign states after invariant closure.
The witnesses are nonerodible, so a countable restriction to that promise
or richer temporal features remains a possible escape.

The [temporal/cone follow-up](temporal-tree-filters.md) now supplies a
tree-history constructor at total cost exp(O((b+h+1) log(n+1))). It also
proves that any invariant joint-window domain at (w,h) is definable by
static windows of span min(n,w+2h). The least static domain is contained
in the least joint domain, so local representability with w+h=o(n)
already suffices via the static constructor. For supplied noninvariant
predicates the translation gives A^h D; a separate inverse-cone terminal
test preserves the original second count. Temporal tree representability
with b+h=o(n), and static span s=o(n), remain unproved.

The subsequent [threshold-tree pilot](countable-membership-learning.md)
implements one concrete polynomial counting interface: decision trees
on occupancies and prefix sums. It also verifies invariance by a streaming
input/output product calculation. Its first learned candidate fails
classification on held-out widths, including the saved hard pair. The
interface is available; an exact canonical predicate is still missing.

The subsequent [boundary-window theorem](boundary-window-obstruction.md)
rules out any exact canonical predicate using only the first 11 and
last n-14 occupancies, for every n>=23. More generally, a root-containing
invariant set recognized from prefix/suffix windows separated by at
least three cells contains at least C_(n-k) states, where k is the prefix
width. This obstructs explicit enumeration of that candidate domain for
k=o(n), independently of learning or model size. The theorem uses the
full Catalan domain. A separate width-50 canonical/noncanonical pair
agrees in its first 32 and last 15 cells while both states are erodible
and in the sixteen-zero suspension; those filters cannot resolve the
missing information there. Full ordered membership representations
remain the constructive target.

The [recursive-invariant obstruction](recursive-invariant-obstruction.md)
rules out a phase-free version of that target. Every state reaches a
leading one in at most n-1 sweeps, but the exact lower dynamics there is
E P, not A. Those two lower permutations jointly act transitively on
the full Catalan domain. Hence a nonconstant upper invariant cannot have
its leading-one values determined only by the complete ordinary child
orbit label. This holds even with unlimited exact base data. A separate
filtered width-50 collision gives the same warning for the 32+18 split.
Keeping relative phase, or using the correct induced-map type with a
proved counting rule, remains open.

The [shared-factor theorem](joint-factor-obstruction.md) qualifies the
phase-sensitive option further. A common autonomous representation of A
and E P that retains an exact root marker or return clock must be
injective on C_n. An explicit shared transition table is therefore
exponential. Even a canonical-membership-only common factor has uniform
fibres dividing both C_n and the canonical F-orbit size; the width-50
instance forces over 1.09e24 factor values at lower width 49. These are
state-cardinality bounds. They do not exclude a compact lossless
arithmetic representation, a return-specific factor, or a scheduled
interface with controlled conversion and aggregation costs.

The [potential extension](potential-factor-obstruction.md) reaches the
same exponential-table conclusion even when the root-visit count is
retained only as an integer cycle total, with arbitrary telescoping
potential corrections. It does not constrain the two static cardinality
queries in (2), which need no common autonomous rooted-counter factor.
Duration-only potential factors have an exact cycle-mean criterion, but
no all-width constructive compression is currently available.

An aggregate [prefix-flow relaxation](prefix-flow-obstruction.md) also
fails without nonlocal compatibility. Even with erodible witnesses,
stationary k-cell edge counts and a unit root count admit a return of
length n+p_(k+1)-(k+1). This undercounts for every sufficiently large n
at each fixed k, and for infinitely many widths with k=n-2. Thus these
local flow equations cannot replace an exact canonical predicate in (2).

Even stationarity of all distant coordinate pairs is insufficient: the
[pair-marginal certificate](pair-marginal-obstruction.md) gives false
occupation measures supported on O_n itself at every width 16q,16q+1,
or 16q+2. At widths 16q they preserve the exact terminal-one total while
undercounting p_n. This is a failure of relaxed occupation weights, not
of directly counting each member of an exactly represented set once.
The bounded certificate is fractional; it does not exclude Boolean
0/1 membership constraints or higher-order compatibility.

The [Boolean extension](boolean-pair-obstruction.md) separately shows
that pairwise stationarity also accepts genuine root-containing sets
with size p_n-178 at infinitely many widths. They use nonerodible states
outside O_n; at widths divisible by sixteen they still preserve the
exact terminal count. At width fourteen there is also an erodible
126-state false set, versus p_14=198, preserving the correct terminal
parity. Hence counting every accepted state once does not fix an
incorrect pair-balance characterization of membership. Direct counting
of an exact canonical predicate remains valid. Boolean pair-stationary
subsets restricted to O_n are not ruled out by these results.

## 3. Implemented consequences

[static_orbit_counts.py](static_orbit_counts.py) implements the exact
two-count reduction and a constant-storage scalar control. The control
counts M during its first root lap and therefore executes exactly p
sweeps, including for even p. The original scalar reference retains its
independent midpoint replay for verification. This saves half a lap on
even periods; it is a constant-factor improvement, not a subexponential
bound.

The existing [symbolic aggregate counter](aggregate.py) now counts its
completed canonical set and its terminal-one subset directly. It no
longer calls a powered midpoint. Its global-power constructor is still
the old expensive constructor; this change does not remove its known
scaling problem. The tests forbid midpoint access and check the entire
represented set as well as both cardinalities.

The endpoint-fibre and whole-run counters likewise use M or the sum of
positive run lengths. They retain no list of section times or positive
intervals. Their endpoint-relation constructor and number of visits are
unchanged; the simplification removes the extra midpoint bookkeeping.

## 4. A bounded exact recognizer for the certified suspension

The later [prefix recognizer](section-prefix-recognizer.md) improves pure
I_16 membership queries: the first seventeen occupancies determine both
membership and the next-section clock, using a fixed table and no
query-time sweeps. It also compiles to a fixed 1,143-state binary DFA.
The sweep-based normalizer described below remains an independent check
and constructs the actual section state; the prefix query does not
produce that endpoint or decide canonical membership.

For a certified removal r in {2,3,4,8,16}, put m=n-r and let
`F=P^d A^q E` be its proved return map. Its physical section decoder is

    D_r(a,z) = (a+r, 0^r, A_tail^(-(r-1)) z),

and the first-return duration is a+c, where c=d+q. Every reduced state
is Catalan, so 1<=a<=m. Consequently every cycle that meets this section
has all section gaps at most

    B=m+c.

The [normalizer](canonical_membership.py) tests physical times
0,...,B-1. A hit can be decoded in polynomial work. With no hit, the
state's entire cycle misses the section: otherwise the next section
would be at distance at most B-1. This is a complete test for the
invariant union I_r of cycles meeting the section. It does not require
erodibility, a supplied period, or any orbit table.

For r=16, B=n+450. The test costs O(n(n+450)) local gate work, with
O(n) retained coordinates. The known root-color test supplies an earlier
constant-size rejection inside the complete membership routine.

First-return towers are disjoint, so the exact union size is

    |I_r| = sum_(v in C_m) (v_0+c)
          = C_(m+1)+(c-1) C_m.                            (3)

Here `sum v_0=C_(m+1)-C_m` is the existing Catalan tower identity.
For r=16, the ratio |I_16|/C_n tends to 469/4^16, about 1.09e-7.
This is a strong uniform-domain rejection fraction, but I_16 still has
exponential size and contains many noncanonical cycles. It is not a
distributional claim about the actual queries generated by the counter.

On a successful normalization, canonical membership is exactly root
cycle membership under F on m cells. The table-free implementation
follows the query's reduced cycle until it reaches the reduced root or
returns to its starting state. In the latter case it certifies rejection.
A return-budget exhaustion is explicitly **undecided**. The first-return
property prevents an unobserved root encounter inside an excursion.
All ordinary, tail, and injection sweeps in this remaining search are
charged. No subexponential bound is proved for it.

## 5. Fast repeated queries with explicit preprocessing

The optional root index stores just the distinct reduced section states
on the root F cycle. Normalizing a new physical input and doing a set
lookup then decides membership exactly. It stores M_r reduced states,
instead of p physical states, where

    (c+1) M_r <= p <= (m+c) M_r.

Its constructor still traverses that entire reduced root cycle. For
m>=3 the existing work identity gives exactly p-1 lower-dimensional
ordinary/tail/injection sweeps. Thus a fast query after construction is
not a cold subexponential membership algorithm. The API separates the
constructed index from queries and never returns a partial index as a
completed membership test.

This smaller exact index is useful for bounded experiments and labeling
candidate membership rules. The next substantive target is to construct
an equally exact, countable membership description without paying for
the root cycle first. The parity identity (1) makes such a description
sufficient for both period and pulse count.

## 6. Reproducible membership and counting audit

The [audit](results/canonical-membership-counting.json) checks every one
of the 82499 Catalan states at widths 1..11 against independently
enumerated root sets. Both the cold membership procedure and the
completed indexes agree on every input. It separately checks the
suspension cardinalities in (3). The cold queries use 4510526 gates;
indexed queries, which do not apply the early color rejection, use
24808919 gates. Index construction is recorded separately for each
width. These are full finite-domain tests, not asymptotic bounds.

At width 50, the index has these costs:

| Quantity | Measured value |
|---|---:|
| Canonical physical states | 439822 |
| Stored reduced section states | 936 |
| Stored state coordinates | 31824 |
| Coordinates in a full physical orbit list | 21991100 |
| Construction lower-dimensional sweeps | 439821 |
| Construction gates | 14485077 |

Coordinate counts exclude container and integer overhead. Construction
takes 0.574 seconds in this single run. The eight larger query labels
are generated afresh by an independent complete physical lap, costing
439822 sweeps and 21551278 gates; they are not guessed from the filter.

The saved canonical target reaches the root after 155 reduced returns,
with a total physical distance certificate of 73135. Its same-histogram,
same-first-thirty-cell erodible lookalike is rejected by the constructed
index. Both normalize to the section after 295 physical sweeps, so this
pair survives the polynomial suspension filter. The lookalike's cold
query remains undecided after the 1024-return budget. Indexed queries
take 14935 gates each, with all preprocessing shown above.

Three other erodible, root-colored nonmembers, `R_4||1^46`, `R_4||R_46`,
and `R_16||R_34`, are rejected by the new suspension test in 499 physical
sweeps each. The erodible `R_25||R_25` survives that test and the cold
return budget; its completed-index query rejects it. These controls
separate genuine new rejections from inputs already rejected by the
known colors and from unresolved cold searches.

The static-count audit completes 38 widths: 1..36, 40, and 50. Every
period, midpoint bit, and pulse count agrees with the original scalar
counter's independent midpoint replay. At width 50,

    p=439822,  M=71672,  epsilon=0,  pulses=439773.

The new scalar control uses 439822 sweeps instead of 659733, with
single-run times 0.777 versus 1.196 seconds. The exact saving is 219911
sweeps; no asymptotic claim rests on the timings.

Reproduction:

```sh
python canonical_membership_audit.py results/canonical-membership-counting.json
python -m unittest test_canonical_membership test_static_orbit_counts test_event_fiber_counting
python -m pytest -q test_aggregate.py -W error
```

The symbolic tests use the repository's dd and pytest dependencies.
