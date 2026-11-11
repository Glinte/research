# Weak filters, shared false positives, and short-time intersections

The user's proposed relaxation is useful: a feature need not be conserved.
It need only take values in a restricted allowed set on the canonical
orbit. Several such tests, including tests after short pieces of dynamics,
can jointly recognize a much smaller set than any individual test.

There are two concrete advances here. First, an exact constructor builds
the least invariant domain expressible by consecutive-window filters
checked at times 0 through h, starting from the root alone. Its bit cost
is exp(O((h+2)w log(n+1))) for window span w. Second, a finite pilot on the
sixteen-zero section finds that pair-value filters followed by one section
return exactly isolate the canonical section at physical widths 34 and 40.
Those pilot tables were constructed from complete canonical laps: they
do not supply a fast constructor or an asymptotic counting algorithm.

The general subexponential counting problem remains open. The results
below separate soundness, rejection coverage, and counting cost.

The later [power-filter trade-off](relaxed-power-filter-tradeoff.md)
addresses a different interface: sound outer approximations to a full
sweep-power relation, followed by candidate-output enumeration. On an
exponential family passing erodibility and the known section filters,
the final real spatial dimension D and average survivor count B obey
D B>=2^r. A corresponding any-field bound has the same exponential
consequence. This includes randomized filters and is sharp for balanced
hashes. It does not apply to arbitrary canonical-set filters, symbolic
survivor counting, or a verifier that stops before listing all candidates.

There is now an [infinite shared-blind-spot theorem](sparse-triple-obstruction.md)
for all static triple tests of occupancies together with prefix masses,
at every width 16q. It allows arbitrary distant positions and nonlinear
triple predicates. The witnesses are nonerodible and fail I_16 above width
sixteen; the theorem does not exclude filters restricted to that promise.
This strengthens the earlier pair obstruction using a different quiet
cycle and an explicit certificate for all 816 residue triples. Every
filter in this class has rejection probability zero on the same witness.

The [sparse-scope constructor](sparse-scope-filters.md) supplies an exact
counting and image-projection interface for richer distant-coordinate
filters. Its total root-seeded cost depends on tree-bag size k in the
graph containing the scopes and the physical path, rather than spatial
span: poly(n,M,L) exp(O(k log(1+n/k))). Canonical representations with
uniformly constructible k=o(n) layouts would suffice, but are unproved.
The new finite diagnostics distinguish long-range blind spots from high
coordinate arity; an individual hard negative can need only a few
distant coordinates even when nearly full-length windows fail.
The [recombination audit](scope-recombination.md) supplies a complementary
test: missing splices force connections in every exact scope graph.
Its finite bag-size lower bounds survive the erodible suspension at
several widths. The forced graph alone does not supply sufficient scopes.

The subsequent [survival theorem](temporal-filter-survival.md) proves
that span at most three cannot isolate O_(16q) for any temporal horizon:
34^q noncanonical states pass all those tests forever. That family is
nonerodible and outside the sixteen-zero suspension. The same follow-up
gives an exact escape-horizon criterion, finite erodible examples, and a
joint temporal pattern that escapes the separate-time filter limitation.
The [joint-history constructor](joint-history-constructor.md) now turns
that richer feature class into an exact synthesis and counting mechanism
for ordinary sweeps, with cost exp(O(w(h+1) log(n+1))). A sufficiently
small canonical patch-area bound remains unproved.

## 1. Allowed values instead of conserved values

Write O for the canonical orbit in C_n. A conventional invariant obeys
g(Ax)=g(x). A sound weak filter needs only

    g(O) subset S,                 f(x) = [g(x) in S].              (1)

The feature g may change on every sweep. Its canonical diversity |g(O)|
can be greater than one while still much smaller than |O|. No canonical
state is rejected, but noncanonical states may pass. Intersecting sound
filters preserves soundness.

For example, take g_ij(x)=(x_i,x_j), and let S_ij be its values on O.
These individual pairs need not be conserved. Their conjunction imposes
compatibility constraints on the full word. This differs from the earlier
pair-stationarity relaxation: matching aggregate pair counts is not the
same condition as every state satisfying every allowed-pair constraint.

Learning can propose g, S, and a useful order of tests. A finite training
set does not establish (1) for an unobserved canonical orbit. The tables
in the pilot below use *complete* positive sets, so their finite-width
soundness is exact; their construction cost is explicitly charged.

## 2. Exact amplification law and its missing hypothesis

Suppose f_1,...,f_K are sound, and let r_x be the number rejecting a
particular nonmember x. Select k filters independently and uniformly,
with replacement. Then

    Pr[x survives] = (1-r_x/K)^k.                                (2)

For a finite negative population X, the expected number of survivors is

    sum_(x in X) (1-r_x/K)^k.                                    (3)

Without replacement, replace each probability by
binom(K-r_x,k)/binom(K,k). These formulas are exact even when the filters'
acceptance sets overlap arbitrarily. Independent random selections do
not make different states equally easy to reject.

In particular, raising the *average* one-filter false-positive rate to
the kth power is generally wrong. Convexity gives

    average_x rho_x^k >= (average_x rho_x)^k.

If nine points fail every filter and a tenth passes every filter, the
one-filter false-positive rate is 1/10, but every nonempty chain still
leaves that one point. The common blind spot has r_x=0. Repeating an
already invariant filter at different times likewise adds no information.

There is a valid global guarantee if a **uniform pointwise** rejection
bound r_x/K >= alpha > 0 holds for every x outside O. Since |C_n|<4^n,

    Pr[any false survivor] < 4^n (1-alpha)^k.

For 0<alpha<1, taking

    k >= (n log 4 + log(1/delta)) / [-log(1-alpha)]                (4)

makes the final intersection exactly O with probability at least 1-delta.
At alpha=1, one filter suffices. This would support a randomized algorithm
whose *numerical output is exact with high probability*, provided filter
construction and joint set counting are also efficient. An average test
error, or zero errors on a sampled pool, does not establish alpha.

For a particular ordered chain, measure each rejection rate on the actual
survivors of previous tests. The implementation records these conditional
rates, exact coverage histograms, and the incorrect marginal-product
prediction separately.

## 3. Raw random-hash whitelists have an orbit-size storage barrier

Here is an unconditional limitation for one natural randomized interface.
Let m distinct positive keys be independently and uniformly hashed into q
buckets. Also hash a fixed nonmember with a different key independently
and uniformly. Any sound whitelist must contain every occupied positive
bucket. The smallest such whitelist has false-positive probability

    rho = 1-(1-1/q)^m,

and rejection probability r=(1-1/q)^m. Its expected number of entries is

    E W = q[1-(1-1/q)^m]
        = sum_(j=0)^(m-1) (1-1/q)^j
        >= m(1-1/q)^m = m r.                                   (5)

For any fixed finite chain of such whitelists, the union bound gives

    Pr[the nonmember is rejected by the chain]
       <= sum_i r_i <= (sum_i E W_i)/m.                         (6)

Extra whitelist entries only weaken rejection. The bound does not need
independence *between* filters; each hash must have the stipulated
independent uniform outputs on the m+1 keys. Bucket counts and the chain
are fixed in advance. The bound concerns an explicit bucket-entry
representation, not every possible encoding of those sets.

Consequently a false-positive rate at most rho_total requires expected
total whitelist entries at least m(1-rho_total). For hashes of complete
states, m=p_n: a constant rejection probability cannot use o(p_n) total
entries in this interface. This is not an exponential lower bound on p_n,
nor an impossibility theorem for general randomized counting.

Hashing a structured feature changes the situation: m=|g(O)| may be much
smaller than p_n. Equation (5) then scales with that diversity. However,
if g(x) already lies in g(O), hashing g cannot reject x at all. The useful
research task is to find low-diversity features with complementary
coverage; random hashing alone does not supply the separating information.

## 4. A finite pilot on the reduced section

Let Q_n be the canonical orbit of F=P^31 A^435 E in C_(n-16), obtained
from the proved sixteen-zero section. Its step clock is y_0+466, so

    p_n = sum_(y in Q_n) (y_0+466).                              (7)

The pilot supplies every member of Q_n, constructs all unary and all
pair-value allowed sets, and tests their conjunction. Full negative
enumeration is used through residual width twelve. Additional erodible
negatives come from all root compositions at those small widths, or
2,048 distinct seeded root compositions at larger widths. After the tail
conjugacy, their decoded physical section states are still concatenations
of roots, hence erodible. Canonical members are removed using the complete
positive set. This is a biased negative distribution, not a uniform
sample of all nonmembers.

| Physical n | Size of Q_n | Full-domain unary false positives | Full-domain pair false positives |
|---:|---:|---:|---:|
| 20 | 1 | 0 | 0 |
| 24 | 2 | 0 | 0 |
| 25 | 8 | 581 | 0 |
| 26 | 10 | 454 | 0 |
| 28 | 16 | 935 | 0 |

This is a useful contrast with the earlier low-degree invariant search
on the same induced map: a useful conjunction can exist even when the
individual features are not conserved. It is not evidence that arbitrary
pair constraints have an efficient uniform counting algorithm.

The adversarial search enumerates words satisfying *every* supplied pair
constraint, enforcing Catalan prefixes and total mass during the search.

| n | Size of Q_n | Pair-filter survivors | After checking short return times |
|---:|---:|---:|---|
| 32 | 14 | exactly 14 | already exact |
| 34 | 19 | exactly 27 | all 8 false positives fail after one F step |
| 40 | 46 | exactly 86 | all 40 false positives fail after one F step |
| 50 | 936 | at least 23,007 false positives found | first 32 challenges fail after one or two F steps |

The width-50 search stops at its cap of 200,001 visited nodes; its 23,007
accepted states are all noncanonical. It does not count the whole hull.
Yet the same pair filters reject all 2,048 sampled erodible negatives.
That discrepancy is why the targeted search is necessary. A physically
erodible pair-filter false positive is independently verified at each of
widths 34, 40, and 50; the issue is not confined to easy nonerodible states.

At widths 34 and 40, these exhaustive hull checks prove the finite
identities Q_n=B intersect F^-1 B, where B is the supplied pair hull.
At width 50 there is no corresponding exhaustive identity or uniform
two-step exit bound. All canonical section states survive every time
check because F permutes Q_n.

### A shared blind spot for every sound consecutive-triple filter

At physical width 50, consider

    x = 1^32 || (3,0,0) || 1^15.

This is erodible and belongs to the sixteen-zero suspension, but is not
canonical. For each of the 48 consecutive triple positions, its triple
appears at that position on the canonical orbit. The saved artifact gives
one root phase for every match, all at most 564. Thus **every individually
sound filter depending only on one consecutive triple accepts x**.
Any chain drawn from this family has a permanent shared false positive,
even if combined with erodibility and suspension membership. Arbitrary
joint predicates on several triples and tests after dynamics are outside
this finite obstruction. No all-width triple obstruction is asserted.

## 5. Automatic construction for short-time window chains

This construction addresses the orbit-training cost for a different,
controlled representation class. For consecutive windows of span w, let
T=(T_0,...,T_(n-w)) be allowed tuple sets and define

    B(T) = {x in C_n: x[i:i+w] in T_i for every i},
    D_h(T) = intersection_(t=0)^h A^-t B(T).                    (8)

The base set B(T) need not be invariant. Define alpha(X) to be its
positionwise window projections. Given only n,w,h, initialize

    T = alpha({R_n, A R_n, ..., A^h R_n}).

Then repeatedly compute D_h(T) and update

    T <- T union alpha(A^(h+1) D_h(T)).                          (9)

**Theorem.** Iteration (9) terminates and returns the least invariant set
of the form (8) containing R_n. It equals O_n if and only if O_n admits
such a representation.

**Proof.** Tables only grow, as do their represented domains. At a fixed
point, if x passes the tests at times 0,...,h, then Ax passes at times
0,...,h-1; the added projection makes its time-h test pass too. Hence
A D_h(T) is contained in D_h(T). Because A is a permutation of a finite
domain, the inclusion is equality. The seed ensures that the root stays
in D_h(T), so the completed domain contains O_n.

Now let E=D_h(T*) be any invariant represented set containing the root.
Its tables contain every seed tuple. If T is contained in T*, then
D_h(T) is contained in E, and invariance gives A^(h+1)D_h(T) contained in
E. Every projected tuple in the update therefore belongs to T*. Induction
keeps T contained in T* throughout. The completed domain is contained in
every such E, proving minimality and the exactness equivalence. There
are at most (n-w+1)(n+1)^w possible table entries, so finitely many strict
updates are possible. QED.

For fixed w, increasing h cannot enlarge this *least invariant* domain:
an invariant E=D_h(T) also equals D_(h+1)(T), so the larger-h representation
class includes every invariant set in the smaller-h class. For arbitrary
fixed T the nesting D_(h+1)(T) subset D_h(T) is immediate as well.

### Exact projection and counting cost

A sweep is a streaming transducer with one carrier. With carrier c and
next input v it emits 0 and carries v if c=0; emits v+1 and carries 0 if
c=1; otherwise it emits c-1 and carries v+1. Flush the last carrier after
the final input. Compose h+1 such transducers.

The dynamic-programming state stores input mass, h+1 carriers, and the
last w-1 values of each of h+2 layers. Thus it has at most (h+2)w integer
coordinates, plus a terminal-input flag. Layer positions are fixed by
the read/flush schedule. The first h+1 layers check T; the final layer
provides the projected tuples in (9). Input mass enforces the Catalan
prefix inequalities and total mass. Every input word defines a unique
path, so path multiplicities count states without duplication.

Backward coaccessibility is essential: a partial path may emit a tuple
and later fail a constraint, including during the final carrier flushes.
Only edges that reach a successful final state contribute projections.
The terminal-input flag similarly retains the exact count of accepted
states ending in one after all late checks.

There are n+h+1 read/flush stages and at most
exp(O((h+2)w log(n+1))) states and edges, including polynomial factors in
n,h,w. Counts use O(n) bits. Multiplying by the number of possible strict
table updates preserves the bound

    exp(O((h+2)w log(n+1))) bit operations and working space.     (10)

The h literal seed sweeps are included. At h=0 this recovers the previous
static window constructor. At large w or h the bound can be exponential
or worse; the construction is not asserted to avoid enumeration in every
parameter regime.

Therefore an all-width representation theorem with

    (h+1)w = o(n/log n)                                         (11)

would give the required subexponential counter, including synthesis and
both cardinality queries. The missing step is (11), not an assumed cheap
training orbit. Completion alone does not establish canonical exactness.

An independent upper bound U>=p_n can reject a parameter hypothesis
early: if an intermediate domain has size greater than U, O_n cannot be
representable at those parameters. Intermediate domains need not contain
the entire canonical orbit, but the minimality induction places them
inside *every* invariant represented set containing the root. Capped
calculations without such a violation remain inconclusive.

### Audited constructor outcomes

| n | w | h | Completed domain size | True period |
|---:|---:|---:|---:|---:|
| 8 | 2 | 0 | 1,430 | 30 |
| 8 | 2 | 1 | 300 | 30 |
| 12 | 4 | 0 | 36,244 | 34 |
| 12 | 4 | 4 | 1,292 | 34 |
| 16 | 2 | 0 | 35,357,670 | 466 |
| 16 | 2 | 1 | 5,646,040 | 466 |

Time checks can strictly improve the automatically constructed domain,
but these larger examples still include many unrelated states. The
width-eight and width-sixteen w=2,h=1 counts match the known root-color
domain size; they are not evidence of a new invariant beyond those colors.
There are 54 complete small controls, of which 20 equal the canonical
orbit, with only 162 separately charged reference root sweeps.

Without reference orbit traversal, the certified suspension bound rejects
(n,w,h)=(17,6,1) and (20,6,1): their forced domains reach 564>467 and
8,259>6,552 respectively. The (16,3,2) run hits its million-edge cap and
provides no representation conclusion.

## 6. What to work on next

The best concrete target is a low-diversity, noninvariant feature family
whose false positives leave its allowed set after a provably short time.
Whole unrelated cycles inside the base set are an immediate obstruction;
long excursions inside it determine the needed horizon. Test both using
adversarial survivors rather than only random negatives.

For ML, train or search for complementary allowed-value features on the
actual section map, and score them on the survivors of existing filters.
Penalize canonical diversity, description size, query cost, and the cost
of counting their joint intersection. Convert promising patterns into a
uniform formula or use a proved constructor such as (9). A learned
table extracted from a complete orbit is discovery evidence only.

There are two sufficient counting outcomes. One is exact recognition
with efficient symbolic set counts, yielding p and terminal parity.
The other is merely a **provably subexponential-size sound superset**:
if O_n subset D_n and |D_n|=exp(o(n)), literal root simulation already
terminates within that bound. For the reduced section, (7) gives
p_n <= (n+450)|Q_n|, so a subexponential-size sound superset of Q_n also
suffices. It need not eliminate every false positive. A uniform cardinality
proof alone can establish this simulation bound without constructing D_n.

Absent either outcome, many successful rejection tests do not yet give a
counting algorithm. Sound superset counts individually upper-bound p and
the terminal-one total, but taking parity and converting them to a pulse
count does not preserve a one-sided numerical guarantee.

## Reproduction and scope

The implementations are [lax_filter_cascade.py](lax_filter_cascade.py) and
[temporal_window_filters.py](temporal_window_filters.py). Run:

```sh
python -m unittest test_lax_filter_cascade test_temporal_window_filters test_window_support_closure
python lax_filter_audit.py results/lax-filter-cascade.json
python temporal_filter_audit.py results/temporal-filter-closure.json
```

The saved [cascade audit](results/lax-filter-cascade.json) includes exact
coverage histograms, random-chain expectations, conditional cascades,
adversarial witnesses, erasure work, full-lap construction costs, and the
48 triple-match phases. The [constructor audit](results/temporal-filter-closure.json)
separates orbit-free construction from literal reference checks. Both
record source hashes. The small tests compare projections and counts
against full enumeration, check random-chain formulas against every toy
chain, and verify the whitelist formula against every small hash assignment.

These are elementary proofs and reproducible finite computations. No
complexity hypothesis, period-growth assumption, learned error estimate,
or external result is used to claim a general lower or upper time bound.
