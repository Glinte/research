# Ordinary powers with balanced-prefix erasure profiles

The endpoint of an ordinary power does not determine which deletions
occurred inside its interval. Retaining this extra information closes
the proper-prefix completion construction on erasure-code queries.
The additional output is polynomial in the state width and logarithmic
in the represented time. This is an exact query interface, not yet a
bound on how many queries its recursive evaluation requires.

## 1. Profile and composition

For each initially balanced prefix length k of a Catalan state x, include
k=0 and k=|x|. A profile for h ordinary sweeps contains the endpoint
A^h x, its terminal-one count at positive times 1,...,h, and the list
D_k of deletion times of G acting on x[:k], restricted to that interval.
The remaining marker length is m_k=k-|D_k|. The moving-prefix lemma
identifies G^h(x[:k]) with (A^h x)[:m_k]. Empty markers remain empty.

There are at most n+1 labels and n(n+1)/2 deletion-time coordinates.
Each time requires O(log(h+1)) bits. This output bound does not include
the work or storage used to construct a profile.

Profiles compose: concatenate D_k from the first interval with the
second interval's D_(m_k), shifted by the first duration. Endpoints
compose and terminal counts add. For one ordinary sweep with endpoint y,
the marker update is

    k -> k - 1[y[k-1]>0]       (k>0),
    0 -> 0.

The positivity test is essential: a balanced marker can lose its last
unit even when the full state has occupancy greater than one there.

## 2. Propagating profiles through a completion jump

Write x=u||z with a nonempty proper balanced prefix u of width k. Assume
u erodible, and let its code include the complete deletion lists of all
its initially balanced prefixes. Put H=H(u), and choose 0<h<=H.

The ordinary endpoint still follows the growing-suffix construction:
each deletion of u prepends one unit to the current closed suffix and
sweeps it; between deletions, the suffix undergoes ordinary powers.
For an initial full marker l>k, retain a suffix marker s=l-k. During an
idle interval its deletion events and remaining length are supplied by
the smaller suffix power profile. At an arrival, let

    w=A(1||z_current).

The driven suffix marker updates by

    s' = s+1-1[w[s]>0].                              (1)

An output deletion occurs exactly when w[s]>0. The retained part of u
loses one unit at this tick, while the suffix marker gains either one
or zero; therefore the full marker loses exactly that output unit.
This also covers s=0: an empty erasing suffix passes the new arrival
through immediately, even though its closed representation is nonempty.

For l<=k, the prefix code already gives D_l restricted to times <=h.
For l>k, propagate (1) and the idle profiles and collect their output
events. At h=H the retained u is empty. At h<H, let j be the number of
u deletions by h; the remaining u is the first k-j coordinates of A^h u,
obtained from one smaller power. Concatenating it with the closed suffix
gives the full ordinary endpoint. This constructs the entire profile.

Every requested code and nontrivial power has width strictly below |x|.
The final singleton arrival may be one full-width sweep. All output
events, not just their parity, are preserved.

## 3. Nonerodible prefixes give a different exact split

Call a nonempty balanced prefix shielded when its whole ordinary orbit
has terminal coordinate zero. Such a prefix never contacts its suffix,
so for v shielded and any Catalan z,

    A^h(v||z)=A^h(v)||A^h(z).

The power profile splits too. Initial markers of length at most |v|
use the left profile; larger markers keep all of v and use the right
profile for their remaining suffix. Full terminal counts come from
the right factor, which is nonempty when the shield is proper.

A finite erasure evaluator can certify either a complete code or a
shielded prefix of its input. If a nonempty erasing state repeats, no
deletion occurred around the loop, so it lies on a silent ordinary
cycle. If a smaller prefix query already supplies a shield, retain it.
In either case the same prefix length is shielded in the original
input: the set of full states with a shielded prefix of that length is
forward invariant under the ordinary permutation, hence also backward
invariant. The eroding trajectory remains a prefix of the ordinary one.

This witness is sufficient for the split. It need not identify the
largest nonerodible core. A finite cap must return an unfinished query,
never infer a shield from a long wait.

## 4. Repeating a discovered loop without replaying marker deaths

Suppose a paid ordinary computation returns to the same state after p
ticks and supplies its full profile. Its marker map m(k)<=k can be
iterated for any number q of copies. Whenever m(k)<k, at least one of
the at most k remaining units is deleted. Whenever m(k)=k, that marker
has no deletion events and all later copies leave it fixed. Thus each
initial label needs at most n decreasing applications and one fixed
application, independent of q. Event times are shifted arithmetically;
the terminal count is multiplied by q.

The loop profile must describe every balanced prefix at its own starting
state. Histories of only the original call's surviving markers are not
enough: some may already have vanished before the loop starts. Retaining
and composing the computed edge profiles supplies this missing data.
Loop discovery and that storage are paid costs.

## 5. Mutually recursive queries

An erasure-code query takes scalar steps at prime states. At a nonprime
state it asks for a proper prefix's code. A finite code permits a full
completion jump with the profile above. Restrict its endpoint to the
full marker's remaining length and append the recorded deletion times.
A shield witness instead certifies nonerodibility. Exact state repetition
also supplies a shield. Continue until the queue empties or a shield is
proved, caching only completed answers.

A power-profile query uses the same proper-prefix code. A finite code
allows a full jump or its required truncation; a shield gives the product
split. Prime states take scalar steps. Repeated ordinary states permit
the paid loop acceleration above. All recursive code and power calls
have smaller width; same-width loops advance a positive physical clock.

This removes literal code extraction as a required leaf operation.
It does not bound the number of jumps, the cache, or the cost of all
compositions. Those are the next experimental and complexity questions.

Without execution caps these mutually recursive queries terminate.
Induct on width for their proper subqueries. Power queries consume a
positive finite part of their remaining horizon. An erasure-code query
either empties, finds a shield, or visits the finite set of nonempty
erasing states at macro boundaries until one repeats. Thus the procedure
is a total exact evaluator, independently of the finite checks below.

## 6. A Catalan-monoid connection and the surviving core map

Let 0=k_0<...<k_b=n be the balanced-prefix lengths of x, and let an
ordinary loop at x have marker map m. Every one-step marker map preserves
order: k<l implies k-1[e_k]<=l-1[e_l]. Composition preserves this property.
The loop also satisfies m(k)<=k and maps the same balanced-prefix chain
into itself. After indexing that chain by 0,...,b, it is an element of
the classical Catalan monoid of order-preserving, order-decreasing maps.
This identifies the marker transformation; it does not identify the
ordinary sweep with a Catalan-monoid element or assert that all elements
of that monoid occur as Snaperz loop profiles.

The fixed points have an intrinsic meaning:

    m(k)=k  iff  x[:k] is shielded,

with k=0 included as the empty shield. No marker deletion over the loop
means that the prefix evolves independently, returns to itself, and has
terminal zero throughout. The converse follows from shielding.

After at most b iterations every marker is fixed. Order preservation
then gives the more explicit stabilization formula

    m^b(k) = max {c<=k : c is a shielded balanced-prefix length}.       (2)

Indeed the right side is a fixed lower bound for all iterates; a stabilized
iterate is itself fixed and cannot exceed that greatest fixed point.
Thus one paid loop profile determines the eventual erasure-core lengths
of all initially balanced prefixes. This gives an elementary explanation
for the absence of nontrivial cycles in the marker dynamics even when
the ordinary state dynamics has a long period.

The abstract monoid and its relation to Hecke--Kiselman monoids are
standard; see Ganyushkin and Mazorchuk,
[On Kiselman quotients of 0-Hecke monoids](https://arxiv.org/abs/1006.0316),
International Electronic Journal of Algebra 10 (2011), 174--191.
The Snaperz marker interpretation and (2) are proved here. The earlier
`round42.md` used the same order-decreasing stabilization principle for
linear parts of a guarded affine reset word. That was a different object:
the present map concerns actual balanced-prefix erasure over an ordinary
state loop, and identifies its fixed points with silent prefixes.

## 7. Implementation and charged controls

`erasure_profiles.py` implements the mutually recursive construction,
complete-answer caching, silent-prefix certificates, and paid loop-profile
composition. It never receives a deletion time or a period from a fixture.
Six new tests and three related suites pass (22 tests total). The tests
compare every full and truncated proper-prefix jump through width seven
with independent scalar dynamics, verify composition and stabilization,
and check that cap failures return no completed answer.

The independent audit in `results/erasure-profiles.json` checks all 2055
Catalan states through width eight under each of two cut policies. At each
policy, 870 complete erasure codes and 1185 silent-prefix certificates
agree with scalar classification. Four horizons per state give 8220
power-profile checks per policy; every endpoint, terminal count, and
initial-prefix deletion list agrees. These small checks share constructed
caches within each policy. All larger controls start with empty caches.

The canonical controls use widths 1--30, 35, 50 and 69, plus near-half
cuts at widths 50 and 69. Of these 35 attempted counters, 33 finish and
agree with the saved exact counts. Both width-69 attempts exhaust the
200000-record cap and report no period. Each engine also has explicit
caps of 2000000 literal sweeps and 300000000 selected operations.
The largest-cut completed runs receive fresh scalar cycle checks too.

| n / cut | Reference period | Status | Literal sweeps | Literal gates | Selected operations |
|---|---:|---|---:|---:|---:|
| 25 / largest | 3753 | complete | 2399 | 18997 | 99806 |
| 35 / largest | 201661 | complete | 217665 | 3343540 | 15533493 |
| 50 / largest | 439822 | complete | 471400 | 13380873 | 55468332 |
| 50 / near-half | 439822 | complete | 427017 | 12728953 | 52564732 |
| 69 / largest | 1125011 | record cap | 1849495 | 53259549 | 225175403 |
| 69 / near-half | 1125011 | record cap | 1536739 | 59586340 | 248156937 |

The width-69 reference period is prior data, not an output of either
unfinished counter. The largest-cut run completes only 68 outer ticks
before exhausting its cap inside a query; near-half cuts complete 439841.
Near-half cuts reduce maximum recursive depth from 68 to seven at this
width, but do not control the total work or retained records.

All three saved hard deletion-code inputs also complete and match fresh
scalar erasure, including the two noncanonical auxiliary states:

| Input width | Exact erasure clock | Recursive sweeps | Recursive gates | Scalar gates |
|---:|---:|---:|---:|---:|
| 50 | 366482 | 353054 | 11008201 | 17335469 |
| 42 | 73100 | 64232 | 1488026 | 2959931 |
| 48 | 70968 | 62324 | 1461717 | 3329984 |

These are actual code constructions, not assemblies supplied with known
times. Their combined literal work is 479610 sweeps / 13957944 gates,
against 510550 erasure sweeps / 23625384 scalar gates. This removes the
earlier exact code-clock conservation identity, but the observed sweep
saving is modest and bookkeeping is substantial. The code controls charge
58906834 selected operations and store 26042 completed records in total.

Three separate powers of length 10^50+13 need 12, 14 and 10 literal sweeps.
Their complete profiles agree with independently discovered scalar cycles
and eroding-prefix histories, including a permanently surviving shield.
They verify the loop rule; they are small-state controls, not evidence of
large-width canonical speed.

Across the entire audit, including capped attempts, the evaluator executes
5116117 literal sweeps / 157140920 gates; independent references execute
1689559 sweeps / 55860809 gates. All input-fixture and source hashes are
recorded and checked. Selected operation counts include scans, key
coordinates, profile construction and marker applications. They are not
complete bit-operation counts. Retained record references, stored key
coordinates and event coordinates are also distinct measures; none is
claimed to measure total resident memory. Single-run timings show the
large completed recursive counters slower than scalar traversal.

The useful result is exact closure of the recursive family, together with
the marker-monoid interpretation. The current evaluator is not a fast
canonical counter. Further work needs a theorem controlling the number
of distinct profiles or an explicit family of long computations with
small profile descriptions. Another cache policy or a smaller recursion
depth alone would not supply that missing bound.
