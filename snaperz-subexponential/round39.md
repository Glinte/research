# Round 39 — selective refinement improves construction, with a growing cost

Date: 2026-09-11. This round tests the proposed selective-template route using
exact synthesis and construction from the length alone. It implements two
refinement mechanisms, compares search strategies, and tests larger lengths
under explicit resource limits.

## 1. Main result

**Selective refinement works as a construction improvement.** A fixed shortlist
of coordinate-window refinements builds independently verified certificates
at lengths 6, 8, 10, 12, and 14, starting only from the length. It uses no scalar
orbit traversal, enumerated canonical domain, supplied phase labels, or
supplied period. In particular:

The following times use the rational-only solver; the modular comparison
is discussed below.

| Length | Largest completed template, variables | Exact solves | Construction time | Period | Pulses |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 | 56 | 29 | approximately 0.1 s | 14 | 23 |
| 8 | 195 | 41 | approximately 0.2 s | 30 | 23 |
| 10 | 1,152 | 141 | approximately 2.7 s | 32 | 23 |
| 12 | 3,726 | 165 | approximately 17.9 s | 34 | 57 |
| 14 | 9,030 | 270 | approximately 103.1 s | 198 | 185 |

The first four successes use a 5,000-variable cap; length 14 needs the wider
15,000-variable budget. Full records are in `results/round39-shortlist.jsonl`
and `results/round39-wide.jsonl`.
These are new constructions of certificates for previously known counts.

Round 38's successful length-8 construction used 1,429 variables. Giving that
baseline the same root-color starting domain reduces its full-function-space
requirement to 824 variables. The new peak of 195 is smaller than both.
At length 12, the initial root-color domain has 109,174 states, so representing
all its functions would require 109,173 independent weights. The new
constructor does not expand that whole function space.

**This is not a subexponential algorithm or an empirical speedup over scalar
orbit traversal.** The tested root periods are small, and direct simulation
is much cheaper than these symbolic searches. The advance is over our
previous certificate constructor. The intermediate variable count rises
quickly, and no all-length bound on refinement, domain size, or filtering has
been established.

## 2. What was implemented

### Individual shared-node splits

`selective_refinement.py` starts with the root-color domain proved invariant
in Round 38. It represents a candidate function on a layered graph and
splits a selected node by its incoming edges: each incoming edge receives
its own copy of that node's outgoing transitions. Downstream nodes remain
shared. Unary nodes are eligible when a later branch makes their remembered
history potentially useful.

**Language preservation.** A split only duplicates a suffix graph. Every
old accepted input has exactly one new accepting path, and no new input
becomes accepted. Copying the old edge weights gives the old path function,
so the representable function class can only increase. First-edge gauge
normalization continues to parameterize this function class injectively
modulo constants, as in Round 38.

After each candidate split, the exact streaming solver computes the invariant
space. A nonconstant space yields a common root level set, encoded by the
same mixed-radix construction as Round 38. The domain is restricted to that
set and minimized; the search then starts again on the smaller domain.

One split often exposes no invariant. The driver therefore searches bounded
groups of splits, deduplicates identical rooted graph structures without
merging intentional node copies, and retains a small frontier. With zero
invariant nullity, its ranking is a heuristic: prefer fewer variables, then
later split positions. There is no demonstrated semantic ranking in that
case. The local baseline attempts countdown synthesis on each minimized
accepted domain; it can stall when that domain needs a further countdown
lift but has no nonconstant invariant.

The short length-8 search stalls on the original 825-state color domain.
Extending the search depth succeeds, through

```
825 -> 300 -> 196 -> 71 -> 30.
```

It uses 1,190 solves and peaks at 495 variables. The successful first group
contains 84 splits. This demonstrates why a purely greedy requirement that
each individual split expose a new invariant would be inadequate here.
However, the explored group is not proved minimal: the later window strategy
finds a much cheaper way to expose the same first invariant.

### Coordinate windows

`window_refinement.py` groups related splits. A window `(s,w,t)` remembers
coordinates

```
s, s+1, ..., s+w-1
```

until graph depth `t`, then forgets them. A refined node is keyed by its
original membership node and the remembered values. Valid windows satisfy
`0 <= s < s+w < t <= n-1`. The underlying domain node is always retained, so
forgetting history preserves exactly the original suffix language.

This is a refinement of selected history distinctions, not uniform memory
at every position. For example `(0,2,4)` remembers the first two coordinates
while computing the first four output costs, then returns to the unrefined
suffix graph. It exposes the first useful invariant at lengths 6, 8, 10,
and 12 with respective template sizes 56, 150, 308, and 546 variables.

Every tested window gets an invariant solve. If its invariant space contains
only constants, it also gets a countdown solve. This second check matters:
a domain can already be the root cycle while the minimized membership graph
still cannot carry its distance function. The length-14 regression strips
all labels from Round 37's domain, confirms the minimal countdown system is
inconsistent, and constructs a valid countdown using window `(2,7,12)`.
That lift uses 197 variables, enough for every function on its 198 states;
it is a correctness regression, not a compression result.

### Candidate ordering

Three deterministic orders are available:

* `early`: increase remembered width, then forgetting depth, then start
  coordinate. Construct and test candidates incrementally.
* `cost`: construct all candidates at a given width, then test them by
  variable count. This can build expensive unused templates and retain a
  larger pool, so both costs are recorded.
* `shortlist`: first try one-coordinate windows `(j,1,j+2)`, prefix windows
  `(0,k,k+2)` with increasing `k`, and one-coordinate windows ending at the
  final nontrivial cut. If none succeeds, fall back to `early` ordering.

The shortlist is a fixed family, not a list of answers or length-specific
canonical states. It was motivated by the initial small-length searches and
then applied unchanged to larger lengths. All chosen invariants and final
certificates are still checked exactly.

**This is not yet contradiction-guided refinement in the strong sense.**
The implementation evaluates exact constraints to decide whether a refinement
is useful, but it does not extract a minimal contradictory equation set and
prove that a particular split resolves it. The tested heuristics and grouped
refinements are a concrete first implementation of the selective route.
Their search cost must not be hidden behind the word “guided.”

## 3. Correctness and the remaining complexity gap

Each current domain `D` is invariant and contains `R`. Every synthesized
invariant is constant along each full sweep cycle. Therefore its root level
set removes only entire non-root cycles. The combined invariant preserves
all distinctions of the rational basis by the mixed-radix equality argument
in Round 38. Every accepted restriction strictly decreases `|D|`.

The countdown equation is

```
f(Ax) - f(x) + 1 - |D| * 1_R(x) = 0.
```

Summing around any non-root cycle would give its positive length equal to
zero. Thus a consistent solution on an invariant domain containing `R`
proves that the domain is exactly the root cycle and that its cardinality
is the period. Shifting `f(R)=0` gives the integer countdown. The separate
certificate verifier checks the resulting diagram and supplied midpoint.

For a fixed explicit template, equation synthesis is polynomial by Round
38's streaming-product theorem. A window of width `w` on a domain graph with
`S` nodes has at most `S(n+1)^w` refined nodes, a coarse bound obtained by
counting all possible remembered values. This bound is useful only when
`w`, `S`, and the subsequent work are controlled.

Without resource caps, the window family includes `(0,n-3,n-1)` for `n>=4`,
which represents every function on the current domain: before the
penultimate coordinate, the retained first `n-3` coordinates plus the prefix
mass encoded by the domain node identify the remaining prefix coordinate.
Choosing the penultimate coordinate then forces the last coordinate.
Hence, if other cycles remain, the full invariant space isolates the root
cycle; otherwise the countdown can be represented. The ideal uncapped
window method is therefore complete. Its sufficient template can be
exponential, just as in Round 38. The implemented capped search correctly
reports `stalled`, `variable_limit`, or `solve_limit` when it cannot finish.

The unresolved costs include:

* every rejected and accepted template construction, and every exact solve;
* growth of the current membership graph after restriction;
* growth of coefficients in the invariant basis and mixed-radix encoding;
* level-set extraction, whose 100,000-subproblem cap is still not a
  polynomial search guarantee;
* the number of accepted restrictions and unsuccessful candidate searches.

The local and window constructors do not enumerate the orbit, but that
alone gives no asymptotic speedup. At length 8, the last useful window has
195 variables on the remaining 196-state domain: it represents all functions
on that smaller domain. At length 12, the last restriction similarly uses
447 variables on a 448-state domain. The method avoids expanding the whole
initial domain, then still performs full function-space separation on a
smaller residual domain.

### A uniform limitation of fixed-prefix filtering

**Proposition.** Suppose all restrictions used to construct a domain depend
only on the first `r` coordinates, and each retains the entire root cycle.
The resulting domain contains at least `C_(n-r)` states. An ensuing template
that represents every function on that domain needs at least `C_(n-r)-1`
independent weights modulo constants.

**Proof.** Directly from the gate rule, for `0 <= t <= n-1`,

```
A^t R = (n-t, 1 repeated t times, 0 repeated n-t-1 times).
```

In particular the root cycle contains `E_n=(1,...,1)`. Any restriction that
looks only at the first `r` coordinates must retain every admissible state
whose first `r` coordinates are all one, because it retains `E_n`. These
states include `E_r || x` for every `x in C_(n-r)`. There are `C_(n-r)`
of them. The vector space of all functions on a set of `m` states, modulo
constants, has dimension `m-1`, proving the weight bound. QED.

Thus a strategy that freezes finitely many prefix filters and finishes by
full function-space separation cannot be subexponential. More generally,
this lower bound is exponential whenever `n-r` is a positive fraction of
`n`. Avoiding it requires deeper growing restrictions or separation that
does not expand every remaining state function. The proposition is
conditional: it does not claim that every window invariant generated here
depends only on the coordinates inside its window, and it is not a lower
bound on all compressed-domain counting methods.

### Exact rejection using a prime field

The optional `--modular` precheck uses arithmetic modulo 65,537 to avoid
some costly rational eliminations. This is not a probabilistic acceptance
test and does not revive the modular-invariant route considered earlier.

For an integer coefficient matrix `M` with `v` columns, full column rank
modulo a prime proves full column rank over `Q`: an invertible modular
`v`-minor has an integer determinant that is nonzero. Thus a homogeneous
system with modular rank `v` has no nonconstant rational invariant.

For an affine system, rejection over `Q` is certified only when the
coefficient rank modulo the prime is `v` **and** the augmented rank is
`v+1`. These two modular minors imply the corresponding rational ranks,
so the affine system is inconsistent. Modular inconsistency alone is
insufficient: `2x=1` is inconsistent modulo 2 but solvable over `Q`.
The implementation keeps processing rows after a modular constant pivot
so it can still establish the full coefficient rank.

Every inconclusive modular result falls back to the original exact rational
solver. Actual invariant weights and successful countdown weights still
come from rational solves, followed by the existing exact verification.
The precheck therefore cannot discard a useful rational invariant or a
consistent countdown. `modular_rank.py` implements this one-sided test.
Its rank decisions are cross-checked against independent exact elimination
on small integer matrices, including primes that lose rational rank.

In modular runs, `solves` counts requested systems, while `modular_passes`
and `exact_passes` report the actual elimination passes separately. The
total streaming-product work includes both passes when a fallback occurs.
The precheck changes solver cost, not template sizes or the missing
subexponential bound.

In the bounded comparison, length 12 needs only 8 rational passes out of
165 requested systems and finishes in about 15.1 seconds. Length 14 needs
9 rational passes out of 270 systems and finishes in about 87.4 seconds.
Both runs retain the same template peaks and answers as the rational-only
shortlist. Length 16 still exceeds 180 seconds, with the same last completed
restriction to 2,770,694 states. The precheck reduces failed-candidate cost
but does not eliminate the cost of the large exact solves. These
timings remain exploratory because the suites were not isolated.

## 4. Experiments and accounting

`benchmark_selective.py` runs each case in a separate subprocess with a
1-GiB address-space limit. Standard cases have a 120-second wall limit;
`wide` cases have 180 seconds. The suites were run concurrently, so timings
are exploratory and can be affected by contention. They are not controlled
performance comparisons against Round 38 or scalar simulation.

Every final record reports the number of solves, largest completed template,
number of constructed candidates, candidates rejected by the variable cap,
and total streaming-product transitions processed. The window driver also
reports peak process RSS on Linux and the largest retained candidate pool.
A partially constructed rejected template can exceed the variable cap by
at most one node's outgoing-edge contribution before rejection; it is not
included as a completed template, but its work and memory are real. RSS and
the rejection count make that limitation visible. Pool-node counts omit
other live objects and are not total-memory measurements.

The baseline and failure records are kept alongside successes:

| Method | Length | Outcome |
| --- | ---: | --- |
| Local splits, depth 6 | 8 | Stalls at 825 states |
| Local splits, depth 150 | 8 | Solves; peak 495 variables; 1,190 solves |
| Early windows, cap 400 | 8 | Solves; peak 195 variables; 147 solves |
| Early windows, cap 600 | 10 | Stalls at 1,881 states |
| Early windows, cap 600 | 12 | Stalls at 20,592 states |
| Shortlist, cap 5,000 | 14 | 120-second timeout, after reaching 221,520 states |
| Shortlist, cap 5,000 | 16 | 120-second timeout, after reaching 3,031,032 states |
| Shortlist, cap 15,000 | 14 | Solves; peak 9,030 variables; 270 solves |
| Shortlist, cap 30,000 | 16 | 180-second timeout, after reaching 2,770,694 states |
| Early windows, cap 1,200 | 12 | 120-second timeout in the initial search |

A completed `stalled` window run has tested every window in this particular
contiguous-coordinate family that fits the cap on its final domain. This
rules out another single successful window from that tested family there.
It does not rule out combinations of windows, different starting
restrictions, individual node splits, noncontiguous remembered coordinates,
or a different counting representation.

The shortlist length-12 construction follows

```
109174 -> 36244 -> 20592 -> 18579 -> 1356 -> 896 -> 448 -> 34.
```

The expensive accepted step uses window `(0,6,8)` with 3,726 variables to
reduce 18,579 states to 1,356. This is a useful place to look for more compact
features; simply increasing the variable cap at larger lengths soon becomes
expensive.

At length 14, the corresponding `(0,6,8)` step uses 9,030 variables to reduce
221,520 states to 14,014. Later restrictions reach 4,193 states; a 4,192-weight
template separates all cycles there and retains the 198-state root cycle.
The minimal root-cycle diagram fails countdown synthesis, exactly as in
Round 37. The driver then finds a countdown lift with window `(0,10,12)`
and independently verifies the 323-node distance certificate. Thus this run
also exercises the representation obstruction that earlier rounds identified.

## 5. Validation and reproduction

`uv run pytest -q -W error`: **208 tests passed**. New tests compare refined
languages and streaming equation ranks against independent exhaustive
small-state calculations, check multiple split generations and forgetting
cuts, verify resource-limit behavior, and test countdown lifting even when
there are no nonconstant invariants.

The length-6 local constructor and length-8 window constructors are tested
with scalar state enumeration and scalar sweeps disabled. Saved final
certificates are verified separately, and successful benchmark counts are
compared with the independent scalar reference. Reference simulation is
validation only and is not called by the constructors.

```sh
uv run python selective_refinement.py 8 --beam 1 --depth 150 --max-solves 3000
uv run python window_refinement.py 8 --max-variables 400
uv run python window_refinement.py 12 --order shortlist --max-variables 5000
uv run python distance_certificate.py certificates/round39-L12.json
uv run python benchmark_selective.py --suite local
uv run python benchmark_selective.py --suite windows
uv run python benchmark_selective.py --suite shortlist
uv run python benchmark_selective.py --suite wide --timeout 180
uv run python benchmark_selective.py --suite modular --timeout 180
```

## 6. Research conclusion

The proposed experiment is worth continuing in a narrower form: it has
reduced the size and search cost of actual certificate construction, and
has transferred a fixed small-case heuristic to new lengths. It has not
established the small-certificate or subexponential-construction claim.

The next specific target is to compress the expensive prefix-window
invariants themselves: identify which remembered distinctions their
nonzero weights actually use, and try to construct those distinctions
directly at larger lengths. That would also give a concrete basis for a
true contradiction- or support-guided splitter. A useful theorem must bound
all intermediate work; a faster ordering of exponentially large templates
will not settle the project's objective.
