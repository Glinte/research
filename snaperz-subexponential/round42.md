# Round 42: ordered execution grammars and short-itinerary separation

Status: **[T] exact polynomial compilation and pulse extraction from a
supplied execution grammar; [T] an all-length canonical grammar-size
obstruction; [E/V] bounded construction from the length alone.**

The decisive result is that any two distinct Catalan states have different
ordered branch itineraries within 2n-3 sweeps. Consequently any ordinary
binary word grammar for a positive canonical return needs Omega(p_n/n^2)
rules. This representation cannot skip an exponentially long canonical
orbit with a subexponential-size certificate. It gives no lower bound for
the pulse-counting problem in other representations, and does not establish
that p_n grows exponentially. No subexponential algorithm was obtained.

## 1. A stronger guarded-composition theorem

The proposed interval-sum representation can be sharpened. On its guarded
branch, the reset has the exact affine extension

    (a,b) -> (b+1,a-1),    guard a=1.

It is a swap followed by a translation. The zero branch is the identity
with guard a=0; the forward branch translates by (-1,+1), with guard a>=2.
Consequently every prescribed branch word W has the form

    F_W(x)_i = x_[sigma_W(i)] + c_W(i),

where sigma_W is a permutation. Every intermediate guard is an interval
bound on just one input coordinate. Their conjunction is an integer box.

**Theorem.** On the bounded domain {0,...,n}^n, a fixed branch word has an
exact summary consisting of a permutation, n integer offsets, and n lower
and upper bounds. The summary is closed under concatenation in O(n)
integer operations, irrespective of the word's expanded length.

**Proof.** Include input bounds 0<=x_i<=n. For a forward or reset event,
also require b<=n-1 to keep its output in the bounded domain; this extra
condition is automatic on nonnegative states of total mass n. For zero,
require a=0; for reset a=1; for forward a>=2. These are all coordinate
bounds and give precisely the legal bounded inputs of a terminal event.

Suppose U executes first, followed by V. Write y_i=x_[sigma_U(i)]+c_U(i).
Every bound l_i<=y_i<=u_i for V pulls back to

    l_i-c_U(i) <= x_[sigma_U(i)] <= u_i-c_U(i).

Intersect these bounds with U's box. The output permutation and offset are

    sigma_U(sigma_V(i)),    c_U(sigma_V(i))+c_V(i).

Thus both the legal domain and output are exact. Induction proves the
claim for any word or acyclic concatenation grammar. Empty boxes represent
impossible executions. No commutation of events is used. QED.

Each summary also stores its event length, first gate, and whether gate
labels increase cyclically modulo n-1. At concatenation, check the boundary
label as well as the two child flags. A positive whole-sweep word starts
at gate zero and has event length divisible by n-1. The n=1 case has no
gates and is treated separately.

For a binary grammar of s rules, expanded length N is at most exponential
in s. Offset magnitudes are at most N and bounds have O(log(N+n)) bits.
Compilation takes O(sn) integer operations and storage entries; prefix
evaluation descends at most s rules and has the same polynomial bound.
Input syntax validation prohibits cycles and forward references.

## 2. Exact root counting inside a compressed word

There is a simpler extraction method than the planned compressed-string
primitive-root algorithm. For nonnegative states of total mass n>=2, an
ordinary sweep ends at R=(n,0,...,0) exactly when its gate zero uses the
reset branch with right input n-1. The guard forces left input one, so all
other coordinates are zero, and every remaining gate is idle. Conversely,
only gate zero changes coordinate zero, and only this branch can make it n.

Call this event a root marker. For a fixed word W its marker count is

    H_W(x) = sum_i H_[W,i](x_i),    0<=x_i<=n.

**Theorem.** These univariate tables have at most n(n+1) entries per
grammar rule and are closed under exact concatenation.

**Proof.** A gate-zero reset has the sole table entry H_1(n-1)=1; other
terminal events have zero tables. For UV, add U's tables to the pullback
of V's tables. An entry H_[V,i](v)=k becomes an entry of size k at

    H_[UV,sigma_U(i)](v-c_U(i)).

Drop arguments outside [0,n] and outside the composed legal box; they
cannot be queried by a legal bounded execution. Add entries with the same
coordinate and argument. The identity H_UV(x)=H_U(x)+H_V(F_U(x)) proves
exactness on that box. The sparse implementation stores only nonzero
entries, but its worst-case bound is still O(n^2). QED.

**Corollary (exact count extraction).** Given a legal complete-sweep word
from R to R of Q>0 sweeps, the marker count r is exactly Q/p_n. Hence

    p_n=Q/r.

The state dynamics is a permutation, and on its root cycle there is
exactly one marked sweep per period. This proves minimality without integer
factorization, supplied phase labels, or a primitive-string oracle. A
second check descends the DAG to its first marker: if the left child's
count is positive, descend left; otherwise apply that child's summary and
descend right. The first marker's one-based event index must equal

    (p_n-1)(n-1)+1.

Prefix evaluation at (p_n/2)(n-1) events gives the midpoint when p_n is
even. Its height determines epsilon and the physical pulse count by the
existing midpoint theorem. At n=1 the answer is directly one pulse.

The full verifier uses O(sn^2) integer operations and entries. Counts and
offsets have O(log(N+n)) bits. Since log N=O(s) for a binary SLP, this is
polynomial in the explicit grammar size and n, even for words containing
astronomically many repetitions of the same root cycle.

## 3. The planned no-hidden-cycle lemma also holds

For this proof use the other affine extension of reset, (a,b)->(a+b,0),
which agrees with the actual gate on its guard a=1. Its linear part sends
input column i+1 to output i and fixes other columns. Every product is the
matrix of an order-preserving, order-decreasing function on n indices.
It satisfies M^n=M^(n+1), since each index either moves strictly left or
has reached a fixed point.

Write a fixed word's affine extension as F(x)=Mx+c. For t>=n, successive
differences F^(t+1)(x)-F^t(x) equal M^n c. If x lies on a finite F-cycle
of length k, periodicity gives k M^n c=0 and hence M^n c=0 over the integers.
The orbit is then eventually fixed and, being periodic, fixed from its
start. Thus a legal repetition of an identical block cannot conceal a
nontrivial state cycle between block boundaries.

This statement concerns the guarded word and this particular affine
extension. The swap extension used by the implementation can have finite
cycles on inputs that violate the guards. Confusing the two extensions
would give an incorrect proof. The implemented extractor does not need
this lemma: it uses exact marker counts instead.

## 4. Novelty and limits

The closest earlier approaches are affine-region powering (notes §49.3),
canonical tree residual grammars (§7), and the schedule-free event-count
attempt (Round 41). This construction summarizes **one prescribed ordered
itinerary**, including every guard. It does not compile the union of all
possible itineraries or merge canonical phases. The available ledger does
not contain this box-closure argument; earlier experiment files are absent,
so this is not a claim about everything ever attempted.

The algebra alone does not construct the root itinerary. A grammar made
after simulating a cycle is diagnostic evidence only. Uniform construction
and all intermediate sizes still need independent bounds.

## 5. Bounded construction from length alone

`execution_constructor.py` is a deterministic on-demand compiler. At level
k it requests 2^k complete sweeps from a given state. It first checks
previously constructed words of that level, most recent first. A word is
reusable at any input satisfying its full guard box. On a miss it constructs
the two half-words, or performs one literal sweep at level zero. All rules
are hash-consed. Cache hits at different input states are counted separately
from reuse of the identical anchored state.

The driver doubles the root horizon until its exact marker count is positive.
It locates the first marker inside the DAG and retains the prefix ending at
that sweep boundary. Unreachable rules are removed from the saved certificate,
but remain included in reported construction costs. The certificate is loaded
afresh and checked by the separate extractor.

**Completeness without caps.** For each fixed level the recursion terminates;
every reused word is legal and has the requested sweep length. Otherwise the
literal base step is the exact sweep. A horizon of at least C_n contains a
root return. Thus the uncapped method constructs a correct return from n
alone. This argument permits exponential work and is not a small-grammar
claim. In particular the compiler performs explicit scalar gate operations
on cache misses and must not be described as avoiding scalar simulation.

The implementation caps rules, recursive work requests, guard checks,
nonzero observer entries, and elapsed time. It reports every literal sweep
and gate operation, reused sweeps, cache hits, attempted lookups, all retained
intermediate rules, and observer entries. A literal sweep can add fewer than
2n rules before its post-construction rule-limit check; one observer rule
can add at most n(n+1) entries before its check. Elapsed-time checks are
cooperative; the benchmark also uses an external subprocess timeout and
a 1-GiB address-space limit. Saved certificates are emitted only on success.

`benchmark_execution.py` runs the fixed even shortlist 8,12,16,20,24, followed
by odd controls 9,13,17,21. It compares successful answers to independent
scalar simulation, outside the constructor. No length is selected based on
its measured period. The next question is whether word size can actually
be subexponential on an infinite family; finite compiler success alone does
not answer it.

## 6. Short itineraries distinguish every Catalan state

The construction audit yields a stronger conclusion than finite growth
measurements. This section concerns complete left-to-right sweeps and keeps
every branch label, including zero events.

**Theorem (bounded separation).** If n>=2 and x,y are distinct states of
C_n, their branch itineraries differ within the first 2n-3 sweeps.
Equivalently, they can share at most 2n-4 complete sweep itineraries.

**Proof.** Let j be their leftmost differing coordinate. Equal total mass
implies j<=n-2. Set

    S_x = sum_(i=0)^j x_i,    S_y = sum_(i=0)^j y_i,
    V(x,y) = min(S_x,S_y) + j.

Since earlier coordinates agree, S_x and S_y are distinct integers, both
at most n; their minimum is at most n-1. The Catalan prefix condition gives
min(S_x,S_y)>=j+1. Therefore

    1 <= V(x,y) <= 2n-3.

Suppose the two states have the same branches throughout one sweep. Gates
strictly before j-1 preserve agreement to the left of j and preserve both
prefix masses S_x,S_y. There are precisely two cases.

* If j>0 and gate j-1 resets, it sends the differing right coordinates to
  position j-1 and leaves position j zero in both states. The leftmost
  difference moves left by one. The new prefix through j-1 has exactly
  the old mass through j, in each execution. All later gates lie to its
  right. Thus V decreases by one.
* Otherwise the leftmost difference stays at j until gate j. That gate's
  left inputs differ, so it cannot take a common zero branch (both would
  be zero) or common reset branch (both would be one). It must take the
  forward branch in both executions. Exactly one unit leaves each prefix
  through j. Later gates do not alter those prefixes, so V again decreases
  by one.

Both sweeps end in Catalan states, and they remain distinct because the
sweep is a permutation. Hence after t common sweeps the potential equals
V(x,y)-t and is still at least one. It follows that t<=2n-4. QED.

This is an all-length proof, not an inference from exhaustive testing.
`itinerary_obstruction.py` and its tests check both cases through every pair
of states sharing a one-sweep itinerary at n<=8. Separate complete signatures
are all distinct by the proved horizon. Their maximum common prefix is
exactly 2n-4 at n=2,...,8; sharpness for all lengths is not asserted.

## 7. Canonical word grammars must be almost orbit-sized

**Substring lemma.** A word generated by a binary straight-line grammar
with g concatenation rules has at most g(q-1) distinct substrings of length
q>=2. For an occurrence, descend its derivation tree until the substring
crosses the split of a concatenation rule. At that split there are at most
q-1 possible crossing positions. Different occurrences of the same rule
have the same expansion, so do not add new strings. This proves the bound
without assuming the grammar was generated in any particular way.

Let W be any positive whole-sweep canonical return word, with s total
rules, and put

    b=2n-3,    q=b(n-1),    p=p_n.

For n>=3 and p>=b, inspect length-q windows starting at the p different
sweep phases of the first root lap, in WW. They all fit: W is at least one
full root lap, and q is at most that lap's event length. These p windows
are all different by bounded separation. A grammar for WW adds only one
concatenation rule, so the substring lemma gives

    p <= (s+1)(q-1).

For p<b the period is already linear in n. Together these cases give the
uniform asymptotic bound

    s = Omega(p_n/n^2).

In particular, for n>=3 one may use the coarse universal inequality
s>=p_n/(2q), since a nonempty return grammar has s>=1. The n=1,2 cases
have fixed periods and do not affect the asymptotic statement.

**Consequences.** On any unbounded family of lengths, ordinary binary
return grammars have subexponential size if and only if the corresponding
canonical periods themselves are subexponential. The forward implication
is the lower bound. For the converse, direct simulation constructs a word
grammar in O(n p_n) events and polynomial additional work per event.
This converse is uniform from n alone and does not require the period as
input. Binary-encoded repetition rules do not escape: each X^k expands
to O(log k) binary concatenation rules, polynomial in its encoded size.

This is a lower bound on descriptions of the **canonical orbit itself**,
not merely on full-domain representations. It applies even if the grammar
is supplied for free, allows arbitrary sharing, and describes many root
laps rather than the first return. An explicit grammar constructor must
spend at least Omega(p_n/n^2) work writing that many rules. It does not
exclude different counting representations, grammars with stronger
parameterized semantics, or the independent possibility log p_n=o(n).

## 8. Results, validation, and decision

The isolated fixed-shortlist results are in `results/round42-execution.jsonl`.
The same default constructor and guard-check cap were used throughout.

| n | Period | Saved rules | Constructed rules | Literal sweeps | Outcome |
|---|---:|---:|---:|---:|---|
| 8 | 30 | 99 | 103 | 22 | verified |
| 12 | 34 | 160 | 176 | 29 | verified |
| 16 | 466 | 829 | 856 | 234 | verified |
| 20 | 470 | 1,251 | 1,277 | 337 | verified |
| 24 | — | — | 2,239 | 776 | 500,000 guard-check limit |
| 9 | 31 | 109 | 114 | 23 | verified |
| 13 | 129 | 330 | 449 | 94 | verified |
| 17 | 467 | 831 | 878 | 235 | verified |
| 21 | — | — | 2,253 | 773 | 500,000 guard-check limit |

Construction times for successful cases range from about 0.003 to 0.184
seconds in this environment. These are small-instance diagnostic timings,
not evidence of asymptotic acceleration. Every successful saved grammar
was reloaded and verified, and its period/epsilon/pulses matched independent
scalar simulation. No failed case generated a certificate in this run.

The tests include all three-event words on every bounded vector through
n=3; all three-sweep Catalan prefixes through n=6; arbitrary gate schedules
and marker counts; invalid guards, wrong schedules, and malformed DAGs;
prefixes of a 2^2048-event grammar without recursion; exact counts for
more than 2^256 repeated laps; midpoint checks; construction and resource
limits; and the separation-potential and substring arguments above.

Validation: **355 tests pass** with warnings treated as errors (258 existing
tests and 97 new). The saved length-20 certificate also passes the standalone
CLI verifier, returning period 470 and 921 physical pulses. `git diff --check`
is clean. The theorem labels refer to the written proofs, not Lean proofs.

Reproduce with:

```sh
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run pytest -q -W error
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run python execution_constructor.py 20 --certificate /tmp/return20.json
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run python execution_certificate.py /tmp/return20.json
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run python benchmark_execution.py
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run python itinerary_obstruction.py --max-n 8
```

**Decision:** retain the exact calculus and extractor, but withdraw ordinary
ordered-word compression as a route to skipping long canonical orbits in
subexponential time. The even-family relaxation cannot repair its size
bound: any family with subexponential return grammars already has
subexponential direct simulation. No further cache tuning or larger grammar
benchmarks are justified for the original asymptotic objective. Reopening
the area requires a representation outside the ordinary-word substring
bound together with efficient, exact semantics for its parameters.
