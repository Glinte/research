# Round 42: ordered execution grammars

Status: implementation and proof audit in progress. No subexponential
canonical-return constructor has been established.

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
