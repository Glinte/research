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

## 2. Novelty and limits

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
