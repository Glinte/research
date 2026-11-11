# A uniform constructor for canonical window representations

**Constructive theorem.** Suppose the canonical set O_n can be described,
within the Catalan domain, by arbitrary constraints on consecutive windows
of length w. Then its two required counts can be computed **from n and w
alone**, without supplying those constraints or first traversing the root orbit,
in poly(n) exp(O(w log(1+n/w))) bit operations and space.

Consequently a proof of such representations with w=o(n) would
give the requested subexponential pulse counter. The construction cost
is included; this is stronger than assuming that a countable predicate
has already been supplied.

The sharper cost uses the [bounded-mass interface analysis](mass-bounded-filter-complexity.md):
a w-tuple has at most binomial(n+w,w) possibilities, not (n+1)^w.
The original, looser estimates below remain valid; the refinement
includes every fixed-point round and requires no code change here.

**The representation hypothesis is not proved for Snaperz.** Without it,
the same algorithm constructs and counts the least invariant window
domain containing the root, which may contain many other cycles. Its
completion does not certify an exact period. Small fixed windows fail
in the audited examples. Thus this is a uniform conditional algorithm,
not a solution of the unrestricted counting problem.

The [short-time extension](lax-filter-cascades.md#5-automatic-construction-for-short-time-window-chains)
now allows a noninvariant window predicate checked at times 0,...,h.
The least invariant domain in that larger class has an automatic
constructor of cost exp(O((h+2)w log(n+1))). The present construction
is its h=0 case. Longer checks can strictly shrink the resulting domain;
canonical exactness and a subexponential parameter bound remain unproved.
The newer [joint-history construction](joint-history-constructor.md)
also retains correlations between times. Its stronger representation
class has total synthesis and counting cost exp(O(w(h+1) log(n+1)));
the required canonical patch-area bound is still missing.

## 1. Representation class and exact closure

For each start i=0,...,n-w, let T_i be a table of allowed w-tuples. Define

    gamma(T) = {x in C_n : x[i:i+w] in T_i for every i}.             (1)

The constraints may depend on position and width and have arbitrary
nonlinear tables. Any conjunction of constraints whose scopes lie inside
windows of span at most w fits this form. The Catalan prefix inequalities
and total mass remain exact; they are not replaced by local approximations.
Constraints on distant coordinates are not covered just because their
arity is small. Hidden-variable descriptions are also outside (1).

For a set D, let alpha(D)_i be its actual projection onto window i. Then
alpha(D) is the smallest table family whose domain contains D. A set is
window-representable exactly when gamma(alpha(D))=D.

Start with the projections of the single root and repeatedly apply

    T^0 = alpha({R_n}),
    D_t = gamma(T^t),
    T^(t+1) = T^t union alpha(A_n(D_t)).                            (2)

Union is componentwise. The implementation computes the image projections
symbolically and exactly, using tables and a DAG instead of a loop over
the states of D_t. At w=n, a window table is itself a full-state table.
Every table
entry in T^t has an actual witness in D_t: it came from the root or an
image of an earlier, smaller domain. Hence T^t=alpha(D_t), even though
the join in (1) may introduce combinations not previously reached.

There are at most

    N = (n-w+1)(n+1)^w                                             (3)

possible entries. Every productive round adds one, so at most N+1 image
computations suffice. This bound does not involve p_n.

## 2. Least invariant domain, and the exactness equivalence

At termination, A_n(D_infinity) is contained in D_infinity. Since A_n
permutes C_n, the inclusion is equality. The domain contains R_n and
therefore contains O_n.

Let E be any invariant window-representable domain containing R_n.
Take its normalized tables alpha(E). Initially T^0 is contained in
alpha(E). If D_t is contained in E, then A_n(D_t) is contained in E,
so the next tables and their domain remain contained in E. Induction
therefore gives

    D_infinity subset E.                                          (4)

Thus (2) constructs the **least** such invariant domain. In particular,

    D_infinity = O_n  iff  O_n is w-window-representable.            (5)

The reverse implication in (5) follows from (4) and O_n subset
D_infinity. The forward implication holds because D_infinity has form
(1). There is no optimization oracle, unknown invariant table, or
orbit-dependent index hidden in this argument.

Under the representation hypothesis, count D_infinity and its terminal-one
subset. These are p_n and M_n. For n>=2,

    epsilon_n = M_n mod 2,
    T_n = (1+epsilon_n) p_n - n + 1.                                (6)

At n=1 use the established exception epsilon_1=0, T_1=1.
Without the hypothesis, the implementation labels its counts as counts
of an invariant domain and does not turn their parity into a pulse answer.

## 3. Exact image projections by a finite dynamic program

Read an input from left to right and execute the sweep in that order.
At each layer retain

    (input prefix mass, last w-1 inputs,
     current sweep carrier, last w-1 emitted outputs).              (7)

The layer records the position. A new input v must respect its window
table, prefix mass at least the prefix length, and total mass at most n.
At the last position the mass must be exactly n. Partially read windows
are also checked against prefixes of their tables. This exact lookahead
avoids expanding a sparse full-window table into all coordinate combinations.

For carrier c, the next gate emits and retains respectively

    c=0:   (0,v),
    c=1:   (v+1,0),
    c>=2:  (c-1,v+1).                                              (8)

Completed output windows label edges of the resulting layered DAG. After
the last input, emit the final carrier. A backward pass keeps only edges
that extend to a complete accepted input before collecting their labels.
This is essential: an output from a dead input prefix is not a witness
for alpha(A(D_t)). The memory in (7) contains everything needed for future
input validity and output windows, so merging states loses no information.

Forward path counts give |D_t|. Each input word has exactly one path;
parallel edges are retained. Counting final input transitions with v=1
gives the terminal-one subset size. No output midpoint is queried.

There are at most O(n(n+1)^(2w)) DAG nodes and
O(n(n+1)^(2w+1)) edges per image computation. Combining this with (3)
gives the loose arithmetic-operation bound

    O(n^2 (n+1)^(3w+1)),                                           (9)

with polynomial factors for tuple handling. Counts of input prefixes
have O(n) bits: there are fewer than 4^n nonnegative words of length at
most n and total mass at most n at any fixed layer. All other integers
have O(log(n+1)) bits. Thus the bit-time and space bounds are
exp(O(w log(n+1))). The bounds include table construction, all rounds,
projection, and final aggregation. They do not treat a large clock as a
unit-cost operation.

## 4. Rejecting a representation without knowing the period

Every intermediate D_t is contained in every invariant window domain
containing the root, by the same induction as (4). If a separately proved
bound p_n<=U_n is available and

    |D_t| > U_n,                                                  (10)

then O_n cannot have a w-window representation. This conclusion is valid
even before the abstract fixed point is reached. An elapsed time or work
cap, by contrast, supplies no representation conclusion.

The audit uses the already proved sixteen-zero suspension bound

    U_n = C_(n-15) + 465 C_(n-16),          n>16.                    (11)

Examples obtained without constructing these canonical orbits:

| n | Window span w | Projection rounds | Forced domain size | Bound U_n |
|---:|---:|---:|---:|---:|
| 17 | 6 | 40 | 545 | 467 |
| 20 | 6 | 47 | 7,576 | 6,552 |
| 32 | 3 | 39 | 116,154,417,380 | 16,570,961,340 |
| 50 | 3 | 58 | 37,652,789,404,886,844,895,420 | 381,135,265,094,532,106,522 |

These are exact finite-width impossibility certificates for the stated
representation class, not an all-width lower bound on w. Smaller spans
are excluded as well because they embed into larger-window tables.
The width-50 check uses 660,252 DAG edges, with no literal root-lap work.

## 5. Verification and current limits

The [implementation](window_support_closure.py) uses the Python standard
library. Tests compare every image table, state count, terminal count,
and closure round against independent enumeration through width seven,
including randomly supplied inconsistent window tables and dead prefixes.
A full-window control constructs exactly O_n but needs p_n rounds; it
demonstrates why taking w=n does not provide the desired speedup.

The [audit](results/window-support-closure.json) separates constructor
work from literal small-orbit controls. In particular, all reference
orbits are computed only after their constructors, and no reference data
enters (2). Larger rejection checks use only (11). Capped runs are marked
incomplete and account for the partial projection's attempted edges.

Completed domains illustrate the limitation: at n=16, span three gives
5,646,040 states and span six gives 46,332, versus p_16=466. These counts
match known larger invariant suspensions, so no improved count bound is
obtained over those suspensions. Their exact counts are cheap, but they
are not the root orbit.

The previous [Boolean pair-balance counterexamples](boolean-pair-obstruction.md)
do not invalidate (2): this constructor enforces exact full-set invariance.
Its unresolved issue is root isolation inside the representation class.
Nor do the experiments with arbitrary four-coordinate supports prove a
small consecutive span: arity and span are different restrictions.

The next mathematical target is a sublinear span bound with the strength
w=o(n), or an all-width lower bound excluding that regime. Unlike
the earlier supplied-tree counting implication, representation existence
alone now suffices within this class: the constructor is automatic.
Learning may suggest suitable ordered coordinates or window scopes, but
changing coordinates also requires efficient exact image projection and
counting in those coordinates; theorem (9) cannot be assumed to transfer.

```bash
python -m unittest test_window_support_closure
python window_support_audit.py results/window-support-closure.json
```
