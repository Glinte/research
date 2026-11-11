# A uniform constructor for joint space-time window representations

**Constructive theorem.** Suppose the canonical orbit O_n can be
recognized by allowed patterns on w consecutive coordinates observed
jointly at sweep times 0,...,h. Then its size and terminal-one count can
be computed from n,w,h alone, including synthesis of the allowed patterns,
in

    exp(O(w(h+1) log(n+1))) bit operations and working space.     (1)

No reference orbit or learned table is supplied to the constructor.
Consequently an all-width representation theorem with

    w(h+1) = o(n/log n)                                         (2)

would yield the requested subexponential pulse counter. The representation
bound (2) is **not proved**. Without the promise, the algorithm returns
the least invariant represented domain containing the root, possibly
including other cycles. Completion alone is not an exactness certificate.

The later [inverse-cone compilation](temporal-tree-filters.md#5-joint-windows-reduce-to-static-windows)
and [mass-sensitive bound](mass-bounded-filter-complexity.md) improve the
sufficient condition to w+h=o(n). Every invariant
joint-window domain is static-window representable at span min(n,w+2h),
so the root-only static constructor already applies at that cost. Its
least domain is contained in the joint constructor's domain. Formula (1)
describes the direct implementation below; it is not the best known
cost for exploiting a joint-window representability promise.

Joint histories are strictly more expressive than separate allowed-value
tests at those times. At width eight, span-three histories at times
0,...,4 give the exact 30-state canonical set, while the previous
independent-time constructor at the same parameters retains 300 states.
The larger audited examples remain supersets or reach explicit work caps.

## 1. Representation and automatic invariant closure

For a state x in C_n, define its column history at coordinate i by

    c_i(x) = ((A^t x)_i)_(t=0)^h,

and its space-time patch at position i by

    P_i(x) = (c_i(x), ..., c_(i+w-1)(x)).

An allowed table T_i contains such patches, including their correlations
between coordinates and times. Define

    D(T) = {x in C_n: P_i(x) in T_i for every i},
    alpha(X)_i = {P_i(x): x in X}.                              (3)

The initial tuple family is alpha({R_n}); building it uses h literal
sweeps. Repeatedly perform

    T <- T union alpha(A D(T)).                                (4)

The exact count and image-projection procedure below implements each
round without enumerating D(T).

**Least-domain theorem.** Iteration (4) terminates at the least invariant
domain of form (3) containing R_n. It equals O_n if and only if O_n has
the stipulated representation.

**Proof.** Tables and their represented domains only grow. At a fixed
point, every patch of A D(T) is allowed, so A D(T) is contained in D(T).
Since A is a finite permutation, equality follows. The root remains in
the domain, so the completed domain contains O_n.

Let E=D(T*) be any invariant represented domain containing R_n. Initially
T is contained in T*. If that inclusion holds at one round, D(T) is
contained in E, and invariance places A D(T) inside E too. Every patch
added in (4) therefore belongs to T*. Induction proves containment in
every such E and hence minimality. There are at most

    N = (n-w+1)(n+1)^(w(h+1))                                  (5)

possible table entries, so at most N strict updates and N+1 projection
computations occur. If O_n is representable, minimality and root
containment give equality. Conversely, a completed domain equal to O_n
is itself its representation. QED.

This argument includes the constructor cost; it does not assume the
desired tables are available beforehand. At large parameter values a
table may encode entire states or long orbit histories, so the theorem
does not promise a speedup outside (2).

### Relation to the preceding constructors

At h=0, (3) is exactly the previous consecutive-window class. The
implementation agrees with its projection and closure on the exhaustive
small controls.

The [independent-time class](lax-filter-cascades.md#5-automatic-construction-for-short-time-window-chains)
requires a window to lie in a static table S_i separately at each of
times 0,...,h. It is represented here by allowing every tuple of h+1
rows from S_i, transposed into columns. Thus the joint class contains
every independent-time represented domain. Its least invariant root
domain is correspondingly no larger, though construction work need not
be smaller. Increasing w or h also enlarges the representation class.

The [eternal-triple theorem](temporal-filter-survival.md) does not apply
to these joint patterns. Its separate local matches can use different
canonical phases at different times. A joint pattern requires one
canonical history to realize all observations together.

## 2. Exact projection by a column-wise sweep diagram

To count D(T) and compute alpha(A D(T)), consider the histories at times
0,...,h+1. The first h+1 time layers are constrained by T; the extra
layer supplies the shifted image patches.

A single sweep has the following local carrier rule. With carrier c and
next incoming occupancy v, emit and carry respectively

    c=0:       (0, v),
    c=1:       (v+1, 0),
    c>=2:      (c-1, v+1).                                    (6)

The first carrier is the row's first coordinate, and the final carrier
is the row's last output coordinate.

The dynamic program reads spatial columns from left to right. It chooses
the constrained vector (x_i^0,...,x_i^h) from the intersection of the
column projections of all tables covering position i. For every active
sweep layer t<h, (6) must emit the already chosen x_(i-1)^(t+1).
The t=h sweep emits the extra image layer directly. That last layer is
not guessed.

At the final coordinate, each of the first h carriers must equal the
chosen last coordinate of its output row. These final checks are
necessary: a diagram can satisfy every earlier local gate equation and
still fail to represent complete sweeps.

Input mass enforces the Catalan prefix conditions and total mass in row
zero. Extra pruning checks the same prefix conditions in the other
constrained rows without storing additional mass variables. If S_i^t is
the input prefix mass through coordinate i at layer t and c_i^t is its
current carrier, conservation gives

    S_i^(t+1) = S_i^t - c_i^t + x_i^(t+1).                     (7)

Starting with the stored S_i^0, the other prefix masses follow from (7).
The checks are sound because A preserves C_n. Completed gate equations
already force each row to be the true sweep of the preceding row.

### Why paths count states exactly once

Each full valid diagram has a unique row-zero input x and, by the local
rules and final carrier checks, the rows A x,...,A^(h+1)x. Conversely,
each accepted input has exactly that diagram. Choosing history columns
therefore introduces no multiplicity in the final count. This differs
from counting arbitrary locally plausible histories without their final
consistency conditions.

During the column scan, retain:

- the row-zero prefix mass;
- h+1 current sweep carriers;
- the last w constrained columns, with h+1 entries each;
- the last w-1 values emitted by the extra image layer.

When that last layer emits coordinate i-1, its value combines with the
previous column's entries at times 1,...,h to give an image column.
The retained memories supply full image patches once w columns are
available. The last carrier supplies the final image coordinate.

Backward coaccessibility on the layered diagram is essential. Image
patches emitted along a partial path are retained only if that path can
reach a successful final state. Failed late carrier checks must not add
tuples to (4). Forward path multiplicities give |D(T)|; restricting final
states to original last coordinate one gives its terminal-one count.

## 3. Complexity, caps, and exactness checks

The state stores at most

    K = 1+(h+1)+w(h+1)+(w-1) = (w+1)(h+2)-1                    (8)

integer coordinates, each in 0,...,n. Initial shorter memories only
reduce that count. There are n column stages and at most (n+1)^(h+1)
candidate next columns per state. Each candidate needs polynomial work
in n,w,h to check the tables and sweep equations. Hence one projection
costs exp(O(w(h+1) log(n+1))). Multiplication by (5) preserves this form.
Table-prefix preprocessing and the h seed sweeps are included.

Intermediate path counts also have controlled bit size. A locally
consistent prefix diagram is determined by its row-zero prefix and the
last chosen value of each of the h higher rows: the remaining values
follow row by row from (6). There are at most (n+1)^(n+h) such prefixes.
Thus intermediate multiplicities use O((n+h) log(n+1)) bits. Completed
state counts are at most C_n<4^n. Storing the diagram edges for backward
coaccessibility satisfies the same exponential space bound as (1).

The implementation's explicit work cap charges both candidate tests
(including failures) and each local gate evaluation. These are work
units, not a claim to count every bit operation or tuple lookup. A cap
reports an incomplete calculation and never a closed domain.

An independent bound U>=p_n can reject a representation hypothesis
before closure. Every intermediate D(T) is contained in every invariant
represented set containing the root, by the minimality induction. If
|D(T)|>U, O_n cannot be represented at those patch dimensions. The
intermediate set need not yet contain the complete canonical orbit.

Absent a representation proof, completed counts are counts of an
invariant superset. Their separate upper bounds on p and the terminal
total do not turn parity into a one-sided pulse-count guarantee.

Under the promise, the two exact counts p and M give, for n>=2,

    epsilon = M mod 2,
    pulses = (1+(M mod 2))p - n + 1.

The n=1 convention gives p=M=1 and pulses=1, with epsilon=0.

## 4. Finite results

The [audit](results/joint-history-windows.json) completes 54 small
constructor controls at widths 1--7; 34 equal the canonical orbit.
Reference cycles are generated only after construction, and their work
is charged separately: 165 reference sweeps across the small controls
and comparisons below. The constructor
receives no reference orbit, period, or trained allowed table.

At matching dimensions, the completed comparisons are:

| n | w | h | Joint histories | Independent-time checks | Canonical period |
|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 2 | 825 | 1,430 | 30 |
| 8 | 3 | 2 | 59 | 300 | 30 |
| 8 | 3 | 4 | **30** | 300 | 30 |
| 8 | 4 | 2 | **30** | 59 | 30 |
| 10 | 4 | 2 | 387 | 3,146 | 32 |
| 12 | 4 | 2 | 3,576 | 36,244 | 34 |
| 12 | 5 | 2 | 448 | 448 | 34 |

The joint feature class can improve exact root isolation and greatly
shrink some supersets. These numbers do not establish a scaling law or
show that a small patch always suffices.

Without root-cycle traversal, the independent suspension upper bound
rejects all four tested width-seventeen choices (w,h)=(1,3),(2,2),(3,1),
(3,2), and both width-twenty choices (2,2),(3,2). Their forced counts
exceed 467 and 6,552 respectively. The width-32 and width-50 checks with
(w,h)=(2,2) hit their two-million-work-unit caps and remain inconclusive.
Larger bounded runs at (12,3,2), (16,3,2), and (16,6,1) also hit their
ten-million-work-unit caps; none is a representation rejection.

## 5. What remains to be proved

The improved asymptotic missing condition is a static window span
s=o(n), equivalently a joint representation whose cone span
min(n,w+2h) has that bound. Condition (2) remains sufficient. Finding a
few successful patches or a small learned table does not prove either
condition. ML can suggest patterns; the static or joint constructor
then supplies an exact synthesis and counting test for its class.

As a calibration, a sufficiently long unary head history always
recognizes O_n: at h=p_n-1, every allowed canonical head word contains n.
Any accepted state therefore reaches a state with head n, which by total
mass is R_n. This observation uses an orbit-length horizon and gives no
speedup. The question is whether a much smaller static cone span suffices.

The present compiler implements the ordinary sweep A. It does **not**
yet compile the induced sixteen-zero section map

    F = P^31 A^435 E,          E(a,z)=J^a(0,z).

Literal unrolling of E uses a variable number of injection sweeps, up to
linear in the residual dimension. A polynomial point evaluator for E
does not imply a small column-diagram interface for counting all inputs.
One cannot substitute the number of section returns for h in (1) without
proving the symbolic cost of E, the fixed sweep powers, and their
composition.

The subsequent [section-transition theorem](section-transition-rank.md)
rules out one proposed bridge: a universal exact table for E or F in
the covered linear/read-once representations needs exponential interface
size, for every individual-bit order or binary tree. The witnesses all
have the same input head and step duration. This is a full-Catalan-domain
bound, not a canonical-only or erodible-only bound. A filter-specific
image projection may retain less information than the full transition
and is not covered by this theorem.
A proved restricted-domain or direct projection compiler, a different
implicit representation, or a structural static-span theorem for A
remains needed.

The [hierarchical mass-filter constructor](hierarchical-mass-filters.md)
provides a different controlled interface for a single inverse sweep.
Nested interval masses and b boundary cells admit exact root-seeded
closure in exp(O((b+1) log(n+1))) bit operations, with no block-length
penalty. Its [temporal extension](temporal-tree-filters.md) now handles
joint histories at total cost exp(O((b+h+1) log(n+1))). Both classes
retain proved noncanonical blind spots at specified small parameters;
a representation theorem or countable erodibility restriction remains
needed.

The [previous survival result](temporal-filter-survival.md) explains why
joint histories are worth testing: a four-value unary word distinguishes
a width-sixteen quiet cycle that passes every separate consecutive-triple
test forever. It does not establish canonical isolation by that one word
or transfer its finite separation to every width.

## Reproduction

```sh
python -m unittest test_joint_history_windows test_temporal_window_filters test_window_support_closure
python joint_history_audit.py results/joint-history-windows.json
```

The tests compare counts and image projections against complete Catalan
enumeration, including deliberately inconsistent table entries; verify
late carrier rejection; check the h=0 constructor against the existing
static implementation; and compile independent-time predicates into
equivalent joint tables. The audit records round counts, table sizes and
hashes, candidate and gate work, all caps, independent reference work,
and source hashes. The unrestricted subexponential counting goal remains
open.
