# A root-seeded constructor for distant-coordinate filters with small tree bags

**Constructive theorem.** Specify coordinate scopes S_1,...,S_M and a
tree decomposition covering both those scopes and the physical coordinate
path. Let k be its maximum bag size and L its number of bags. Then the
least invariant represented domain containing R_n can be constructed and
its two required static counts evaluated in

    poly(n,M,L) exp(O(k log(1+n/k)))                               (1)

bit operations and space. No canonical orbit or allowed-value tables are
supplied. A feature may record raw occupancies on its scope, or the
stronger pairs

    z_i(x) = (x_i,s_i(x)),     s_i(x)=sum_(j=0)^i x_j.             (2)

If the canonical orbit is representable on the supplied scopes, the
constructed domain is exactly that orbit. Therefore a uniformly
constructible family with polynomial M,L and **k=o(n)** would give the
requested subexponential pulse counter. The scope/decomposition discovery
cost is not hidden: the algorithm here takes them as input. No such
canonical representation theorem has been established.

This extends the static-window mechanism to distant coordinates whose
constraint graph has small separators. It also admits selected global
prefix masses, or equivalently path heights s_i-i-1. Long distances alone
do not increase k. Conversely, low arity alone does not bound k: the
complete graph of pair scopes has large bags.

There is a complementary [infinite obstruction](sparse-triple-obstruction.md):
even every triple of augmented coordinates together misses an explicit
foreign state at widths 16q. The constructor can use scopes of four or
more positions, which lie outside that obstruction. The witnesses are
nonerodible and miss I_16 above width sixteen. The
[recombination certificates](scope-recombination.md) additionally give
finite bounds against every exact layout, including six-coordinate bag
lower bounds inside the erodible suspension. Neither result proves an
asymptotically growing bound on the necessary k.

## 1. Exact representation and decomposition inputs

For each scope S, give a table T_S of allowed feature tuples. Define

    D(T) = {x in C_n : feature_S(x) in T_S for every S}.           (3)

Tables may be arbitrary and depend on n and the coordinate positions.
There is no conservation requirement on individual feature values.
Any sound Boolean predicate on the same feature tuple is a table of
this kind.

The supplied decomposition is a tree of bags B_v subset {0,...,n-1},
with three requirements:

1. Every scope S is contained in some bag.
2. Every neighboring pair {i-1,i} is contained in some bag.
3. Bags containing any fixed coordinate form a nonempty connected subtree.

The implementation validates these conditions and the tree structure.
In standard terminology this is a tree decomposition of the graph
formed by the physical path and a clique on every scope; its width is
k-1. One may strengthen the feature family to all full bags, so M need
not exceed L for the sufficient representation theorem. The predefined
path, fan, mirror, and balanced layouts use their full bags as scopes.

For example, nested mirror pairs {i,n-1-i}, the physical path, and
appropriate triangulation edges admit bags of size three. Their scope
diameters grow with n, while k remains three. The code supplies and
checks such decompositions rather than assuming a graph-width oracle.

## 2. Prefix masses enforce Catalan validity exactly

Treat each position as the variable (x_i,s_i), with values in {0,...,n}.
Its constraints are

    s_0=x_0,
    s_i=s_(i-1)+x_i,       i>=1,
    s_i>=i+1,
    s_(n-1)=n.                                                  (4)

For every Catalan word x there is exactly one s satisfying (4), and
conversely (4) defines exactly the Catalan domain. These variables do
not introduce counting multiplicity. Each relation in (4) is contained
in a bag by the path-edge requirement.

Within a bag, sort the observed coordinates. In addition to their
occupancies, use the total unobserved mass in the gap before each
observed coordinate. If the previous observed coordinate has prefix
mass a, a gap has mass u, and the new occupancy is v, its prefix mass
is a+u+v. A zero-length gap must have u=0. All occupancies and gap masses
are nonnegative and their combined mass is the last observed prefix
mass, at most n.

This gives an injective encoding of every bag assignment by at most
2|B_v| nonnegative integers of total mass at most n. Necessary Catalan
conditions inside gaps, coordinate-domain bounds, input-table prefixes,
and unary path support prune candidates further. The generator visits
bounded-mass candidates directly; it does not enumerate an unrestricted
coordinate cube first.

The unary support pass is itself exact for the projected one-position
constraints: propagate reachable prefix masses forward, then discard
pairs that cannot reach final mass n. It is polynomial work performed
inside each projection call, not a supplied dataset.

## 3. Count a tree of compatible bag assignments

For each bag assignment satisfying its local constraints, multiply
the messages from its children at the shared-coordinate values. Sum
over bag assignments having the same parent-separator values. The
running-intersection condition ensures that variables shared between
different subtrees also occur in their connecting separators.

Thus each compatible collection of bag assignments gives one global
assignment, and every valid global assignment gives one collection.
No bag multiplicity or unknown gap composition is counted as an
additional state. Gap totals are determined by the bag's x,s values;
the actual missing coordinates are assigned in the other bags.

Two message channels give |D| and its terminal-one count. The second
imposes x_(n-1)=1 at one chosen owner bag. Elsewhere it follows the
same recurrence. This applies the terminal condition exactly once,
even when the last coordinate occurs in many bags.

After counting, a downward pass retains exactly those positive-weight
bag assignments whose separator agrees with a globally live parent.
Every retained assignment has a complete accepted-state witness.
This coaccessibility step is required for sound image projection.

## 4. Inverse images need only one-neighbor bag expansion

The inverse sweep has the established local flux formula

    f_i(x)=x_i [x_(i+1)=0]-[x_i>0],       0<=i<n-1,
    f_(-1)=f_(n-1)=0,
    (I x)_i=x_i+f_(i-1)-f_i,              I=A^-1.                (5)

Summing (5) gives the useful global-feature update

    s_i(I x)=s_i(x)-f_i(x).                                     (6)

So both parts of z_i(Ix) are determined by z_i(x) and neighboring
occupancies. No long forward sweep is represented as a universal table.

Expand every original bag B to

    B^+ = union_(i in B) {i-1,i,i+1} intersect {0,...,n-1}.       (7)

Every expanded bag has size at most 3k, and the expanded bags still
form a valid decomposition. To prove the latter, let T_i be the
connected subtree of original bags containing coordinate i. In the
expanded tree the bags containing i form T_(i-1) union T_i union
T_(i+1). Each neighboring subtree intersects T_i, because the original
decomposition covers the physical path edges. Their union is connected.
Physical end coordinates simply omit the nonexistent neighbor.

Every scope S belonged to an original bag, so its entire one-neighbor
set belongs to that expanded bag. On the coaccessible assignments of
an owner bag, evaluate (5)--(6) and collect the image feature tuples.
This yields exactly alpha_S(I(D)) for every scope simultaneously.
Contained adjacent bags may be contracted to reduce work; this does
not alter the represented constraints or the decomposition properties.

## 5. Include synthesis and bit costs

Let B(n,r)=binomial(n+r,r), the number of nonnegative r-tuples with
total mass at most n. A realized augmented feature on a scope of size
at most k has at most B(n,2k) possible values, by the gap encoding.
The raw-occupancy case has the smaller bound B(n,k).

Start at the root projections and repeat

    T^(0)=alpha({R_n}),
    T^(r+1)=T^(r) union alpha(I(D(T^(r)))).                       (8)

Every stored row has a real Catalan witness. Therefore at most
M B(n,2k) productive rounds occur. At termination I(D) subset D;
since I permutes the finite Catalan domain, equality holds. The domain
contains the root and its whole canonical orbit.

For any represented invariant E containing the root, induction in
(8) gives D(T^(r)) subset E. Thus the limit is the least such domain.
It equals O_n if and only if O_n is represented by the supplied scopes.
Completion alone does not certify that last condition.

An expanded bag has at most 3k coordinates, so its candidate assignments
number at most B(n,6k). Partial generation, rejected trials, table
lookups, tree messages, arithmetic, and image evaluation contribute
polynomial factors in n,M,L. Intermediate message counts have
O(n log(n+1)) bits: they count assignments to subsets of the 2n bounded
variables x_i,s_i. The final count is smaller than 4^n.

Combining all rounds gives the sufficient upper bound

    poly(n,M,L) [B(n,2k) B(n,6k)]^O(1)
      = poly(n,M,L) exp(O(k log(1+n/k))),                         (9)

for 1<=k<=n. Reading arbitrary externally supplied tables must be added
for a standalone projection call; the root-seeded construction has
only the realized rows counted above. All loop and table costs are
included. When k=o(n), k log(1+n/k)=o(n), proving (1).

Under canonical representability, let p=|D| and M_1=#{x in D:x_(n-1)=1}.
The established section identity gives epsilon=M_1 mod 2 and
T=(1+epsilon)p-n+1 for n>=2, with the usual width-one exception.
Without the promise the code returns invariant-domain counts and does
not report a canonical pulse answer.

## 6. Scope of the progress

This is a constructive theorem for a broader class than consecutive
windows. It explains why a negative requiring a long window can still
be rejected by a few well-chosen distant coordinates without forcing
large counting memory. The graph of **all chosen scopes together** must
have small bags; checking each scope's arity separately is insufficient.

The remaining structural task is a canonical representation with k=o(n)
and a controlled way of choosing its scopes/decomposition, or an
infinite obstruction for richer scope classes. The new all-pair theorem
rules out using only pairs of augmented coordinates on the full domain.
Its nonerodible witnesses do not settle the erodible suspension problem.

[sparse_scope_filters.py](sparse_scope_filters.py) implements the
constructor. Eleven focused tests compare arbitrary supplied tables and
least closures with full Catalan enumeration, verify prefix-mass image
updates, check full-domain counting without multiplicity, validate
neighbor expansion, and exercise invalid decompositions and caps.
Full-state scopes are an exact but unaccelerated control. The broader
goal remains open.

## 7. Finite audit and feature-selection evidence

The [saved audit](results/sparse-scope-filters.json) contains 96 constructor
profiles at widths 1 through 12, using four explicit layouts in both
feature modes. Eighty-three complete; forty-five equal the independently
computed canonical count. Most exact cases are small widths. Examples:

| n | Layout | Raw occupancies | Occupancies plus prefix masses | p_n |
|---:|:---|---:|---:|---:|
| 6 | mirror | 21 | 14 | 14 |
| 7 | mirror | 98 | 28 | 28 |
| 8 | fan | 52 | 44 | 30 |
| 10 | fan | 230 | 180 | 32 |
| 12 | path | 208012 | 20592 | 34 |
| 12 | fan | capped | 836 | 34 |

The reference labels cost 260 literal sweeps and 2080 gates. They are
not inputs to the constructors. Sixteen additional tests use the proved
suspension upper bound, without traversing those canonical orbits.
Ten force domains above the bound: fan and mirror in both modes, and
balanced with prefix masses, each at n=17 and n=20. The other six hit
their explicit work caps and are inconclusive. These reject the specific
layouts, not all decompositions of the same bag size.

The [minimum-arity diagnostic](sparse_rejection.py) separately reads
complete positive sets and finds the smallest coordinate subset whose
joint values reject a supplied negative. It searches all smaller arities
exhaustively using phase bitsets. Each completed lower-arity search has
a hash of a matching canonical phase for every scope. A cap never
reports an exact minimum.

For the previously certified maximal-span witnesses:

| n | Minimum consecutive span of O_n | Minimum raw-coordinate arity rejecting this witness | Minimum augmented-coordinate arity rejecting this witness |
|---:|---:|---:|---:|
| 13 | 11 | 2 | 2 |
| 19 | 17 | 3 | 3 |
| 27 | 25 | 3 | 3 |
| 32 | 29 | 2 | 2 |
| 34 | 26 | 3 | 3 |
| 40 | 34 | 2 | 2 |
| 50 | 45 | 4 | 4 |
| 69 | 65 | 4 | 3 |

At width 69, zero-based coordinates (2,20,32,67) reject the witness
using occupancies; (2,32,66) suffice using z_i. Every raw triple still
has a canonical match. Every augmented pair also has a canonical match.
This witness is erodible and lies in I_16, so those two finite lower
bounds survive the combined promise. At width 50 the selected witness
needs four positions in either mode, but is nonerodible.

These are minimum arities for the selected individual negatives, not
upper bounds for a complete canonical representation. In particular,
separating each example cheaply does not prove that the union of all
needed scopes has small graph width.

The sixteen rejection diagnostics pay for 1,608,648 reference sweeps
and 99,558,190 local gates, reuse each lap for the two feature modes,
and perform 104,125 scope checks. Mask construction reports 202,333,676
coordinate comparisons. These named counters are not total instruction
counts: validation, positive-label verification, and bitset arithmetic
are additional explicitly orbit-sized diagnostic work. No subexponential
construction claim is made for the learned scopes.

All seventeen new focused tests pass: eleven for the constructor, four
for the infinite pair obstruction, and two for minimum-arity diagnostics.
The constructor controls include independent per-scope tables, impossible
rows, and a genuinely branched separator join checked against all
width-ten Catalan states. The artifacts record source hashes, the input
witness-artifact hash, caps, per-round work, and final table hashes.

```sh
python -m unittest test_sparse_scope_filters test_sparse_pair_obstruction test_sparse_rejection
python sparse_scope_audit.py results/sparse-scope-filters.json
```
