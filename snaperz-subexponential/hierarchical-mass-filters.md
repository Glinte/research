# Hierarchical mass filters: an exact constructor and an infinite blind spot

**Sharper bound.** The [mass-sensitive analysis](mass-bounded-filter-complexity.md)
improves the cost to poly(n,b) exp(O(k log(1+n/k))) for k=min(n,b+1).
Thus b=o(n) is sufficient under canonical representability on a supplied
tree. The original estimates below remain valid upper bounds.

**Results.** Nested block masses and short boundary words admit an exact
root-seeded invariant-domain constructor with bit cost

    exp(O((b+1) log(n+1))),                                (1)

where b is the number of cells retained at each end of a block. For fixed
b this is polynomial. The blocks may span the entire sequence and the
ordered binary tree may have arbitrary depth. No root orbit is supplied.

The same investigation gives an obstruction. At every width n=16q,
a noncanonical state passes **every sound static test of the two masses
in adjacent intervals**, at every placement of the intervals. Thus even
using all such features, or randomly chaining them, cannot give exact
canonical membership.

For trees formed by joining balanced sixteen-cell subtrees, retaining
b<=5 boundary cells still cannot isolate the root orbit. Invariance
forces exponentially many noncanonical states: at least 2^q even for
b=5, and 34^q for mass-only filters. These witnesses are nonerodible and,
at widths above sixteen, miss the sixteen-zero suspension. The results
do not exclude adding those promises, larger boundary words, joint
temporal features, or counting and subtracting a characterized false set.

The constructor is [hierarchical_mass_filters.py](hierarchical_mass_filters.py).
The finite certificates and repeated-block lift are in
[hierarchical_filter_obstruction.py](hierarchical_filter_obstruction.py).
This is a counting interface for a weaker representation, not a universal
exchange table and not yet a subexponential canonical counter.

## 1. The represented sets

Choose an ordered binary tree on the n physical coordinates. Each node
is an interval [l,r); its two children partition it at m. At an internal
node define the feature

    (sum(x[l:m]), sum(x[m:r]),
     first min(b,r-l) cells, last min(b,r-l) cells).        (2)

A leaf records its one occupancy. Give each node v an arbitrary allowed
table T_v. The represented domain is

    D(T)={x in C_n: every node feature belongs to T_v}.     (3)

These are allowed-value filters, not conserved quantities. Different
nodes may match different canonical states. Boundary words retain
order; masses connect the two children over arbitrarily long distances.

The root and its orbit lie in C_n. Exact canonical representability
means there are tables T with D(T)=O_n. A completed invariant superset
does not establish that condition.

## 2. Count blocks by mass, prefix deficit, and boundary cells

The maximum prefix deficit of a block z of length l is

    d(z)=max(0, max_(1<=j<=l)(j-sum(z[:j]))).

A complete state is Catalan exactly when its total mass is n and its
deficit is zero. A block summary retains

    (mass, deficit, first b+1 cells, last b+1 cells).       (4)

Short words overlap as necessary; they are not padded. For adjacent
blocks u,v,

    mass(uv)=mass(u)+mass(v),
    d(uv)=max(d(u), len(u)-mass(u)+d(v)).                  (5)

The boundary words follow by concatenation and truncation. The two child
masses and the parent's boundary words determine its feature (2).

At a leaf, enumerate its allowed occupancies. At an internal node,
combine child summaries, reject total mass above n, and check the
parent's allowed table. Counts multiply across the two children and add
when different pairs give the same parent summary. Each word has a
unique decomposition, so there is no multiple counting.

At the root retain only mass n, deficit zero. Summing their counts gives
|D(T)|; restricting the last input occupancy to one gives its terminal-one
count. The latter is needed for the eventual canonical pulse formula.

## 3. Inverse images need only boundary fluxes

Use I=A^-1. The proved [local inverse rule](physical-power-rank.md#1-the-inverse-sweep-is-already-a-local-cellular-rule)
is

    f_i=x_i [x_(i+1)=0]-[x_i>0],
    (Ix)_i=x_i+f_(i-1)-f_i,                               (6)

with both outside boundary fluxes zero. Therefore

    mass((Ix)[l:r])=mass(x[l:r])+f_(l-1)-f_(r-1).          (7)

For two children, their image masses use only the outside fluxes and
the shared middle flux. The b output boundary cells use only the b+1
input boundary cells in (4), together with the immediately outside input
cell on each side. Terminal walls are represented separately and give
zero flux.

The bottom-up count diagram records every accepted child-summary pair
for each parent summary. A second, top-down pass starts at the valid
root summaries. Its contexts are

    (summary, outside-left occupancy, outside-right occupancy).

For every coaccessible child pair, pass the right child's first cell as
the left child's right context, and the left child's last cell as the
right child's left context. Equations (6)-(7) give the exact image feature
at the parent. Leaves use (6) directly.

This collects precisely the node-feature projections of I(D(T)). To see
why coaccessibility is sufficient, replace a subtree realization by
another with the same summary. Every ancestor's input feature, mass,
deficit, and retained boundary cells remain unchanged. Thus each recorded
combination in a live context has a complete Catalan extension. Conversely
every accepted full input induces one of these contexts at every node.
Input words with a late root rejection contribute no image feature.

This is where the weaker projection avoids the preceding universal
section-table obstruction: the algorithm does not retain an arbitrary
long transition relation or exchange endpoint. It computes the specific
local inverse-image summaries needed by the filters.

## 4. Uniform construction, with all work included

Seed the tables with the features of R_n and repeat

    T <- T union alpha(I(D(T))),                           (8)

where alpha takes all node projections. All feature coordinates range
from zero to n. With R=n+1:

- There are O(n R^(2b+2)) possible table entries.
- A subtree has at most R^(2b+4) summaries.
- There are at most R^(4b+8) candidate child-summary pairs per node.
- An edge has at most O(R^2) outside-neighbor contexts.

These are generous bounds; actual sparse tables are smaller. Counts
have O(n) bits: a block has length and total mass at most n, so even
all its unconstrained words number at most binomial(2n,n). Straightforward
integer multiplication, comparison, and dictionary work therefore
preserve the bound (1). Each nonterminal round adds a new feature entry,
so the number of rounds is included in that bound. Space has the same
form. No restriction on tree depth is used.

At completion, I(D) is contained in D. Since I is a permutation of C_n,
this is equality and D is also A-invariant. The root belongs to D, hence
O_n is contained in D.

Minimality follows inductively: every represented invariant domain
containing R_n contains the current D, and thus contains its inverse
image and all the features added by (8). The completed domain is the
least invariant domain of the form (3) containing the root. Consequently:

> If O_n is representable by these tree features, this constructor
> recovers it exactly and supplies both canonical set counts.

The [static-count identity](canonical-membership-counting.md) then gives
the pulse count from the set size and terminal-one parity; n=1 is handled
directly.

A uniform representation with b=o(n), using the mass bound, and an efficiently supplied
tree, would therefore yield the desired subexponential counter. Fixed b
would give a polynomial counter. Neither representation theorem is
proved; sections 5-6 exclude important small choices.

An independently certified upper bound U>=p_n supplies an early rejection:
if a current domain already has more than U states, no represented
invariant domain containing the root can equal O_n. This is valid before
closure. A work-cap exhaustion instead supplies no representation
conclusion.

## 5. Every static adjacent-mass filter has a common false positive

Let C_t be the certified quiet cycle of length sixteen and period 34
from [the temporal-survival proof](temporal-filter-survival.md).
It starts at

    C_0 = 1^9 || (3,1,3,0,0,0,0).

Every phase ends in two zeros. Let B_s=A_16^s(1^16), 0<=s<=178.
Every B_s for 1<=s<=178 has terminal zero. Thus, at width 16q,

    A_(16q)^s(1^(16q)) = B_s^q,       0<=s<=178.           (9)

At each block boundary the just-updated left terminal cell is zero, so
the boundary gate is inert. This proves (9) by induction.

Use the particular quiet phase

    C_10=(5,1,0,0,0,2,0,0,1,3,1,1,1,1,0,0).

For a sixteen-cell word z write P_z(a)=sum(z[:a]). The finite certificate
checks all 4096 triples (a,b,c) in {0,...,15}^3. For every triple it
supplies an s<=172 with

    (P_C10(b)-P_C10(a), P_C10(c)-P_C10(a))
      = (P_Bs(b)-P_Bs(a), P_Bs(c)-P_Bs(a)).                (10)

The complete witness list is saved in the audit. It is checked using
integer sums and the physical sweep, not statistical similarity.

Now choose arbitrary ordered endpoints 0<=l<=m<=r<=16q. The prefix sum
at position j in a repeated sixteen-cell word is

    16 floor(j/16)+P_z(j mod 16).

Equation (10), at the three endpoint residues, therefore matches both
adjacent masses

    (sum(C_10^q[l:m]), sum(C_10^q[m:r]))

to those of B_s^q for the same s. The second mass is the difference of
the two prefix differences in (10). Repeated endpoint residues and the
global right endpoint are included.

By (9), each matching B_s^q is canonical. Thus any sound test that
depends only on these two masses accepts C_10^q. This holds at every
placement, so any conjunction of such tests accepts it. Every realization
of a sound randomized test accepts it too; chaining does not reduce this
false positive's acceptance probability.

Yet C_10^q lies on the independent-block quiet cycle and never has
terminal one, whereas the canonical orbit contains 1^(16q). It is
noncanonical and nonerodible. This proves the all-width obstruction to
static adjacent-mass filters. Mass-only hierarchical tables on **any**
ordered interval tree are a special case. Adding correlations between
different features, or checking joint histories, is outside the theorem.

## 6. Short boundary words still force exponentially large closed domains

Join any ordered binary tree of q blocks, putting the balanced
sixteen-cell tree inside each block. For b=0,...,5 the finite certificate
supplies a quiet seed whose every base-tree feature occurs among
B_0,...,B_178:

| Boundary span b | Seed phase | Equal-boundary quiet phases G_b | Choices |
| --- | ---: | --- | ---: |
| 0 | 0 | all 34 phases | 34 |
| 1 | 0 | 0,2,6,8,14,16,20,22 | 8 |
| 2 | 0 | 0,6,14,20 | 4 |
| 3 | 0 | 0,6,14,20 | 4 |
| 4 | 0 | 0,14 | 2 |
| 5 | 1 | 1,15 | 2 |

The listed phases in G_b share their first and last b cells. The seed
match phases are at most 77. At nodes above the base blocks, the child
masses are simply their widths, and boundary words lie inside the first
and last blocks. A base-root feature match supplies those words.
Consequently the uniform repeated seed passes every sound tree table.

Let D be any invariant domain described by these features and containing
the canonical orbit. It contains the uniform seed, and hence all 34
uniform quiet phases. Choose each block's phase independently from G_b.
Features inside a block occur in the corresponding uniform quiet phase.
Features above blocks have fixed child masses and the common boundary
words, so they too occur in a uniform phase. All such products belong
to D, giving

    |D outside O_(16q)| >= |G_b|^q >= 2^q.                (11)

The blocks evolve independently forever, so every product is a
nonerodible period-34 state. No assumption about p_n is involved.
For the ordinary balanced tree, this applies when q is a power of two;
the explicitly composed block tree works for every q.

This excludes exact canonical membership in these short-boundary tree
classes and subexponential enumeration of their closed supersets.
Counting the superset can still be polynomial; (11) does not make its
count the canonical period. It also does not exclude a correction that
separately counts all false positives. The witnesses fail erodibility
and, for n>16, the sixteen-zero suspension because their head never
exceeds twelve.

## 7. Audit, tests, and next requirement

The [saved audit](results/hierarchical-mass-filters.json) has 55 constructor
profiles, of which 52 complete and 22 equal the independently checked
canonical count. Reference cycles at widths 1..12 cost 260 sweeps and
2080 gates, separate from construction. Complete small domains are also
checked by 2500 Catalan-state visits, including forward invariance.

Selected balanced-tree results:

| n | b | Completed domain size | Canonical period |
| --- | ---: | ---: | ---: |
| 8 | 0 | 1430 | 30 |
| 8 | 1 or 2 | 300 | 30 |
| 8 | 3 | 30 | 30 |
| 10 | 0 | 16796 | 32 |
| 10 | 2 or 3 | 1881 | 32 |
| 12 | 0 | 208012 | 34 |

Fourteen further choices are rejected without root-cycle traversal,
using the certified suspension upper bound: b=0..5 at n=17, b=0..4 at
n=20, and b=0,1,3 at n=24. For example, n=17,b=5 forces 531 states
against upper bound 467. The n=32 and n=50 boundary-two runs hit their
two-million-work-unit caps and are inconclusive.

The nine focused tests cover complete finite-domain projections and
closures, late rejection, arbitrary tree shapes, terminal counts,
full-boundary controls, caps, all prefix-triple certificates, literal
repetition identities, and independent quiet-phase products. All pass.
The audit stores per-round candidate, context and flux work, table
hashes, the complete base certificates, and eight source hashes.

~~~sh
python -m unittest test_hierarchical_mass_filters test_hierarchical_filter_obstruction
python hierarchical_filter_audit.py results/hierarchical-mass-filters.json
~~~

The new constructive requirement is a canonical representation with
b=o(n), or a richer feature class with equally controlled
image projection. The [temporal extension](temporal-tree-filters.md) now
constructs joint block histories in exp(O((b+h+1) log(n+1))) bit work.
Its mass-refined representation target is b+h=o(n); b=1,h=13 still
has an exponential quiet-product obstruction on the aligned tree.
An efficiently countable erodibility restriction remains open. Static
block masses, even at every scale and placement, are insufficient by
themselves. Unrestricted subexponential counting remains open.
