# Temporal filter construction has an additive light-cone cost

**Mass refinement.** [Bounding interface mass](mass-bounded-filter-complexity.md)
sharpens the total cost to poly(n,b,h) exp(O(k log(1+n/k))), where
k=min(n,b+h+1). The implementation rejects over-mass contexts before
expanding them. The bounds below remain valid, with sufficient
representation target b+h=o(n). Cone translation similarly makes
static span s=o(n) sufficient.

**Results.** Joint histories of hierarchical block masses and b boundary
cells have an exact root-seeded constructor with total bit cost

    exp(O((b+h+1) log(n+1))),                              (1)

where the observed inverse-sweep times are 0,...,h. The exponent is
additive in boundary span and horizon. Block lengths and tree depth do
not enter it. This includes synthesis, exact set counting, terminal-one
counting, and invariant closure. Canonical representability with
b+h=o(n) would give the desired counter with the mass refinement; that promise remains open.

There is also a simplification of the earlier joint-window approach.
Any invariant domain represented by forward space-time windows of spatial
span w and horizon h is representable by **static** windows of span

    s=min(n,w+2h).                                        (2)

The least root-containing invariant static domain at span s is contained
in the least joint-window domain. Thus the existing static constructor
already gives an additive-cost route when w+h=o(n), using the mass refinement. The older
w(h+1) area condition is sufficient but unnecessarily restrictive.

Temporal correlations improve finite tree domains, but the known quiet
cycle survives substantial choices. On trees built from balanced
sixteen-cell blocks, b=1 and h=13 still force at least 2^(n/16)
noncanonical states in every represented invariant domain containing
the root. These witnesses are nonerodible. No unrestricted subexponential
algorithm or canonical representation bound is proved.

## 1. Joint histories of tree features

Fix an ordered binary interval tree. At an internal node [l,r), split
at m, the static feature records

    (mass on [l,m), mass on [m,r), first b cells, last b cells).

Boundary words are truncated to the node length. Leaves record their
one occupancy. Write g_v for these features and I=A^-1. The temporal
feature is one complete word

    H_v(x)=(g_v(x),g_v(Ix),...,g_v(I^h x)).                 (3)

Give each node an allowed table T_v and define

    D(T)={x in C_n: H_v(x) in T_v for every node v}.        (4)

The whole word at a node must match one allowed history. Matching its
times separately would lose the correlations being investigated.
Different nodes can still use different allowed words.

The [static hierarchical constructor](hierarchical-mass-filters.md)
is the h=0 case. The temporal constructor is implemented in
[temporal_tree_filters.py](temporal_tree_filters.py).

## 2. Mass conservation reduces histories to initial cut cones

The inverse sweep is the exact radius-one rule

    f_i=x_i[x_(i+1)=0]-[x_i>0],
    (Ix)_i=x_i+f_(i-1)-f_i,

with zero outside fluxes. A block mass changes only by its two boundary
fluxes. Consequently the feature history (3) is determined by:

- the two initial child masses;
- the initial cells within distance h of the middle cut;
- the initial cones of the b observed cells at either outside boundary.

The middle strip has at most 2h cells. Each outside strip has at most
b+2h cells, including its external context. Their union has at most
2b+6h cells; overlaps and physical walls only reduce the number.

Thus an internal node has at most

    (n+1)^(2+2b+6h)                                      (5)

realizable history words, despite their longer written format. A leaf
history is determined by at most 2h+1 initial cells. This is the reason
the construction bound can be additive: the observed time layers are
not independent degrees of freedom.

To project I(D), use H=h+1 inverse steps and retain k=b+H input cells at
each end of a subtree. Along with these words retain its total mass and
maximum prefix deficit

    d(z)=max(0,max_j(j-sum(z[:j]))).

Mass and deficit compose exactly:

    m(uv)=m(u)+m(v),
    d(uv)=max(d(u),len(u)-m(u)+d(v)).                      (6)

The two outside context words have lengths min(H,l) and min(H,n-r).
These words and the child summaries contain every initial cell required
by the three cut cones. Replay the local rule only where the complete
neighborhood is known; shrink the known region by one cell per step.
Physical walls supply zero flux. Updating the two child masses from
the cut fluxes produces features at times 0,...,h+1 exactly.

## 3. Context-conditioned counts, with no multiple counting

Memoize a subtree calculation by its node and two outside context words.
At a split, hypothesize the last H cells of the left child and the first
H cells of the right child, truncated to their lengths. These determine
the children's outside contexts, concatenating the parent's context when
a child is shorter than H.

For each pair of child summaries:

1. Check that their actual boundary words equal the hypothesized words.
2. Combine mass, deficit, and retained boundaries by (6).
3. Evaluate the node's history from its initial cones.
4. Require times 0,...,h to belong to the node's allowed table.
5. Multiply the child counts and attach times 1,...,h+1 as the image tag.

Each accepted input has exactly one split-word hypothesis at each node.
Therefore the recursion counts words, not histories or context guesses.
At the root the outside contexts are empty; keep exactly mass n and
deficit zero. The terminal-one count uses the original input's last cell.

A downward pass visits only edges that can extend to a valid root.
It collects precisely the feature projections of I(D). A dead subtree
history cannot contribute an image tag. Conversely, substituting another
subtree realization with the same summary and context preserves every
ancestor constraint; each live edge has a valid full extension.

The implementation first constructs a necessary static support diagram
from the time-zero rows of the supplied tables. It removes combinations
that cannot extend to a Catalan state, and generates split words only
from the remaining compatible pairs. Boundary indexes avoid repeatedly
scanning mismatched summaries. This pruning is constructed and charged;
it is not a positive dataset or an orbit oracle.

## 4. Closure and bit complexity

Put R=n+1 and H=h+1. A summary has O(b+H) bounded integer coordinates.
There are at most R^(2H) outside contexts per node, at most R^(2H)
split-word hypotheses, and R^O(b+H) child-summary pairs. Local cone
replays use polynomial work in n,b,h per pair.

Counts have O(n) bits: even all words of length and mass at most n
number at most binomial(2n,n). Deterministic dictionary lookup and
straightforward integer arithmetic preserve an R^O(b+h+1) bound.
For arbitrary supplied tables, their input-reading cost is additional;
their entries need not all be realizable histories.

For root-seeded construction, every entry is realizable. Start with the
histories of R_n and repeatedly add the projections of I(D(T)).
By (5), at most O(n R^(2+2b+6h)) entries can ever be added. Every
nonterminal round adds one, proving (1) for the complete constructor.
Seed histories, image projections, closure rounds and bit arithmetic
are all included.

At completion I(D)=D because I is a permutation of the finite Catalan
domain. Hence D is also A-invariant and contains the full root orbit.
The usual monotone-closure induction proves it is the least invariant
domain of the form (4) containing R_n. If that orbit is representable,
the result is exactly the orbit and its two counts determine the pulse
answer, with n=1 handled directly.

An independent bound U>=p_n rejects a parameter choice as soon as the
forced current domain exceeds U. Exhausting the explicit work cap is
instead inconclusive.

## 5. Joint windows reduce to static windows

Let a supplied forward joint-window predicate define D by checking the
values of (x,Ax,...,A^h x) on each consecutive spatial window of width w.
Set y=A^h x. Reversing each allowed history gives a predicate on

    (y,Iy,...,I^h y).

For a window [i,i+w), all these values depend only on y inside

    [max(0,i-h), min(n,i+w+h)).                            (7)

This follows from the inverse rule's radius-one dependence cone. The
shorter boundary cones can each be assigned to a containing static
window of length s=min(n,w+2h). Conjoin all the conditions assigned to
each such window. The resulting static domain is exactly

    C=A^h D.                                              (8)

No invariance is assumed in (8). A direct compiler enumerates the
bounded static-window words, replays their local cones, and constructs
the allowed tables. Its work is input reading plus a polynomial factor
in n,w,h times exp(O(s log(n+1))). In the sublinear-horizon regime this
has the asserted additive exponential bound.
The [implementation](window_cone_compilation.py) embeds a candidate word
in a zero-filled full vector for the replay; (7) proves that these
outside values cannot affect an assigned observation.

Cardinality is preserved by (8). For the original terminal count, test

    (I^h y)_(n-1)=1,

which depends only on the last min(n,h+1) cells of y. Filtering the last
static table by this additional predicate gives the original count.
Using y's terminal bit instead would be wrong: A(1111)=2020 is an
explicit regression case.

If D is invariant, (8) gives C=D. Therefore every invariant joint-window
domain is static-window representable at span s. In particular, if J_w,h
is the least root-containing invariant joint-window domain and S_s is
the least static domain, then

    O_n subset S_s subset J_w,h.                          (9)

The root-only static constructor needs no supplied joint tables to use
this conclusion. A proof that w+h=o(n) suffices for canonical joint
windows would therefore yield a subexponential algorithm automatically.

There is also an exact representability statement: for any invariant
domain, its minimum static window span equals the minimum of
min(n,w+2h) over all its joint-window representations. One inequality
is the cone construction; the other uses h=0. This identifies the
remaining local-window question as a static-span question.

## 6. Temporal quiet-cycle certificates still give infinite obstructions

Let C_t be the sixteen-cell, period-34 quiet cycle and
B_s=A_16^s(1^16), 0<=s<=178, from the existing finite certificate.
All C_t end in two zeros, and B_s has terminal zero for 1<=s<=178.
Therefore, at width 16q,

    A_(16q)^s(1^(16q))=B_s^q,        0<=s<=178.

For each row below, a finite certificate chooses a quiet seed phase
and, at every node of the balanced sixteen-cell tree, one canonical
phase s>=h matching the complete inverse feature history. That is,
every observed time uses the same s at that node. The certificate is in
[temporal_tree_obstruction.py](temporal_tree_obstruction.py).

| b | h | Seed phase | Independent choices per block after closure |
| --- | ---: | ---: | ---: |
| 0 | 13 | 15 | 34 |
| 1 | 13 | 15 | 2 |
| 2 | 13 | 15 | 1 |
| 2 | 11 | 13 | 2 |
| 3 | 7 | 7 | 1 |
| 3 | 6 | 6 | 2 |
| 4 | 6 | 6 | 1 |
| 4 | 4 | 4 | 2 |
| 5 | 2 | 9 | 1 |

Join q copies of that base tree by any ordered outer tree. At nodes
above the blocks, child masses equal their widths at every time.
The base-root certificate supplies the boundary histories. Thus the
uniform repeated seed is accepted by every sound table at width 16q.
It is noncanonical, so each displayed parameter choice fails exact
representability for every q, including q=1.

If the represented domain is invariant, it contains all uniform quiet
phases. Choose a group G whose first/last b cells have identical histories
through time h. Independent block phases from G preserve every ancestor
feature and every internal feature is supplied by a uniform phase.
Consequently the closed domain contains |G|^q noncanonical states.

For b=1,h=13, G={8,22}, proving a lower bound 2^q. For b=0,h=13,
all 34 phases are independent. The rows with one choice still give a
noncanonical seed and its uniform orbit, but no exponential product
bound is asserted from that group.

These are certified failures, not optimal parameter thresholds.
The witnesses never have terminal one and are nonerodible. At width
above sixteen they also miss the sixteen-zero suspension. Larger
boundary/horizon choices, other tree layouts, an efficiently countable
erodibility restriction, and other feature families remain open.

## 7. Audit and research consequence

The [saved audit](results/temporal-tree-filters.json) has 26 temporal-tree
construction profiles: 23 complete and 16 match the independently
computed canonical count. Some improvements are:

| n | b | h | Static tree domain | Temporal tree domain | p_n |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5 | 0 | 1 | 42 | 13 | 13 |
| 6 | 1 | 1 | 84 | 14 | 14 |
| 7 | 1 | 1 | 258 | 69 | 28 |
| 8 | 0 | 1 | 1430 | 300 | 30 |
| 8 | 1 | 1 | 300 | 196 | 30 |
| 8 | 2 | 1 | 300 | 196 | 30 |

Four further choices are rejected without traversing their root cycles:
(n,b,h)=(17,0,1),(17,1,1),(17,2,1),(20,0,1). They force respectively
714,834,596,7358 states against certified upper bounds 467,467,467,6552.
The (20,1,1) check and other capped profiles are inconclusive.

All seven cone-dominance comparisons complete. Examples include:

| n | w | h | Joint-window domain | Static domain at span w+2h |
| --- | ---: | ---: | ---: | ---: |
| 8 | 1 | 2 | 825 | 30 |
| 8 | 3 | 2 | 59 | 30 |
| 10 | 3 | 1 | 3146 | 32 |
| 12 | 4 | 2 | 3576 | 34 |

Eighteen supplied-table translations agree with complete Catalan
enumeration, including the original terminal counts. They examine
2,856 mass-bounded candidate window words and use 18,790 inverse-gate evaluations.
The earlier coordinate-cube enumeration tried 138,965 candidates.
Pruning over-mass contexts also brings (8,1,1) within its three-million
work cap; it previously remained inconclusive at that cap.
Reference cycles at widths 1..12 cost 260 sweeps and 2080 gates and are
used only for labels or the explicitly supplied translation tables.
Root-seeded constructors do not read those cycles. The obstruction
certificate uses 390 separately counted base sweeps.

Sixteen focused tests pass. They check literal cut-cone histories,
complete-domain counts and projections, absence of context multiplicity,
h=0 agreement, least closure, late rejection, caps, terminal readout
after rotation, base temporal certificates, and repeated-block products.
The JSON records per-round work, all caps, table hashes, and thirteen
source hashes.

~~~sh
python -m unittest test_temporal_tree_filters test_temporal_tree_obstruction test_window_cone_compilation
python temporal_tree_audit.py results/temporal-tree-filters.json
~~~

The remaining sufficient targets are b+h=o(n) for temporal trees,
or a sublinear static window span s=o(n). The constructor does not
prove either representation theorem. Its small fixed parameter failures
also do not exclude those asymptotic regimes. Unrestricted subexponential
counting remains open.
