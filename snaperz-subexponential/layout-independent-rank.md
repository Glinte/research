# Rearranging whole cells or using a tree does not remove exponential rank

**Result.** Universal exact power tables retain exponential linear rank
under **every ordering of the paired physical cells**, and under every
binary tree whose leaves are those cells. The order or tree may be chosen
after the width and power are known. This closes an explicit layout
escape left open by the earlier [fixed-cut physical rank theorem](physical-power-rank.md).

The result applies to a single power k=O(n), and also to an appropriate
dyadic power. It holds over every field, with arbitrary position-dependent
factors and signed coefficients. Every cross input and output in the
rank witness is Catalan with chi=eta=0. **Erodibility is not proved.**

The same conclusion holds for universal exact first-event endpoint
relations, even with their common event time supplied. Those event
outputs all have the simple scalar fibre clock 2k. Thus the result does
not turn endpoint representation hardness into scalar clock hardness.

Here a physical variable is the aligned pair `(input occupancy i, output
occupancy i)`. Arbitrary permutations of these variables and arbitrary
binary trees are allowed. Different nonlinear coordinates, separating
input and output indices into a different grouping, arbitrary bit
interleavings, and input-dependent layouts are outside the theorem.
The later [bit-layout extension](bit-layout-rank.md) covers separate input
and output occupancies and every order/tree of their positional-binary
bits. It also bounds explicit universal contraction interfaces in general
tensor networks. Nonlinear re-encoding and conditional evaluation remain
outside that extension.
The bounds concern explicit exact linear representations and finite
recognizers, not literal evaluation time: every witness can be evaluated
with polynomially many physical gates. Canonical counting remains open.

## 1. A translation crosses every balanced partition of a window

Fix m>=1 and a window W of 2m consecutive physical cells. Split the
window into consecutive halves L and R, each of size m. Let S be an
arbitrary subset of all physical cells satisfying

    2m/3 <= |S intersect W| <= 4m/3.                       (1)

Write l=|S intersect L| and r=|S intersect R|, and s=l+r. Among the m^2
ordered pairs `(i,j)` in L times R, the number on opposite sides of S is

    E=l(m-r)+(m-l)r = ms-2lr
      >= ms-s^2/2 >= 4m^2/9.                              (2)

The first inequality uses lr<=s^2/4; the second follows from (1).
Group these pairs by their positive displacement H=j-i, with
1<=H<=2m-1, and by which side contains i. There are at most
2(2m-1) groups. Some displacement and orientation therefore has

    e >= E / (2(2m-1)) >= 2m^2/(9(2m-1)) > m/9            (3)

crossing pairs. In this group every source cell is on one side, every
destination is on the other, and the pairs are `(i,i+H)` with distinct
sources and destinations. Each pair goes from the first half to the
second half of W. A quadratic search over positions finds such a group;
no enumeration of signatures or physical states is needed.

The cut may be an arbitrary scattered subset. This is the new ingredient:
the hole pattern is chosen after the cut, while the power and window
positions stay fixed for the whole relation.

## 2. Realizing all translations at one fixed power and width

Choose k>=5m+1 and a total width

    n >= 4k+11m+16.

Let L_0=k+3 and a=k+7. The fixed window is

    W={a,...,a+2m-1}.

For the H and e sites selected by section 1, fill a length-m data word
D with twos. At the selected source sites, independently choose two or
three, with **exactly floor(e/2) threes**. The number of signatures is

    B=binomial(e,floor(e/2)) >= 2^e/(e+1).

The constant-weight restriction keeps the mass fixed. For each signature
sigma, start with the active word

    U_sigma = R_4 || 2^L_0 || D_sigma || (2,2,0)^H || 2^L_0,

where 2^L_0 denotes repeated cells, not a power of an integer. Its mass is

    N_0=4k+16+2m+floor(e/2)+4H <= 4k+11m+16 <= n.

Append N_0-|U_sigma| zeros and then n-N_0 ones to obtain x_sigma.
All signatures have the same width n and mass n. They are Catalan:
R_4 is balanced, every later data or hole block has nonnegative prefix
excess, the completion zeros use exactly the accumulated excess, and
the final ones are balanced. The initial R_4 gives chi=eta=0.

The [inverse local rule and separated-hole lemma](physical-power-rank.md#2-separated-holes-carry-data-in-the-opposite-direction)
give exact transport. Each hole moves left, exchanging with a positive
data value; the value loses one for that step and regains it on the next.
Hole spacing three supplies a recovery step between crossings, and
initial data values two and three stay positive throughout. A datum
at position p crosses hole j at time

    t_j=a+m+2j-p.

The latest crossing is at m+2H<=5m-2. The chosen k leaves a recovery
step. Both finite boundaries are more than k cells from the relevant
data region: the left buffer has length k+3, and the final data are
still separated from the right end by 2H+k+3 positive cells. The radius-one
dependence cone therefore agrees with the infinite-background transport
through the required time. Consequently

    (I^k x_sigma)[a+H:a+H+m] = D_sigma.                    (4)

Moreover all signature differences occur only at the moving data labels.
There is no copying of a difference into a nondatum cell: each relevant
branch depends only on the common positivity pattern, and each recovery
restores the value on its label. Outside the data region the compared
states agree. Thus the inputs vary only at the e selected source cells,
and the outputs vary only at their e destinations. This proves the
constancy needed for cross splicing, not just a readout of the data.

All outputs are Catalan and retain both root colors because I permutes
that domain. No assertion about their erasure cores is used.

## 3. Identity submatrices over every field

Let K_-(x,y)=[y=I^k x], and flatten this relation between the paired cells
in S and their complement. For each signature sigma use the S-side of
`(x_sigma,I^k x_sigma)` as a row, and the complement side as a column.

If the data sources are in S, the cross pair of row sigma and column tau
is `(x_sigma,I^k x_tau)`. If the orientation is reversed, it is
`(x_tau,I^k x_sigma)`. In either case **every cross pair** is a complete
promised input and a complete promised output. Since I^k is a permutation,
the relation on these rows and columns is the B-by-B identity matrix.
Therefore

    rank_S K_- >= B >= 2^(m/9)/(m+1).                       (5)

The same bound holds for K_+(x,y)=[y=A^k x], by exchanging input and output
within every paired physical cell. The proof works over every field and
allows arbitrary cancellation. It does not require positive coefficients.

Taking k=5m+1 and m=floor((n-20)/31) gives, for growing n,

    rank >= 2^(n/279-O(log n))

at every cut satisfying (1). No canonical-period growth hypothesis enters
this bound. The elementary transport is evaluated for only linear time.

## 4. Every linear order and every binary tree has such a cut

For any ordering of the n paired physical cells, stop just after m cells
of W have been processed. The processed set satisfies (1), regardless of
where all other variables occur. Thus an exact matrix-product table has
an exponential bond at some cut in **every** such order.

An exact nondeterministic read-once recognizer in any such order also
needs at least B cut states. Select one accepting path for each diagonal
witness. Two paths sharing a cut state could be spliced to accept an
off-diagonal cross pair, which is still inside the promised domain.
Ambiguous acceptance does not evade this argument. Deterministic ordered
decision diagrams are included.

Now let a binary tensor tree have one paired physical cell at each leaf
and internal degree at most three. Give weight one to each of the 2m
leaves in W and zero to the other leaves. There is an edge splitting the
total weight between one third and two thirds. To see this, move to a
weighted centroid, where every incident component has weight at most
half. At a vertex of degree at most three, some component has at least
one third of the total; its incident edge has the required split.
The two-leaf endpoint case is immediate.

Across that edge a tree tensor network of bond dimension D factors the
relation into a sum of D products, one function on each side. Its rank
is at most D, whereas section 3 gives rank at least B. Hence **every
binary tree topology** needs an exponential bond. This includes arbitrary
position-dependent tensors and arbitrary choices of the root of the tree.
It does not assert the same one-edge bound for unbounded-degree stars;
storing an arbitrary large central tensor is a different representation.

Ordinary blocking does not provide an escape either. Group at most
floor(m/3) complete paired cells into each block. In a linear block order,
stop as soon as at least m cells of W have been included; the last block
adds at most m/3, so the cut still satisfies (1). In a binary block tree,
each leaf has window weight at most m/3. A weighted centroid must be
internal, and the same edge argument applies. Thus all these block orders
and block trees also need an exponential bond. This allows arbitrary
local factors within a block; it does not separate or globally re-encode
the original input/output variables.

## 5. Dyadic powers and first-event endpoints

For a dyadic power take

    m=floor((n-24)/51),
    k=the smallest power of two at least 5m+1.

Then k<10m+2 and 4k+11m+16<51m+24<=n. The same argument gives a bond
lower bound 2^(n/459-O(log n)) in every order or binary tree. Thus a
universal exact power-table compiler encounters the obstruction after
only O(log n) squarings even if it chooses a different layout at every
power. Witness selection never assumes that the layout stays fixed
across different powers.

For a first-event relation, apply the established [guard and timer](first-deletion-obstruction.md#1-a-guard-and-timer-with-no-hidden-constructor)
to I^k x_sigma. It has first forward terminal-one event exactly k and
before-deletion endpoint

    (3,1^k,0) || x_sigma || (0) || 1^(k+1).

The input is

    (k+3,0^(k+1)) || I^k x_sigma || (0) || R_(k+1).

The guard adds 2k+4 cells and fixed contexts around the entire inner
construction. The active window becomes the same fixed W shifted by
k+2. Every cross remains valid with the same event time k. Section 3's
identity submatrix therefore persists at **every balanced window cut**.

An outer width N>=6k+11m+20 suffices. Taking k=5m+1 yields the
all-layout bound 2^(N/369-O(log N)); using
m=floor((N-32)/71) and the same dyadic choice yields
2^(N/639-O(log N)). For k>=15 every input is exactly on the certified
sixteen-zero section. Complete erodibility remains unproved.

The endpoint's maximal trailing run is k+1. Its preceding prefix u has
the exact inverse evolution, for 0<=j<=k,

    I^j u=(3+j,1^(k-j),0^(j+1)) || I^j x_sigma || (0).

Both boundary gates are inert: the left guard ends in zero, and the
inner Catalan terminal value is always zero or one. This is the existing
[guarded-event scalar control](physical-event-rank.md#2-why-the-scalar-fibre-clocks-remain-simple).
The prefix therefore has terminal zero at every time needed by the
minimum-clock test, which gives **q=2k for every output**. This explicitly
separates the endpoint-table obstruction from scalar counting.

## 6. Scope and use in the research program

The previous spatial bounds had one natural physical cut. Changing the
linear order or balancing a tree was therefore an unresolved escape.
Here all shifts occur within one fixed power relation, and a cut chosen
by any candidate layout selects a crossing-rich member of that family.
This is stronger than testing a few variable orders or observing poor
compression in a finite orbit table.

The theorem excludes universal exact explicit power/event tables in
these paired whole-cell linear and finite-state representations. It
does not exclude canonical-only or erodible-only tables, nonlinear
implicit evaluation, a different input/output grouping, approximate models,
or direct scalar rules. It supplies no shortcut for the saved long wait.
The input/output grouping escape in ordinary positional binary is closed
by the subsequent [bit-level theorem](bit-layout-rank.md); the other
qualifications remain.
No ETH assumption or exponential canonical-period claim is used.

## 7. Exact finite audits and accounting

The [audit](results/layout-independent-rank.json) checks the combinatorial
selector on every balanced subset of windows with 2,4,...,16 cells:
69,618 cuts in total. All selected oriented groups satisfy e>m/9.
This checks the finite selector; the proof in section 1 supplies the
all-width conclusion.

For windows through eight cells, every balanced cut and every constant-
weight signature is physically evaluated: 240 cuts, 460 signatures,
and 1,000 cross pairs for each of the power and first-event relations.
The inverse outputs are independently replayed with sequential inverse
gates and returned with forward gates. Every first event is checked by
literal forward traversal, without assuming its supplied time. All
cross-spliced inputs and outputs are checked to remain Catalan.

Larger checks use contiguous, alternating, and scattered cuts with the
window's population ranging from one third to two thirds. For example,
at m=36 the audit records:

| Cut | Selected data cells | Proved identity size | Signatures physically replayed |
| --- | ---: | ---: | ---: |
| Contiguous half | 36 | 9,075,135,300 | 8 |
| Alternating cells | 18 | 48,620 | 8 |
| Scattered half | 12 | 924 | 8 |
| Scattered one third | 10 | 252 | 8 |

The large identity sizes follow from the constant-weight construction;
the audit does not claim to enumerate those matrices. Cross splices of
all sampled signatures are checked. Dyadic controls cover requested
widths 128,256,512,1024 for both power and event relations. Arithmetic
parameter selection alone is checked at width 10^30; it retains a
binomial expression instead of trying to print an exponentially long
integer or construct the state.

The physical audit charges 23,146 local-flux constructor sweeps, 23,146
independent inverse sweeps, and 23,146 forward return sweeps. First-event
checks add 22,218 forward sweeps, and scalar-prefix checks add 21,634
inverse sweeps. Flux evaluations, sequential gates, routing comparisons,
written source coordinates, and cross-splice/domain checks are recorded
separately. No prior orbit table or free powered endpoint is used.

Five focused tests include exhaustive small cut selection, literal
evaluation of cross relations, the event/scalar distinction, dyadic
arithmetic, and invalid claims. The constructors and independent gate
checks are in `layout_independent_rank.py` and
`test_layout_independent_rank.py`.

```sh
python -m unittest test_layout_independent_rank
python layout_independent_rank_audit.py results/layout-independent-rank.json
```
