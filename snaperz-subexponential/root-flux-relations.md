# Root-marked arithmetic temporal relations

**Follow-up:** the [temporal-transfer obstruction](temporal-transfer-obstruction.md)
shows that enforcing the complete canonical first-return condition in a
uniform explicit linear transfer requires unit-time dimension at least p_L,
or dimension times maximum polynomial duration degree at least p_L. This
allows signed and finite-field cancellation and needs no state decoder.
The partial relation below remains useful, but completing it while retaining
a small bounded-duration matrix is no longer a surviving acceleration route.

## Outcome

There is a compact arithmetic representation of exponentially many candidate
root histories. The exact constraints from the first two physical gates,
the canonical root, and Catalan feasibility have a rational generating
function represented by a matrix of dimension L-2. Binary matrix powering
counts these candidates modulo any integer in polynomial time in L and
log T, without enumerating T sweep phases.

**The candidates do not enforce the remaining suffix gates.** Even at L=4,
the partial relation accepts spurious primitive return lengths. Therefore
this is a surviving compact relation, not a canonical counting algorithm.
Its missing operation is composition with the complete physical suffix.

A second exact variant induces the dynamics on a section with three zero
coordinates. This gives an arithmetic block map on C_(L-3), but individual
blocks have length at most L+2. Iterating that map remains proportional to
the period up to a polynomial factor. Deeper induction is a separate
construction problem.

## 1. The first column: exact indexing and feasibility

The first occupancy starts at L and decreases by one whenever it is at
least two. At value one it resets to h=b+1, where b is the next cell's
occupancy before the gate. Reaching h=L already forces the entire root,
because total mass is L. A primitive first-column return of duration T
therefore consists of:

* the initial descent L,L-1,...,1;
* intermediate reset cycles h,h-1,...,1;
* the terminal reset to L.

Consequently the intermediate heights are a composition of T-L.
The **raw gate** allows parts in {1,...,L-1}. Catalan feasibility excludes
part one: at a reset the first two coordinates are (1,h-1), whose sum
must be at least two. The Catalan-feasible first-gate series is thus

\[
\frac{z^L}{1-z^2-z^3-\cdots-z^{L-1}}.
\]

This feasibility statement is exact for the first gate alone. Each row can
be completed to a Catalan state while satisfying its prescribed next-cell
payload. It does not enforce that the other gates connect those rows.
For L>=4 the number of these histories grows exponentially with T.
That obstructs literal enumeration, not arbitrary compact relations.

## 2. Complete first-two-gate relation

Use section-entry heights h_i at states

\[
(h_i,0,h_{i+1}-2,\ldots),\qquad h_i\ge2.
\]

One section block has duration h_i. With h=h_i and k=h_{i+1}, the first
two columns are exactly

\[
(x_0,x_1)=
\begin{cases}
(h,0),&s=0,\\
(h-s,k-1),&1\le s<h,\\
(k,0),&s=h.
\end{cases}
\]

At the first sweep, the second gate absorbs its right neighbor k-2;
the next h-2 sweeps pass one unit right; the final sweep has zero incoming
value. Its outgoing temporal flux is the arithmetic word

\[
\boxed{W(h,k)=(2-k,\underbrace{1,\ldots,1}_{h-2},0).}
\]

At a section entry, the first three coordinates have sum h+k-2.
Nonnegative remaining mass and the Catalan three-cell prefix give exactly

\[
\boxed{5\le h+k\le L+2.}
\]

These inequalities are also sufficient for a rowwise Catalan completion
of the entire two-column history. At a section, put the remaining mass
into the fourth cell. At interior times, put all mass not in the first two
cells into the third. The first two gate equations hold independently of
these omitted suffix updates. Width three is the boundary case, where no
remaining mass is needed at section entries.

For a primitive root-marked history, h_0=L, all intermediate heights lie
in {2,...,L-1}, and the implicit last height is L. The displayed inequality
forces the first and last intermediate heights to equal two. Thus the
canonical initial zero suffix is included, not merely a root-shaped label.

### Compact generating function

Index internal heights by h in {2,...,L-1}, and define

\[
P_{hk}=\mathbf1_{5\le h+k\le L+2},\qquad D_{hh}(z)=z^h.
\]

The exact first-two-gate candidate series is

\[
\boxed{R_L(z)=z^{L+2}\left[(I-D(z)P)^{-1}\right]_{2,2}.}
\]

It is represented by a matrix of dimension L-2, regardless of T. The code
also expands each weighted height state into its countdown, producing
O(L^2) ordinary automaton states. Binary matrix powering extracts the
coefficient at T modulo an arbitrary integer with no phase enumeration.
Its worst-case arithmetic cost is O(L^6 log T) using dense products;
the implementation retains sparse rows where possible. Exact coefficients
can themselves require Theta(T) bits, so a logarithmic-time exact-output
claim would be false.

For L=4 the two internal heights are two and three, and matrix inversion
gives

\[
R_4(z)=\frac{z^6(1-z^3)}{1-z^3-z^5}.
\]

It accepts T=6,11,14,16,..., whereas the canonical primitive period is six.
For example h=(4,2,3,2) gives a rowwise Catalan two-gate witness of length
11. Some third-gate updates fail. Compactness has survived; full physical
composition has not yet been achieved.

## 3. A forced alternating reset structure

When h_i=2, the second outgoing flux block contains no middle injections:
W(2,h_{i+1})=(2-h_{i+1},0). The third cell starts at h_{i+1}-2 and is
cleared by the first sweep. Its next sweep also starts at zero, so its
next section value remains zero. Hence

\[
h_i=2\quad\Longrightarrow\quad h_{i+2}=2.
\]

Since h_1=2 at the canonical root, all odd section heights equal two.
This is a necessary consequence of the third gate, not a complete test
for suffix realizability. Grouping sections in pairs gives states

\[
x=(H,0,0,z),\qquad H\ge3,
\]

with duration H+2 between successive paired sections.

## 4. Exact paired arithmetic map

Set m=L-2. The section above is in bijection with C_m under

\[
r=(u,z)\longleftrightarrow x=(u+2,0,0,z).
\]

Here A_k is the original sweep on k coordinates, and
J_k=A_k\circ(x\mapsto x+e_0). Injection powers are evaluated by the
already-proved saturation identity in `weighted_return.py`.
Compute

\[
(v,w)=A_mJ_m^u(0,A_{m-1}z).
\]

Then the complete induced permutation and sweep weight are

\[
\boxed{B_m(u,z)=(v,A_{m-1}^2w),\qquad \omega(u,z)=u+4.}
\]

This follows by composing two exact weighted section returns. During the
first section block the second coordinate is positive at all interior
times. At its endpoint the prefix is (2,0,v), and Catalan feasibility
forces v>=1. The following two sweeps reach the paired section. Thus
u+4 is its first-return duration, not just a known return multiple.

The construction uses O(m^2) gate work for each block, independently of
the magnitude of u except integer arithmetic. The induced permutation
does not automatically identify with a power of A_m: B_3 has a two-cycle
containing (3,0,0), whereas A_3 is a single five-cycle.

### The additional invariant zero

For an input r=(u,0,w) with u>=2, the injected vector begins
(0,0,A w). After at least two injections its first coordinate is one and
its second is positive. The final A therefore produces (v,0,...) with
v>=2, and the trailing A^2 preserves that zero. Thus

\[
\{(u,0,w):u\ge2\}
\]

is invariant under B_m. It contains the canonical root for L>=4. Its
states are in bijection with C_(L-3) by (u,0,w) -> (u-1,w). Equivalently,
the physical invariant section has prefix (H,0,0,0), H>=4. The code exposes
this strengthened map as `triple_return`, with sweep weight s_0+5.

For canonical mass L every paired block has duration at most L+2. An
implementation which explicitly constructs K such blocks has therefore

\[
p_L\le(L+2)K.
\]

This fixed-depth induction alone cannot yield subexponential work on an
exponential-period family. A deeper arithmetic constructor must account
for the cost of building its nested blocks and for the transformed map.

## Validation

The 44 tests independently check raw reset indexing, the exact two-gate
equations and Catalan completions, matrix counts against exhaustive small
height histories, and the explicit spurious root length at L=4. They
check the paired first-return map and the extra-zero invariant on every
Catalan state through reduced width seven, and compare complete canonical
periods through L=20 with literal sweeps.

```
.venv/bin/python -m pytest -q test_root_flux_relations.py
```

The audit in `results/root-flux-relations.json` records exact and modular
partial-relation counts, complete bounded paired counts, and block limits.

The follow-up counter includes random access inside a paired block and
midpoint recovery in a second pass. The complete hard-case audit in
`results/arithmetic-flux-canonical-complete.jsonl` checks every physical
sweep independently, including the first return and midpoint:

| L | Primitive period | Physical pulses | Paired blocks in one lap |
|---:|---:|---:|---:|
| 31 | 115318 | 115288 | 13776 |
| 35 | 201661 | 201627 | 24080 |
| 50 | 439822 | 439773 | 52416 |

The midpoint pass constructs another 6888, 0, and 26206 paired blocks,
respectively. These completed counts validate the arithmetic map. They
also show its limited compression: about 8.37--8.39 sweeps per explicit
period block in these cases. They are not new subexponential bounds.

    .venv/bin/python arithmetic_flux_benchmark.py > results/arithmetic-flux-canonical-complete.jsonl
