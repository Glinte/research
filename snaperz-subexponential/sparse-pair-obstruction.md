# All static pair filters of occupancies and prefix masses have an infinite blind spot

The [subsequent triple theorem](sparse-triple-obstruction.md) strengthens
this result using a different quiet cycle and a longer initial history.
It retains the same nonerodible-domain limitation. The pair certificate
below remains an independent, shorter witness.

**Theorem.** Put s_i(x)=sum_(j=0)^i x_j and z_i(x)=(x_i,s_i(x)).
For every n=16q, q>=1, there is an explicit noncanonical Catalan state
Y_n such that, for **every pair of positions i,j**, some canonical
state X has

    (z_i(Y_n),z_j(Y_n)) = (z_i(X),z_j(X)).                         (1)

Consequently no conjunction of individually sound static tests depending
on at most two augmented coordinates z_i can recognize the canonical
orbit at those widths. Positions may be arbitrarily distant and the
tests may be arbitrary nonlinear functions, depending also on n,i,j.
This excludes even the complete graph of pair tests, without any
restriction on their number, table size, or construction cost.

It also excludes sound pair tests of raw occupancies, pair tests of
prefix masses, and arbitrary tests of a single interval mass. Random
selection or adaptive chaining of individually sound tests from this
family still accepts Y_n. Combining observations into a new predicate
on more than two positions is outside the theorem.

The witnesses pass the two known root-color restrictions chi=eta=0.
They are **nonerodible**, and for q>1 they lie outside the sixteen-zero
suspension I_16. Thus adding either of those stronger promises escapes
this obstruction. Three-position features, joint temporal tests, other
global summaries, and general scalar counters remain open.

## 1. A finite certificate

Use the established width-sixteen quiet cycle, indexed by

    C_0 = (1,1,1,1,1,1,1,1,1,3,1,3,0,0,0,0),
    C_t = A_16^t C_0.

The finite gate trace verifies:

* Its primitive period is 34.
* Every C_t is Catalan, has mass sixteen, and ends in two zeros.
* Every first coordinate is at most twelve.

Select the eleventh phase:

    C = C_11 = (4,1,1,0,0,1,1,0,4,0,2,0,2,0,0,0).              (2)

Let B_t=A_16^t(1^16), for 0<=t<=178. Every B_t with 1<=t<=178
has terminal zero. For each 0<=a<=b<16, the certificate supplies a
phase t=t(a,b) for which

    (C[a], P_a(C), C[b], P_b(C))
      = (B_t[a], P_a(B_t), B_t[b], P_b(B_t)),                    (3)

where P_a sums coordinates zero through a. The [saved certificate](results/sparse-pair-obstruction.json)
contains all 136 matches, the full B trace, and the quiet cycle. All
matching phases are at most 173. Diagonal pairs a=b are included.

Constructing and checking this finite certificate costs 212 literal
base sweeps, 3180 local gates, and 3937 pair comparisons. It uses an
initial canonical segment, not the full canonical orbit. The
[implementation](sparse_pair_obstruction.py) checks every assertion
and fails if any pair has no match.

## 2. Lift the canonical witnesses to every multiple of sixteen

For a length-sixteen word v write v^q for q concatenated copies.
We claim

    A_(16q)^t(1^(16q)) = B_t^q,            0<=t<=178.            (4)

At t=0 this is the definition. Suppose the input is B_(t-1)^q.
The internal gates of the first block produce B_t. Its final carrier
is zero, so the gate crossing into the next block acts as (0,a)->(0,a).
The next block therefore receives exactly its standalone input and
also produces B_t. Continue through all blocks. This proves (4)
by induction, using the certified zero terminal coordinates.

The all-ones state is canonical: it is A_n^(n-1)R_n. Thus every word
on the right of (4) is a genuine canonical state at width 16q.

## 3. Lift every pair, including pairs crossing many blocks

Set Y_(16q)=C^q. Each block has mass sixteen. At global coordinate
i=16u+a,

    z_i(C^q) = (C[a], 16u+P_a(C)),
    z_i(B_t^q) = (B_t[a], 16u+P_a(B_t)).                         (5)

For coordinates i=16u+a and j=16v+b, choose the certified phase for
the unordered residue pair {a,b}. Equation (3) matches both local
occupancies and both within-block prefix masses. Adding the fixed
offsets 16u and 16v preserves the equalities in (5). This proves (1).
When a=b, the diagonal certificate suffices even if u and v differ.
There is no bound on the separation between i and j.

## 4. Prove the lifted word is foreign

The same inactive-boundary argument applies throughout the quiet cycle:

    A_(16q)^t(C^q) = (C_(11+t mod 34))^q.                       (6)

Thus its first coordinate is always at most twelve. The canonical
root has first coordinate 16q, so this cycle never contains that root.
All states in (6) are Catalan, because concatenating balanced Catalan
blocks preserves every prefix inequality. Hence Y_(16q) is a valid
noncanonical state, proving the theorem without a period-growth
assumption or complexity conjecture.

Its first four coordinates at t=0 are (4,1,1,0), one of the proved
[common root-color patterns](cubic-boolean-invariants.md). The same
two invariant colors therefore agree with the root at every phase.
Its terminal coordinate is always zero, so erasure never starts and
its erasure core is the full width 16q. Its head never reaches seventeen,
so it cannot enter the defining I_16 section when q>1.

## 5. Consequence for the counting program

If an algorithm proposes to build the exact canonical set solely as
the intersection of sound static pair filters on z_i, (1) rules out
that representation on an infinite family. In particular, counting
that full intersection cannot give p_n: it contains O_n and Y_n.
The theorem does not rule out correcting such a count using additional
information, or using the intersection as a coarse preliminary filter.

The [sparse-scope constructor](sparse-scope-filters.md) permits larger
scopes with controlled graph separators. Its sufficient representation
promise is not established, but it is outside the excluded pair-only
family when it uses triples or larger joint features.

Four tests check the finite certificate, literal canonical block lifts,
all augmented-coordinate pairs at widths 32,48,112,272, and literal
foreign cycles through width 272. These support the finite certificate;
the unrestricted q statement follows from (4)--(6).

```sh
python -m unittest test_sparse_pair_obstruction
python sparse_pair_obstruction.py results/sparse-pair-obstruction.json
```
