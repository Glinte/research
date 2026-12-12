# The entire orbit partition from a sparse alternating matrix

Use the [tree contour](rank-contour.md) at n>=2, starting its list
of marked states at the packed root R_n. There are an integer
skew-symmetric matrix K and a rectangular integer matrix L such that

* K has entries 0,1,-1. Its indices are a particular set of
  commuting squares of rank moves. A whole row has O(n²) nonzeros,
  each computable with its index in polynomial bit work.
* Each column of L, in contour order, is a sum of at most **four**
  signed interval indicators. Their endpoints can also be found
  in polynomial bit work without constructing the list.
* Over **any** coefficient ring, the sweep invariants are uniquely

      constant + L z,            K z=0.                       (1)

  The constant is the value at the packed root. The nonzero Smith
  invariants of K are all one.

Consequently even over the binary field, reduce the rows of L
modulo the row span of K. **Equal residues mean exactly the same
ordinary sweep orbit.** The number of zero residues is p_n, and
the number in [n-1,n-1+C_(n-1)) gives the terminal count.
This recovers the *integer* period using binary linear algebra
alone, with no simulation or search over candidate periods.

The [reference algorithm](rank_surface.py) does enumerate the
squares. There are

    s = (n-1) C_(n-1) - C_n + 1                              (2)

of them. This is still exponential, and the explicit algorithm
is much slower than the layer clock. The point of the construction
is to make both the matrix and its counting readouts locally
accessible. No fast general nullspace algorithm for this family
is proved here.

## 1. Invariants on a circle with paired slots

Put w=n-1. Number all w C_n slots in order of the tree contour,
rotating so that the packed marked slot is at zero. The actual
rank step exchanges the two endpoints of every nontree edge
and then adds one modulo w C_n. Write each such pair as a chord
(a,b) with a<b. No slot occurs in two chords.

For an invariant on slots put D_q equal to the difference across
slot a of chord q, meaning the value at a+1 minus that at a.
The difference across b must be -D_q. Unpaired slots have zero
difference. Thus every value equals the initial value plus

    sum_(q=(a,b)) D_q [a < slot <= b].                       (3)

Conversely, for the slot permutation to preserve (3), the
increments strictly inside (a,b) must sum to zero. This condition
is precisely M D=0 with

    M_(q,r) = [a<c<b] - [a<d<b],      r=(c,d).

M is skew-symmetric, with zero diagonal. At marked slots put
P_(x,q)=[a<x<=b], using x for the slot of the mark. Restricting
a slot invariant to the marked states gives an ordinary invariant.
The lift back is unique, since exactly one mark occurs in any
w consecutive steps. This proves (1) with M and P, including
uniqueness. The contour formulas alone suffice to prove these
facts without a surface classification theorem.

## 2. A basis of squares

Orient each nontrivial gate edge downward in the changed depth.
At a vertex v let D(v) be the increasing list of indices of
downward moves. No two such indices are consecutive. Take each
consecutive pair i,j **in this list**, forming a square with v
at its top. Orient its boundary by lowering i, lowering j,
raising i, raising j. These moves commute on the two affected
positions since j>=i+2. At a corner u write sigma for the
signed flow out along i. It is +1 at top and bottom and -1
at the other two corners. The flow out along j is -sigma.

The square boundaries are a basis of the integral circulation
space, also over every coefficient ring. Visit vertices in
decreasing total depth. Any remaining circulation at v with all
higher edges cleared is supported there only on D(v), with
coefficients summing to zero. The differences of consecutive
basis vectors span this kernel freely, and these differences
are the square boundaries at v. Subtract the unique combination
clearing those edges. No higher edge is touched. This proves
both generation and independence.

Equivalently, one can specify a circulation by arbitrary values
on the chords, orienting them from a to b. The tree currents
are then forced by clearing leaves and the final balance holds
because total divergence is zero. Let R carry square coefficients
to chord values. This proves that R is square and unimodular.
There are C_n-1 tree edges. The number of descending moves over
all states is (n-1) C_(n-1). Indeed a move marks one site with
occupancy at least two, at the rank of the last two particles
there. In Dyck notation this marks 110. Removing the final 10
gives a Dyck word of width n-1 with the preceding one marked.
Inserting 10 after that one is the inverse. This proves (2).

Now set

    K = R^T M R,        L = P R.                             (4)

Each column of R uses at most the four edges of its square.
Formula (3) gives its marked half-open intervals directly,
[a div w + 1, b div w + 1) with the edge sign. This already
gives the claimed column algorithm. By (1) over a field, K has
nullity equal to the number of cycles minus one. This is
independent of the field, so no nonzero Smith invariant has
any prime divisor.

## 3. A sparse row from the four corners only

For square q with ranks i<j and square r with ranks k<l the
integer K_(q,r) equals

    (1/2) sum_(common corners u) sigma_q(u) sigma_r(u) *
        ( [i<k<=j] - [i<l<=j] - [k<i<=l] + [k<j<=l] ).       (5)

The halving is in the integers, **before** changing rings.

Here is a direct proof. Take any circulation f and integrate its
chord values around the contour by (3), including all slots. At
a vertex v let h(v) be the value just before gate 1. Write f_i(v)
for the flow out at index i, zero at a missing edge. The value
at (v,i) is

    h(v) + sum_(j<i) f_j(v).

In fact going from (v,i) to (v,i+1) within that vertex across
a chord contributes exactly f_i(v). Across a tree edge, between
these two slots the contour visits the entire far side of the
tree cut. The sum of chord increments there is again f_i(v),
by summing zero divergence over the far side. The statement
works cyclically at the last slot as well.

For an oriented edge v->x at index i, subtract the value at
(v,i+1) from that at (x,i). This is zero on a tree edge and
the corresponding entry of M D on a chord oriented from its
first slot to its second, where D is the chord restriction of f.
Multiply by a second circulation e on each oriented edge and
sum. The h terms vanish by balance. The result is

    -sum_edges e_edge f_edge
    -sum_v sum_i e_i(v) sum_(j<i) f_j(v).

By the first description the form is skew in e,f. Subtract
the expression with e,f interchanged and halve. For e,f the
two square flows the resulting expression is (5).

Distinct squares can intersect in just a vertex, an edge or
nothing. Indeed a square is the four choices at two distinct
depth positions and fixes all remaining positions. At one shared
vertex with no common edge the four ranks are distinct, giving
0 or a single signed crossing. At a shared edge each endpoint
contributes a half-integer of absolute value 1/2. Thus the
only possible entries are 0 and signs. At a given corner one
can try all pairs of active ranks, raise both to the top of
their square, and test that they are consecutive downward moves
there. There are only O(n²) pairs. This proves the claimed row
bound and construction.

## 4. Two static readouts

Over the binary field form the quotient by the row span of K.
The annihilator of that span is exactly the kernel of K.
Hence two marked rows of L are equal in the quotient precisely
when all invariants agree on them. Cycle indicators distinguish
every pair of different cycles. This proves the classification.
The packed row is zero and the terminal range follows by rotating
the initial interval of the tree contour by C_n-n+1 marks.

The code uses binary elimination to give one label per unit
vector in the quotient. For every signed interval of a column
of L, toggle its unit label at the two ends. Sorting and scanning
the resulting events counts entire equal-label intervals. Signs
drop out in this readout.

There is also a linear system for just one cost c, over any
commutative ring with unit. With c a column indexed by marks,
solve

    K z=0,
    K y = -L^T c - L^T diag(c) L z.                         (6)

The system is always consistent, and **every solution** gives
the same readout

    sum c + c^T L z = sum_(x on packed cycle) c(x).

Indeed g=1+L z is invariant and one at the root. Multiplying
the second equation by any null vector transposed shows that
the sum of c g on each foreign cycle is zero, by choosing its
indicator in (1). For existence take g to be the packed cycle
indicator. Then L^T diag(c) g annihilates the kernel, since L
maps that kernel to functions vanishing on the packed cycle.
The unit Smith invariants imply it is in the image of K, also
over composite residue rings. When c is constant or terminal,
every entry of the right-hand data in (6) is the sum of at
most sixteen signed interval intersections or simpler lengths.
This alternative does not solve the implicit linear systems.

## 5. Checks

Run `python -m unittest test_rank_contour test_rank_surface`.
The two independent implementations of K agree entry by entry
through n=7. Through n=8 all computed classes agree exactly with
the ordinary orbit partition, including the integer counts.
Individual implicit rows, crossings and endpoints are also
exercised at n=19,41,63 without building the corresponding
matrices. The binary counter gives p_9=31, epsilon_9=0.
